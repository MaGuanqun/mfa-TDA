"""Continuous field queries for the staged MFA and CoordNet cap tools."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import struct
import subprocess

import numpy as np

from sample_coordnet_grid import run_parameters as _run_parameters


def run_parameters(run):
    return _run_parameters(run, for_caps=True)


class CoordNetField:
    def __init__(self, config, workers):
        import torch

        self.torch = torch
        self.origin = np.array(config["domain_min"])
        self.scale = 2 / (config["domain_max"] - self.origin)
        self.models = []
        for name, digest in zip(config["models"], config["model_digests"]):
            h = 14695981039346656037
            for byte in Path(name).read_bytes():
                h = ((h ^ byte) * 1099511628211) & 0xffffffffffffffff
            if f"{h:016x}" != digest:
                raise ValueError(f"Model checksum differs from staged run: {name}")
            self.models.append(torch.jit.freeze(torch.jit.load(name, map_location="cpu").eval()))
        torch.set_num_threads(1)
        self.values(np.array([config["box_min"]]))  # initialize before concurrent inference
        self.pool = ThreadPoolExecutor(workers)

    def inputs(self, p):
        return self.torch.from_numpy(((p-self.origin)*self.scale-1)[:, ::-1].copy())

    def values(self, p):
        with self.torch.inference_mode():
            x = self.inputs(p)
            y = np.column_stack([model(x).numpy().reshape(-1) for model in self.models])
        if y.shape != (len(p), 2) or not np.isfinite(y).all():
            raise ValueError("Expected two finite CoordNet outputs per domain point")
        return y

    def differential(self, p):
        x = self.inputs(p).requires_grad_(True)
        values, gradients = [], []
        for model in self.models:
            y = model(x).reshape(-1)
            values.append(y.detach().numpy())
            gradients.append(self.torch.autograd.grad(y.sum(), x)[0].numpy()[:, ::-1]*self.scale)
        return np.column_stack(values), np.stack(gradients, axis=1)

    def batch(self, p):
        blocks = np.array_split(p, max(1, (len(p)+1023)//1024))
        return np.concatenate(list(self.pool.map(self.values, blocks)))

    def derivatives(self, p):
        blocks = np.array_split(p, max(1, (len(p)+1023)//1024))
        vals, grads = zip(*self.pool.map(self.differential, blocks))
        return np.concatenate(vals), np.concatenate(grads)

    def close(self):
        self.pool.shutdown()


class MfaField:
    """Keep one staged MFA evaluator alive across grid, root and gradient queries."""
    def __init__(self, config, workers):
        binary = Path(__file__).resolve().parents[3] / "build/src/fiber_surface/fiber_grid_recovery"
        reader, writer = os.pipe()
        self.output = os.fdopen(reader, "rb")
        try:
            self.process = subprocess.Popen(
                [binary, "sample-field", config["stages"], str(workers), f"/dev/fd/{writer}"],
                stdin=subprocess.PIPE, pass_fds=(writer,))
        except OSError:
            self.output.close()
            raise
        finally:
            os.close(writer)
        try:
            self.values(np.array([config["box_min"]]))
        except BaseException:
            self.close()
            raise

    def sample(self, p, gradients):
        stride = 8 if gradients else 2
        result = np.empty((len(p), stride), dtype=np.float64)
        for start in range(0, len(p), 65536):
            block = np.ascontiguousarray(p[start:start+65536], dtype=np.float64)
            if block.shape != (len(block), 3):
                raise ValueError("Expected a row of three physical coordinates per sample")
            count = -len(block) if gradients else len(block)
            self.process.stdin.write(struct.pack("=i", count))
            self.process.stdin.write(block.data)
            self.process.stdin.flush()
            rows = result[start:start+len(block)]
            if self.output.readinto(rows) != rows.nbytes:
                raise RuntimeError("MFA field sampling failed (see the native evaluator diagnostic)")
        return result

    def values(self, p):
        return self.sample(p, False)

    batch = values

    def derivatives(self, p):
        data = self.sample(p, True)
        return data[:, :2], data[:, 2:].reshape(-1, 2, 3)

    def close(self):
        try:
            self.process.stdin.close()
        finally:
            self.output.close()
            status = self.process.wait()
        if status:
            raise RuntimeError(f"MFA field sampler exited with status {status}")


class Query:
    """Signed distances to the three oriented range lines and their spatial gradients."""
    def __init__(self, config, workers):
        if workers < 1:
            raise ValueError("Expected a positive worker count")
        self.lo, self.hi = np.array(config["box_min"]), np.array(config["box_max"])
        self.triangle = np.array(config["triangle"])
        tangent = np.roll(self.triangle, -1, axis=0) - self.triangle
        self.normal = tangent[:, ::-1] * [-1, 1]
        self.normal /= np.linalg.norm(self.normal, axis=1)[:, None]
        self.offset = (self.normal * self.triangle).sum(1)
        self.field = (MfaField if config["model"] == "mfa" else CoordNetField)(config, workers)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.field.close()

    def values(self, p):
        return self.field.values(p) @ self.normal.T - self.offset

    def batch(self, p):
        return self.field.batch(p) @ self.normal.T - self.offset

    def derivatives(self, p):
        values, jacobian = self.field.derivatives(p)
        return values @ self.normal.T - self.offset, np.einsum("ki,nij->nkj", self.normal, jacobian)

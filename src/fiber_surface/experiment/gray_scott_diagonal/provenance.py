"""Record the environment and binary versions used on the compute node."""
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

repo = Path.cwd()
out = Path(os.environ['GS_RUN'])
pkg = Path(__file__).resolve().parent
bin_dir = repo / 'build/src/fiber_surface'
binary_paths = [bin_dir / name for name in ('fiber_grid_recovery', 'fiber_repair_boundary',
              'fiber_find_seeds', 'fiber_trace_endpoint_fibers', 'fiber_march_surface', 'fiber_stitch_surface')]
binary_paths.append(Path(shutil.which('tetgen')))
sources = [p for p in sorted(pkg.iterdir()) if p.is_file() and p.name != 'inputs.tar.gz']

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

info = {
    'repository_revision': subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip(),
    'job': os.environ['SLURM_JOB_ID'],
    'node': platform.node(),
    'python': sys.version,
    'packages': {name: version(name) for name in ('numpy', 'scipy', 'matplotlib', 'vtk', 'torch')},
    'binaries_sha256': {str(path): digest(path) for path in binary_paths},
    'workflow_sha256': {path.name: digest(path) for path in sources},
}
(out / 'environment.json').write_text(json.dumps(info, indent=2) + '\n')

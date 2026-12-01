"""Exact open prism sides for the analytical strip field F(x,y,z)=(x,y)."""
import struct


def write_strip_sides(path, corners):
    # Subdivide each edge so the repair test can remove an interior triangle.
    per_side, layers = 4, 8
    ring = []
    for side, (ax, ay) in enumerate(corners):
        bx, by = corners[(side + 1) % 3]
        for j in range(per_side):
            t = j / per_side
            ring.append((ax + t * (bx - ax), ay + t * (by - ay)))
    n = len(ring)
    with path.open('wb') as stream:
        stream.write(('ply\nformat binary_little_endian 1.0\ncomment fiber_volume_boundary 0 1 1 1 0\n'
                      f'element vertex {n * (layers + 1)}\nproperty double x\nproperty double y\nproperty double z\n'
                      f'element face {2 * n * layers}\nproperty list uchar int vertex_indices\n'
                      'property uchar patch\nend_header\n').encode())
        for k in range(layers + 1):
            for x, y in ring:
                stream.write(struct.pack('<3d', x, y, -1 + 2 * k / layers))
        for k in range(layers):
            for j in range(n):
                a, b = k * n + j, k * n + (j + 1) % n
                label = 1 + j // per_side
                for face in [(a, b, b + n), (a, b + n, a + n)]:
                    stream.write(struct.pack('<BiiiB', 3, *face, label))

"""Verify the contact repair and carry its sides into rim refinement."""
import numpy as np
from workflow import (
    SideField, cfg, face_metrics, find_diagonals, out, read_ply,
    recheck_failures, workers, write_ply,
)

points, faces, labels, corners = read_ply(out / 'recovered-sides.ply')
diagonals = find_diagonals(points, faces, labels)
with SideField(cfg, workers) as field:
    cosines, passed, distance = face_metrics(field, points, faces, labels)
    recheck_failures(points, faces, labels, passed, distance, 'contact-sites')
assert passed.all()
worst_angle = np.degrees(np.arccos(np.clip(cosines.min(axis=1), -1, 1)))
ordinary_sides = (labels <= 3) & ~np.isin(np.arange(len(faces)), diagonals)
assert np.isfinite(worst_angle).all()
assert np.all(worst_angle[ordinary_sides] <= cfg['angle'])
write_ply(out / 'contact-sides.ply', points, faces, labels, corners)

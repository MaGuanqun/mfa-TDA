"""Check side-to-box reconnection and cap coverage on a planar slab."""
import unittest
from unittest.mock import patch

import numpy as np

import audit_coordnet_caps as cap_audit
from repair_coordnet_caps import finish_box_path, planes, rim


class PlanarSide:
    lo = np.zeros(3)
    hi = np.ones(3)

    def values(self, points):
        return np.column_stack((0.5-points[:, 0], np.ones((len(points), 2))))

    batch = values


class CapRimTest(unittest.TestCase):
    def test_reconnect_on_box_edge(self):
        # Remove the corner at (0.5, 0, 0) from an otherwise planar side.
        points = np.array([[.5,.04,0], [.5,1,0], [.5,1,1], [.5,0,1], [.5,0,.04]])
        faces = np.array([[0,1,2], [0,2,3], [0,3,4]])
        labels = np.ones(3, dtype=int)
        field = PlanarSide()
        fixed, triangles, tags = finish_box_path(points, faces, labels, field, .125)
        np.testing.assert_array_equal(fixed[:-1], points)
        np.testing.assert_array_equal(fixed[-1], [.5,0,0])
        np.testing.assert_array_equal(triangles[:-1], faces)
        self.assertEqual(len(triangles), 4)
        self.assertTrue((tags == 1).all())
        self.assertTrue(planes(fixed,field)[rim(triangles,len(fixed))].all(1).any(1).all())
        # The same geometric gap exceeds the recovery radius at a smaller step.
        self.assertIsNone(finish_box_path(points, faces, labels, field, .005))

    def test_cap_coverage_on_box_face(self):
        side = np.array([[.5,0,0], [.5,1,0], [.5,1,1], [.5,0,1]])
        top = np.array([[0.,0,1], [1,0,1], [1,1,1], [0,1,1]])
        faces = np.array([[0,1,2], [0,2,3], [4,5,6], [4,6,7]])
        tags = np.array([1,1,9,9])
        with (patch.object(cap_audit, "run_parameters", return_value={"step": .1}),
              patch.object(cap_audit, "Query", return_value=PlanarSide()),
              patch.object(cap_audit, "read_ply") as read):
            read.return_value = np.vstack([side, top]), faces, tags, (0,0,0)
            areas = cap_audit.audit(None, None, .25, 1)
            self.assertEqual(areas["tmax"]["excess_area_estimate"], .5)
            self.assertEqual(areas["tmax"]["missing_area_estimate"], 0.)
            self.assertGreater(areas["tmax"]["mismatches_beyond_h"], 0)
            self.assertEqual(areas["xmin"]["mismatches_without_rim"], 16)
            self.assertIsNone(areas["xmin"]["max_mismatch_distance_to_rim"])

            top[:,0] *= .5
            read.return_value = np.vstack([side, top]), faces, tags, (0,0,0)
            selected = cap_audit.audit(None, None, .25, 1)["tmax"]
            self.assertEqual(selected["cap_area"], .5)
            self.assertEqual(selected["excess_area_estimate"], 0.)
            self.assertEqual(selected["missing_area_estimate"], 0.)


if __name__ == "__main__":
    unittest.main()

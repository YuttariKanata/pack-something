from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TODOfUKEN = ROOT / "todofuken"
sys.path.insert(0, str(TODOfUKEN))

import compact
import metric
import softpack


def rectangle(x0: int, y0: int, x1: int, y1: int) -> softpack.SoftPiece:
    ring = [(0, 0), (x1 - x0, 0), (x1 - x0, y1 - y0), (0, y1 - y0)]
    return softpack.SoftPiece(
        edges=compact.make_edges(ring, x0, y0),
        bbox=(x0, y0, x1, y1),
        centroid=((x0 + x1) / 200.0, (y0 + y1) / 200.0),
        vertices=[(x0, y0), (x1, y0), (x1, y1), (x0, y1)],
    )


class SoftpackTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.shapes = metric.load_shapes()
        cls.layout = metric.read_csv(str(TODOfUKEN / "submission.csv"))
        cls.pieces = compact.make_pieces(cls.layout, cls.shapes)

    def test_unsmoothed_soft_geometry_matches_official_bounds(self):
        bases = softpack.make_soft_bases(self.shapes, 0)
        for piece in self.pieces:
            soft = softpack.make_soft_piece(piece, bases)
            self.assertEqual(soft.bbox, piece.bbox)

    def test_smoothing_preserves_vertex_count_and_nonzero_area(self):
        bases = softpack.make_soft_bases(self.shapes, 3)
        self.assertEqual(len(bases), 47)
        for name, ring in bases.items():
            self.assertEqual(len(ring), len(self.shapes[name][0]))
            area2 = sum(
                x1 * y2 - x2 * y1
                for (x1, y1), (x2, y2) in zip(ring, ring[1:] + ring[:1])
            )
            self.assertNotEqual(area2, 0)

    def test_virtual_clearance_penalty_vanishes_when_shell_is_removed(self):
        a = rectangle(0, 0, 100, 100)
        b = rectangle(150, 0, 250, 100)
        thick_penalty = softpack.pair_interaction(a, b, 1.0, 0, 1)[0]
        thin_penalty = softpack.pair_interaction(a, b, 0.25, 0, 1)[0]
        self.assertAlmostEqual(thick_penalty, 0.25)
        self.assertEqual(thin_penalty, 0.0)

    def test_soft_contact_force_pushes_two_pieces_apart(self):
        states = [rectangle(0, 0, 100, 100), rectangle(150, 0, 250, 100)]
        penalty, forces, _ = softpack.analyze_soft(states, target_gap=1.0)
        self.assertGreater(penalty, 0.0)
        self.assertLess(forces[0][0], 0.0)
        self.assertGreater(forces[1][0], 0.0)

    def test_continuation_schedule_reduces_smoothing_and_thickness(self):
        for previous, following in zip(softpack.STAGES, softpack.STAGES[1:]):
            self.assertGreaterEqual(previous.smoothing_passes, following.smoothing_passes)
            self.assertGreaterEqual(previous.thickness_km, following.thickness_km)

    def test_soft_energy_has_no_artificial_penalty_at_final_stage(self):
        bases = softpack.make_soft_bases(self.shapes, 0)
        states = softpack.make_soft_pieces(self.pieces, bases)
        penalty, forces, torques = softpack.analyze_soft(states, 0.0)
        self.assertEqual(penalty, 0.0)
        self.assertTrue(all(force == (0.0, 0.0) for force in forces))
        self.assertTrue(all(torque == 0.0 for torque in torques))


if __name__ == "__main__":
    unittest.main()

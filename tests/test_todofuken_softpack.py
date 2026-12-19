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


class SoftpackTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.shapes = metric.load_shapes()
        cls.layout = metric.read_csv(str(TODOfUKEN / "submission.csv"))
        cls.pieces = compact.make_pieces(cls.layout, cls.shapes)

    def test_unsmoothed_soft_geometry_matches_official_bounds(self):
        bases, fallbacks = softpack.make_soft_bases(self.shapes, 0.0)
        self.assertEqual(fallbacks, 0)
        for piece in self.pieces:
            soft = softpack.make_soft_piece(piece, bases)
            actual = tuple(value / 100.0 for value in piece.bbox)
            for got, expected in zip(soft.bounds, actual):
                self.assertLessEqual(abs(got - expected), 0.02)

    def test_smoothing_keeps_every_proxy_nonempty(self):
        bases, _ = softpack.make_soft_bases(self.shapes, 0.15)
        self.assertEqual(len(bases), 47)
        self.assertTrue(all(not geometry.is_empty for geometry in bases.values()))

    def test_virtual_clearance_penalty_vanishes_when_shell_is_removed(self):
        from shapely.geometry import box

        a = softpack.SoftPiece(box(0.0, 0.0, 1.0, 1.0), (0.0, 0.0, 1.0, 1.0))
        b = softpack.SoftPiece(box(1.5, 0.0, 2.5, 1.0), (1.5, 0.0, 2.5, 1.0))
        thick_penalty = softpack.pair_interaction(a, b, 1.0, 0, 1)[0]
        thin_penalty = softpack.pair_interaction(a, b, 0.25, 0, 1)[0]
        self.assertGreater(thick_penalty, 0.0)
        self.assertEqual(thin_penalty, 0.0)

    def test_soft_contact_force_pushes_two_pieces_apart(self):
        from shapely.geometry import box

        states = [
            softpack.SoftPiece(box(0.0, 0.0, 1.0, 1.0), (0.0, 0.0, 1.0, 1.0)),
            softpack.SoftPiece(box(1.5, 0.0, 2.5, 1.0), (1.5, 0.0, 2.5, 1.0)),
        ]
        penalty, forces, _ = softpack.analyze_soft(states, target_gap=1.0)
        self.assertGreater(penalty, 0.0)
        self.assertLess(forces[0][0], 0.0)
        self.assertGreater(forces[1][0], 0.0)

    def test_continuation_schedule_reduces_smoothing_and_thickness(self):
        for previous, following in zip(softpack.STAGES, softpack.STAGES[1:]):
            self.assertGreaterEqual(previous.smoothing_km, following.smoothing_km)
            self.assertGreaterEqual(previous.thickness_km, following.thickness_km)

    def test_soft_energy_has_no_artificial_penalty_at_final_stage(self):
        bases, _ = softpack.make_soft_bases(self.shapes, 0.0)
        states = softpack.make_soft_pieces(self.pieces, bases)
        penalty, forces, torques = softpack.analyze_soft(states, 0.0)
        self.assertEqual(penalty, 0.0)
        self.assertTrue(all(force == (0.0, 0.0) for force in forces))
        self.assertTrue(all(torque == 0.0 for torque in torques))


if __name__ == "__main__":
    unittest.main()

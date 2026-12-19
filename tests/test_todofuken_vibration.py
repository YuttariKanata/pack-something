from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TODOfUKEN = ROOT / "todofuken"
sys.path.insert(0, str(TODOfUKEN))

import metric
import vibrate


class VibrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.shapes = metric.load_shapes()
        cls.layout = metric.read_csv(str(TODOfUKEN / "submission.csv"))
        cls.pieces = vibrate.build_pieces(cls.layout, cls.shapes)

    def test_piece_state_matches_official_judge_bounds(self):
        official = metric.judge(self.layout, self.shapes)
        actual = vibrate.layout_metrics(self.pieces)
        self.assertEqual(actual[:3], official[:3])

    def test_seed_is_collision_free_under_official_predicate(self):
        self.assertTrue(vibrate.valid_all(self.pieces))

    def test_rigid_translation_uses_official_coordinate_units(self):
        indices = (0, 1)
        moved = vibrate.transformed_group(
            self.pieces, indices, self.shapes, dx=123, dy=-45, da=0
        )
        for i in indices:
            self.assertEqual(moved[i].x - self.pieces[i].x, 123)
            self.assertEqual(moved[i].y - self.pieces[i].y, -45)
            self.assertEqual(moved[i].angle, self.pieces[i].angle)

    def test_pair_and_triple_groups_are_small(self):
        groups = vibrate.discover_groups(
            self.pieces, max_gap=500, min_parallel=0.15,
            angle_tolerance=15.0, max_groups=32,
        )
        self.assertTrue(all(2 <= len(g.indices) <= 3 for g in groups))


if __name__ == "__main__":
    unittest.main()

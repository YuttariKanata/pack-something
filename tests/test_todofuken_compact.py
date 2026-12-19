from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TODOfUKEN = ROOT / "todofuken"
sys.path.insert(0, str(TODOfUKEN))

import compact
import metric


class CompactTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.shapes = metric.load_shapes()
        cls.layout = metric.read_csv(str(TODOfUKEN / "submission.csv"))
        cls.pieces = compact.make_pieces(cls.layout, cls.shapes)

    def test_seed_matches_official_checker(self):
        official = metric.judge(self.layout, self.shapes)
        self.assertEqual(compact.metrics(self.pieces), official[:3])
        self.assertTrue(compact.valid_all(self.pieces))

    def test_only_two_disjoint_contact_pairs_can_be_locked(self):
        candidates = [
            compact.Pair(0, 1, 0.01, 1.2, 1.1),
            compact.Pair(2, 3, 0.02, 0.8, 0.9),
            compact.Pair(0, 4, 0.01, 2.0, 1.8),
            compact.Pair(5, 6, 0.04, 1.0, 0.7),
        ]
        selected = compact.choose_disjoint_pairs(
            candidates, maximum=2, contact_only=True,
            contact_tolerance=0.03, min_parallel=0.25,
        )
        self.assertEqual(selected, [(0, 1), (2, 3)])
        self.assertEqual(len({i for pair in selected for i in pair}), 4)

    def test_greedy_seed_does_not_falsely_create_locked_groups(self):
        candidates = compact.pair_candidates(
            self.pieces, max_gap=500, angle_tolerance=18.0
        )
        selected = compact.choose_disjoint_pairs(
            candidates, maximum=2, contact_only=True,
            contact_tolerance=0.03, min_parallel=0.25,
        )
        self.assertEqual(selected, [])

    def test_zero_locked_pairs_is_empty(self):
        candidates = [compact.Pair(0, 1, 0.0, 1.0, 1.0)]
        self.assertEqual(
            compact.choose_disjoint_pairs(candidates, 0, True, 0.03, 0.25),
            [],
        )

    def test_contraction_translates_but_never_scales_pieces(self):
        moved = compact.contract_layout(
            self.pieces, axis=0, pairs=[(0, 1)], shapes=self.shapes, step=0.001
        )
        for old, new in zip(self.pieces, moved):
            self.assertEqual(
                old.bbox[2] - old.bbox[0],
                new.bbox[2] - new.bbox[0],
            )
            self.assertEqual(
                old.bbox[3] - old.bbox[1],
                new.bbox[3] - new.bbox[1],
            )
        self.assertEqual(
            moved[0].x - self.pieces[0].x,
            moved[1].x - self.pieces[1].x,
        )

    def test_slide_candidate_is_officially_valid(self):
        moved = compact.slide_single(
            self.pieces, index=0, direction=(1.0, 0.0),
            shapes=self.shapes, max_distance=500, step=100,
        )
        if moved is not None:
            self.assertTrue(
                compact.valid_replacement(self.pieces, {0: moved})
            )
            self.assertEqual(moved.name, self.pieces[0].name)
            self.assertEqual(moved.angle, self.pieces[0].angle)

    def test_single_rotation_keeps_bbox_center(self):
        old = self.pieces[0]
        new = compact.rotate_single(old, 1234, self.shapes)
        old_center = ((old.bbox[0] + old.bbox[2]) / 2,
                      (old.bbox[1] + old.bbox[3]) / 2)
        new_center = ((new.bbox[0] + new.bbox[2]) / 2,
                      (new.bbox[1] + new.bbox[3]) / 2)
        self.assertLessEqual(abs(old_center[0] - new_center[0]), 1.0)
        self.assertLessEqual(abs(old_center[1] - new_center[1]), 1.0)


if __name__ == "__main__":
    unittest.main()

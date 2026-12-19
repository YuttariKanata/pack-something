from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
TODOfUKEN = ROOT / "todofuken"
sys.path.insert(0, str(TODOfUKEN))

import scale_solver


def line_field_piece(x0: float, y0: float, x1: float, y1: float, step_km: float = 1.0):
    ax, ay, bx, by = (round(v * 100) for v in (x0, y0, x1, y1))
    dx, dy = bx - ax, by - ay
    length = math.hypot(dx, dy)
    edge = SimpleNamespace(
        ax=ax, ay=ay, bx=bx, by=by, dx=dx, dy=dy,
        length=length, length2=dx * dx + dy * dy,
        minx=min(ax, bx), miny=min(ay, by),
        maxx=max(ax, bx), maxy=max(ay, by),
    )
    count = max(1, math.ceil(length / (step_km * 100)))
    samples = [
        scale_solver.FieldSample(
            (ax + (k + 0.5) / count * dx) / 100,
            (ay + (k + 0.5) / count * dy) / 100,
            length / count / 100,
        )
        for k in range(count)
    ]
    return scale_solver.FieldPiece(
        [edge], (min(ax, bx), min(ay, by), max(ax, bx), max(ay, by)),
        ((ax + bx) / 200, (ay + by) / 200), samples,
    )


class ScaleSolverTests(unittest.TestCase):
    def test_group_wrench_uses_the_group_pivot_and_lever_arm(self):
        pieces = [
            SimpleNamespace(bbox=(0, 0, 100, 100)),
            SimpleNamespace(bbox=(200, 0, 300, 100)),
        ]
        states = [
            line_field_piece(0, 0, 1, 1),
            line_field_piece(2, 0, 3, 1),
        ]
        fx, fy, torque, center, radius = scale_solver.group_wrench(
            (0, 1), pieces, states, [(1.0, 0.0), (0.0, 1.0)], [0.0, 0.0]
        )
        self.assertAlmostEqual(fx, 1.0)
        self.assertAlmostEqual(fy, 1.0)
        self.assertAlmostEqual(center[0], 1.5)
        self.assertAlmostEqual(center[1], 0.5)
        self.assertAlmostEqual(torque, -1.0)
        self.assertGreater(radius, 1.0)

    def test_group_field_cost_counts_internal_pairs_once(self):
        states = [
            line_field_piece(0, 0, 10, 0),
            line_field_piece(0, 5, 10, 5),
            line_field_piece(0, 8, 10, 8),
        ]
        replacements = {0: states[0], 1: states[1]}
        actual = scale_solver.affected_group_field_cost(
            (0, 1), states, replacements, 10.0, 2.0
        )
        expected = sum(
            scale_solver.pair_interaction(states[i], states[j], 10.0, 2.0, False)[0]
            for i, j in ((0, 1), (0, 2), (1, 2))
        )
        self.assertAlmostEqual(actual, expected)

    def test_squeeze_schedule_uses_global_iteration(self):
        self.assertFalse(scale_solver.squeeze_due(119, 120))
        self.assertTrue(scale_solver.squeeze_due(120, 120))
        self.assertTrue(scale_solver.squeeze_due(240, 120))
        self.assertFalse(scale_solver.squeeze_due(0, 120))

    def test_polygon_area_centroid_sets_torque_origin(self):
        vertices = [(0, 0), (1000, 0), (1000, 600), (0, 600)]
        edges = []
        for (ax, ay), (bx, by) in zip(vertices, vertices[1:] + vertices[:1]):
            dx, dy = bx - ax, by - ay
            edges.append(SimpleNamespace(
                ax=ax, ay=ay, bx=bx, by=by, dx=dx, dy=dy,
                length=math.hypot(dx, dy), length2=dx * dx + dy * dy,
                minx=min(ax, bx), miny=min(ay, by),
                maxx=max(ax, bx), maxy=max(ay, by),
            ))
        piece = SimpleNamespace(contact_edges=edges, bbox=(0, 0, 1000, 600))
        state = scale_solver.make_field_piece(piece, 200.0)
        self.assertAlmostEqual(state.center[0], 5.0)
        self.assertAlmostEqual(state.center[1], 3.0)

    def test_boundary_sampling_preserves_perimeter_weight(self):
        edge = SimpleNamespace(
            ax=0, ay=0, bx=1000, by=0, dx=1000, dy=0,
            length=1000.0, length2=1_000_000,
            minx=0, miny=0, maxx=1000, maxy=0,
        )
        piece = SimpleNamespace(contact_edges=[edge], bbox=(0, 0, 1000, 0))
        state = scale_solver.make_field_piece(piece, 230.0)
        self.assertAlmostEqual(sum(s.weight_km for s in state.samples), 10.0)
        self.assertLessEqual(max(s.weight_km for s in state.samples), 2.3)

    def test_parallel_boundaries_attract_each_other(self):
        a = line_field_piece(0, 0, 10, 0)
        b = line_field_piece(0, 5, 10, 5)
        penalty, force_a, force_b, torque_a, torque_b = scale_solver.pair_interaction(
            a, b, influence_km=10.0, target_gap_km=2.0
        )
        self.assertGreater(penalty, 0.0)
        self.assertGreater(force_a[1], 0.0)
        self.assertLess(force_b[1], 0.0)
        self.assertAlmostEqual(force_a[0], 0.0, places=10)
        self.assertAlmostEqual(force_b[0], 0.0, places=10)
        self.assertAlmostEqual(torque_a, 0.0, places=10)
        self.assertAlmostEqual(torque_b, 0.0, places=10)

    def test_target_clearance_has_no_attraction_inside_it(self):
        a = line_field_piece(0, 0, 10, 0)
        b = line_field_piece(0, 5, 10, 5)
        penalty, force_a, force_b, _, _ = scale_solver.pair_interaction(
            a, b, influence_km=10.0, target_gap_km=6.0
        )
        self.assertEqual(penalty, 0.0)
        self.assertEqual(force_a, (0.0, 0.0))
        self.assertEqual(force_b, (0.0, 0.0))

    def test_pairs_outside_influence_radius_are_skipped(self):
        a = line_field_piece(0, 0, 10, 0)
        b = line_field_piece(0, 11, 10, 11)
        result = scale_solver.pair_interaction(
            a, b, influence_km=10.0, target_gap_km=2.0
        )
        self.assertEqual(result[0], 0.0)
        self.assertEqual(result[1], (0.0, 0.0))
        self.assertEqual(result[2], (0.0, 0.0))

    def test_pair_interaction_is_reciprocal(self):
        a = line_field_piece(0, 0, 10, 0)
        b = line_field_piece(0, 4, 10, 4)
        ab = scale_solver.pair_interaction(a, b, 10.0, 2.0)
        ba = scale_solver.pair_interaction(b, a, 10.0, 2.0)
        self.assertAlmostEqual(ab[0], ba[0], places=10)
        self.assertAlmostEqual(ab[1][0], ba[2][0], places=10)
        self.assertAlmostEqual(ab[1][1], ba[2][1], places=10)
        self.assertAlmostEqual(ab[2][0], ba[1][0], places=10)
        self.assertAlmostEqual(ab[2][1], ba[1][1], places=10)
        self.assertAlmostEqual(ab[3], ba[4], places=10)
        self.assertAlmostEqual(ab[4], ba[3], places=10)


if __name__ == "__main__":
    unittest.main()

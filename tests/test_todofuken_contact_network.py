from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TODOfUKEN = ROOT / "todofuken"
sys.path.insert(0, str(TODOfUKEN))

from contact_network import (Boundary, Edge, analyze_boundary_pair, analyze_boundary_profile, capsule_intervals,
                              radii_to_units, _radius_label, _segment_contact, _near_components)


class CurvedBoundaryProximityTests(unittest.TestCase):
    def test_curved_polyline_is_measured_without_parallel_angle_gate(self):
        source = Edge(0, 0, 0, 1000, 0)
        target_1 = Edge(0, 0, 50, 500, 50)
        target_2 = Edge(1, 500, 50, 1000, 250)
        intervals = capsule_intervals(source, target_1, 60.0)
        intervals += capsule_intervals(source, target_2, 60.0)
        intervals.sort()
        merged = []
        for lo, hi in intervals:
            if not merged or lo > merged[-1][1] + 1e-10:
                merged.append([lo, hi])
            else:
                merged[-1][1] = max(merged[-1][1], hi)
        near_units = source.length * sum(hi - lo for lo, hi in merged)
        self.assertGreater(near_units / 100.0, 5.0)
        self.assertLessEqual(near_units / 100.0, 10.0)

    def test_adjacent_target_segments_do_not_double_count_source_length(self):
        source = Edge(0, 0, 0, 1000, 0)
        left = Edge(0, 0, 50, 500, 50)
        right = Edge(1, 500, 50, 1000, 50)
        intervals = capsule_intervals(source, left, 60.0) + capsule_intervals(source, right, 60.0)
        intervals.sort()
        merged = []
        for lo, hi in intervals:
            if not merged or lo > merged[-1][1] + 1e-10:
                merged.append([lo, hi])
            else:
                merged[-1][1] = max(merged[-1][1], hi)
        length_km = source.length * sum(hi - lo for lo, hi in merged) / 100.0
        self.assertAlmostEqual(length_km, 10.0, places=8)

    def test_endpoint_cap_is_included(self):
        source = Edge(0, 0, 0, 1000, 0)
        target = Edge(0, 500, 100, 500, 200)
        intervals = capsule_intervals(source, target, 110.0)
        self.assertEqual(len(intervals), 1)
        length_km = source.length * (intervals[0][1] - intervals[0][0]) / 100.0
        self.assertGreater(length_km, 0.8)
        self.assertLess(length_km, 1.0)

    def test_exact_contact_classification_vv_ve_ee(self):
        vv = _segment_contact(Edge(0, 0, 0, 100, 0), Edge(0, 100, 0, 100, 100))
        ve = _segment_contact(Edge(0, 0, 0, 50, 50), Edge(0, 50, 0, 50, 100))
        ee = _segment_contact(Edge(0, 0, 0, 100, 0), Edge(0, 20, 0, 80, 0))
        self.assertEqual(vv["kind"], "VV")
        self.assertEqual(ve["kind"], "VE")
        self.assertEqual(ee["kind"], "EE")
        self.assertAlmostEqual(ee["overlap_units"], 60.0)

    def test_boundary_pair_counts_bent_near_boundary_on_both_sides(self):
        a_vertices = [(0, 0), (1000, 0), (1000, -100), (0, -100)]
        b_vertices = [(0, 50), (500, 50), (1000, 250), (1000, 500), (0, 500)]

        def boundary(name, vertices):
            edges = [Edge(i, *vertices[i], *vertices[(i + 1) % len(vertices)])
                     for i in range(len(vertices))]
            xs = [p[0] for p in vertices]
            ys = [p[1] for p in vertices]
            return Boundary(name, vertices, edges,
                            (min(xs), min(ys), max(xs), max(ys)),
                            sum(edge.length for edge in edges))

        result = analyze_boundary_pair(boundary("A", a_vertices),
                                       boundary("B", b_vertices), [0, 60])
        self.assertIsNotNone(result)
        near = result["near_lengths"]["0.600"]
        self.assertGreater(near["a_km"], 5.0)
        self.assertGreater(near["b_km"], 5.0)
        self.assertGreater(near["balanced_km"], 5.0)

    def test_collinear_overlap_is_edge_edge_even_with_shared_endpoint(self):
        contact = _segment_contact(Edge(0, 0, 0, 100, 0),
                                   Edge(0, 0, 0, 60, 0))
        self.assertEqual(contact["kind"], "EE")
        self.assertAlmostEqual(contact["overlap_units"], 60.0)

    def test_shared_edge_reports_positive_coincident_boundary_length(self):
        def boundary(name, vertices):
            edges = [Edge(i, *vertices[i], *vertices[(i + 1) % len(vertices)])
                     for i in range(len(vertices))]
            xs = [p[0] for p in vertices]
            ys = [p[1] for p in vertices]
            return Boundary(name, vertices, edges,
                            (min(xs), min(ys), max(xs), max(ys)),
                            sum(edge.length for edge in edges))

        a = boundary("A", [(0, 0), (100, 0), (100, 100), (0, 100)])
        b = boundary("B", [(0, 0), (100, 0), (100, -100), (0, -100)])
        result = analyze_boundary_pair(a, b, [0, 3])
        self.assertEqual(result["ee_features"], 1)
        self.assertAlmostEqual(result["coincident_boundary_a_km"], 1.0)
        self.assertAlmostEqual(result["coincident_boundary_b_km"], 1.0)


    def test_sub_ten_meter_radii_are_not_quantized_to_zero(self):
        units = radii_to_units([0.000229, 0.001, 0.01])
        self.assertEqual(units, [0.0229, 0.1, 1.0])
        self.assertEqual(_radius_label(units[0] / 100.0), "0.000229")
        self.assertEqual(_radius_label(units[1] / 100.0), "0.001")
        self.assertEqual(_radius_label(units[2] / 100.0), "0.010")

    def test_disjoint_segments_have_no_exact_contact(self):
        result = _segment_contact(Edge(0, 0, 0, 100, 0), Edge(0, 0, 10, 100, 10))
        self.assertIsNone(result)


    def test_adjacent_edges_merge_into_one_contiguous_run(self):
        vertices = [(0, 0), (10, 0), (10, 10), (0, 10)]
        edges = [Edge(i, *vertices[i], *vertices[(i + 1) % len(vertices)])
                 for i in range(len(vertices))]
        components = _near_components(edges, {
            0: [(0.5, 1.0)],
            1: [(0.0, 0.5)],
        })
        self.assertEqual(len(components), 1)
        self.assertAlmostEqual(components[0]["length_km"], 0.1)
        self.assertFalse(components[0]["wraps"])

    def test_disconnected_near_runs_are_counted_separately(self):
        vertices = [(0, 0), (10, 0), (10, 10), (0, 10)]
        edges = [Edge(i, *vertices[i], *vertices[(i + 1) % len(vertices)])
                 for i in range(len(vertices))]
        components = _near_components(edges, {0: [(0.1, 0.2), (0.6, 0.9)]})
        self.assertEqual(len(components), 2)
        self.assertAlmostEqual(components[0]["length_km"], 0.03)
        self.assertAlmostEqual(components[1]["length_km"], 0.01)

    def test_first_and_last_runs_merge_across_closed_ring_seam(self):
        vertices = [(0, 0), (10, 0), (10, 10), (0, 10)]
        edges = [Edge(i, *vertices[i], *vertices[(i + 1) % len(vertices)])
                 for i in range(len(vertices))]
        components = _near_components(edges, {
            0: [(0.0, 0.2)],
            1: [(0.2, 0.4)],
            3: [(0.8, 1.0)],
        })
        self.assertEqual(len(components), 2)
        self.assertTrue(components[0]["wraps"])
        self.assertAlmostEqual(components[0]["start_km"], 0.38)
        self.assertAlmostEqual(components[0]["end_km"], 0.02)
        self.assertAlmostEqual(components[0]["length_km"], 0.04)
        self.assertAlmostEqual(components[1]["length_km"], 0.02)


    def test_nearest_point_profile_and_distance_integral(self):
        source_edge = Edge(0, 0, 0, 100, 0)
        target_edge = Edge(0, 0, 10, 100, 10)
        source = Boundary("A", [(0, 0), (100, 0)], [source_edge],
                          (0, 0, 100, 0), 100.0)
        target = Boundary("B", [(0, 10), (100, 10)], [target_edge],
                          (0, 10, 100, 10), 100.0)
        profile = analyze_boundary_profile(source, target, [{
            "start_km": 0.0, "end_km": 1.0,
            "length_km": 1.0, "wraps": False,
        }], step_m=2.0)

        self.assertAlmostEqual(profile["near_length_m"], 1000.0)
        self.assertEqual(profile["component_count"], 1)
        self.assertEqual(profile["sample_count"], 501)
        self.assertAlmostEqual(profile["mean_distance_m"], 100.0)
        self.assertAlmostEqual(profile["distance_integral_m2"], 100000.0)
        self.assertAlmostEqual(profile["samples"][250]["target_s_km"], 0.5)
        self.assertAlmostEqual(profile["samples"][250]["distance_m"], 100.0)

    def test_profile_rejects_nonpositive_step(self):
        edge = Edge(0, 0, 0, 100, 0)
        boundary = Boundary("A", [(0, 0), (100, 0)], [edge],
                            (0, 0, 100, 0), 100.0)
        with self.assertRaises(ValueError):
            analyze_boundary_profile(boundary, boundary, [], step_m=0.0)


if __name__ == "__main__":
    unittest.main()
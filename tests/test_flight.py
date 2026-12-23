"""Flight and coverage metrics of a finished plan (experiments/flight.py, routing.leg_polylines)."""
import math

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from experiments.flight import flight_metrics, overlap_fraction
from routing import build_voxels, distance_matrix, leg_polylines
from tests.synthetic_meshes import l_house

LIMITS = {"speed_mps": 2.0, "yaw_rate_rps": 1.0, "turn_deg": 45.0}


def test_overlap_is_the_area_share_seen_twice():
    vis = csr_matrix(np.array([[1, 0], [1, 1], [0, 1], [0, 0]]))
    areas = np.array([1.0, 1.0, 2.0, 5.0])  # the unseen face stays out of the denominator
    assert overlap_fraction(vis, areas, [0, 1]) == pytest.approx(0.25)
    assert overlap_fraction(vis, areas, [0]) == 0.0
    assert overlap_fraction(vis, areas, []) == 0.0


def _square(side: float) -> list:
    corners = np.array([[0, 0, 0], [side, 0, 0], [side, side, 0], [0, side, 0]], dtype=float)
    return [np.stack([corners[i], corners[(i + 1) % 4]]) for i in range(4)]


def test_square_tour_has_four_right_angle_turns():
    got = flight_metrics(_square(10.0), np.zeros(4), **LIMITS)
    assert got["n_turns"] == 4
    assert got["turn_angle_deg"] == pytest.approx(360.0)
    assert got["flown_length"] == pytest.approx(40.0)
    assert got["flight_time_s"] == pytest.approx(20.0)  # no yaw change: 40 m at 2 m/s


def test_slow_yaw_sets_the_leg_time():
    yaws = np.array([0.0, math.pi, 0.0, math.pi])  # half a turn per leg at 1 rad/s beats 1 m at 2 m/s
    assert flight_metrics(_square(1.0), yaws, **LIMITS)["flight_time_s"] == pytest.approx(4 * math.pi)


def test_yaw_wraps_around():
    yaws = np.array([math.pi - 0.1, -math.pi + 0.1, math.pi - 0.1, -math.pi + 0.1])
    assert flight_metrics(_square(1.0), yaws, **LIMITS)["flight_time_s"] == pytest.approx(4 * 0.5)


def test_out_and_back_turns_twice_and_straight_points_do_not_count():
    a, mid, b = np.array([0.0, 0, 0]), np.array([1.0, 0, 0]), np.array([2.0, 0, 0])
    got = flight_metrics([np.stack([a, mid, b]), np.stack([b, a])], np.zeros(2), **LIMITS)
    assert got["n_turns"] == 2
    assert got["turn_angle_deg"] == pytest.approx(360.0)


def test_legs_add_up_to_the_tour_length_the_matrix_reports():
    grid = build_voxels(l_house(), res=0.25, inflate=0.25)
    points = np.array([[3.0, -1.0, 1.0], [-1.0, 3.0, 1.0], [3.0, 3.0, 1.0], [-1.0, -1.0, 1.0]])
    D = distance_matrix(points, grid)
    tour = [0, 1, 3, 2]  # 0 to 1 has no line of sight
    legs = leg_polylines(points, grid, D, tour)
    assert len(legs) == 4
    for leg, (a, b) in zip(legs, zip(tour, tour[1:] + tour[:1])):
        assert leg[0] == pytest.approx(points[a]) and leg[-1] == pytest.approx(points[b])
        assert np.linalg.norm(np.diff(leg, axis=0), axis=1).sum() == pytest.approx(D[a, b])
    assert any(len(leg) > 2 for leg in legs)  # at least one leg bends around the building

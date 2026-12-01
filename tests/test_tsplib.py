"""TSPLIB instances with published optima (fixtures in tests/fixtures/tsplib/)."""
import os
from pathlib import Path

import pytest

from tsp import solve_tour, tour_length
from tsp.tsplib import load_euc2d

FIX = Path(__file__).parent / "fixtures" / "tsplib"
OPT = {"eil51": 426, "berlin52": 7542}
SIZE = {"eil51": 51, "berlin52": 52}


@pytest.mark.parametrize("name", OPT)
def test_fixture_shape(name):
    assert load_euc2d(FIX / f"{name}.tsp").shape == (SIZE[name], SIZE[name])


def test_nint_rounds_half_up(tmp_path):
    # points 2.5 apart: TSPLIB nint gives 3, np.rint would give 2
    f = tmp_path / "t.tsp"
    f.write_text("NODE_COORD_SECTION\n1 0 0\n2 2.5 0\nEOF\n")
    assert load_euc2d(f)[0, 1] == 3


@pytest.mark.parametrize("name", OPT)
def test_two_opt_gap_below_10pct(name):
    D = load_euc2d(FIX / f"{name}.tsp")
    L = tour_length(D, solve_tour(D, "2opt"))
    assert OPT[name] <= L < 1.10 * OPT[name]


@pytest.mark.skipif(not os.environ.get("LKH_BIN"), reason="needs LKH_BIN")
@pytest.mark.parametrize("name", OPT)
def test_lkh_reaches_opt(name):
    D = load_euc2d(FIX / f"{name}.tsp")
    assert tour_length(D, solve_tour(D, "lkh", runs=5)) == OPT[name]

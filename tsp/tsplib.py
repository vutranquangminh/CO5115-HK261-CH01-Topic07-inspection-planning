"""Reader for TSPLIB EUC_2D instances (eil51, berlin52, ...), used as fixtures with known optima."""
from __future__ import annotations

from pathlib import Path

import numpy as np


def load_euc2d(path) -> np.ndarray:
    """Distance matrix with the TSPLIB95 convention d_ij = nint(||p_i - p_j||).

    nint(x) = floor(x + 0.5); np.rint would round halves to even and change the optimum.
    """
    lines = Path(path).read_text().splitlines()
    i = lines.index("NODE_COORD_SECTION") + 1
    P = np.array([l.split()[1:3] for l in lines[i:] if l.strip() not in ("", "EOF")], float)
    return np.floor(np.linalg.norm(P[:, None] - P[None], axis=-1) + 0.5)

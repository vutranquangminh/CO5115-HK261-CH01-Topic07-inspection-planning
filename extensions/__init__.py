"""TV5: the joint problem (choose viewpoints and the tour together).

Public functions:
- tour_length, coverage, two_opt: closed-tour length, covered area fraction, 2-opt local search
- distance_aware_greedy: greedy set cover with a flight-detour term in the cost
- aco_joint: MAX-MIN Ant System building the viewpoint set and the tour at once
- exact_small: exact joint optimum and best two-phase answer for |V| <= 16
- corner_instance: hand-built instance where two-phase planning is provably worse
- box_scene: synthetic box scene standing in for geometry/ and routing/
"""

from .aco import aco_joint
from .counterexample import corner_instance
from .exact import exact_small
from .greedy import distance_aware_greedy
from .synthetic import box_scene
from .tour import coverage, tour_length, two_opt

__all__ = [
    "tour_length",
    "two_opt",
    "coverage",
    "distance_aware_greedy",
    "aco_joint",
    "exact_small",
    "corner_instance",
    "box_scene",
]

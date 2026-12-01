"""Experiment runner and statistics. Scaling plots live in ``experiments.scaling``."""
from .runner import evaluate, prepare_instance, run_config, run_grid
from .stats import holm, pairwise_wilcoxon, summarize, wilcoxon_signed_rank

__all__ = [
    "evaluate",
    "holm",
    "pairwise_wilcoxon",
    "prepare_instance",
    "run_config",
    "run_grid",
    "summarize",
    "wilcoxon_signed_rank",
]

"""Dynbench: calibrated evaluation of protein conformational dynamics generators.

Each metric is interpreted against a target-removed baseline, an operational
reference and independent replicate agreement. The resulting verdict separates
measurement limits from model performance instead of reporting an uncalibrated
leaderboard score.
"""

from .protocol import evaluate_protein, aggregate, verdict_for_metric
from . import metrics, anchors

__all__ = ["evaluate_protein", "aggregate", "verdict_for_metric", "metrics", "anchors"]

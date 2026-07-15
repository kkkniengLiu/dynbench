"""dynbench — dynamics-learnability benchmark for generative MD models.

Core idea: for every metric, anchor the model against a trivial (equilibrium-only)
baseline and a leaked oracle (best learnable from the reference's own data), so the
benchmark reports a *learnability verdict* (saturated / data-limited / model-limited),
not just a leaderboard number.
"""

from .protocol import evaluate_protein, aggregate, verdict_for_metric
from . import metrics, anchors

__all__ = ["evaluate_protein", "aggregate", "verdict_for_metric", "metrics", "anchors"]

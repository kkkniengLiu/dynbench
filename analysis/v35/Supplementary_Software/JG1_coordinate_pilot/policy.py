"""Isolated reporting wrapper, not a replacement of the frozen scorer.

No inference, trajectory scoring, tolerance fitting or model ranking here.
Contract keys are explicit bindings, not independently verified provenance.
"""
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class Contract:
    clock: str
    cohort: str
    scorer: str
    comparator_regime: str

    def __post_init__(self):
        for value in (self.clock, self.cohort, self.scorer, self.comparator_regime):
            if not isinstance(value, str) or not value.strip():
                raise ValueError('Explicit nonempty contract identifiers required')


def reference_status(gap, low, high, median_support, gap_threshold=0.30,
                     support_threshold=3):
    """Existing operational rule, with support-limited reason taking precedence."""
    values = (gap, low, high, median_support, gap_threshold, support_threshold)
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or
           not math.isfinite(v) for v in values):
        raise ValueError('Finite numeric support evidence required')
    if low > high or not (-1 <= gap <= 1 and -1 <= low <= high <= 1):
        raise ValueError('Invalid interval for a difference of pass proportions')
    if not (0 <= median_support <= 7 and 0 < gap_threshold <= 1
            and 0 <= support_threshold <= 7):
        raise ValueError('Invalid support or threshold')
    if median_support < support_threshold:
        return 'support-limited'
    if gap < gap_threshold or not (low > 0 or high < 0):
        return 'range-limited'
    return 'resolved'


def compose(*, ordered, candidate_contract, reference_contract,
            reference_verdict, metric_names, metrics, l4_status):
    """Record raw votes and outer policy separately; no event-prediction gating.

    Missing L4 remains non-pass in the legacy raw statistic, but is visibly
    unevaluable in the formal wrapper rather than labelled observed failure.
    """
    if not isinstance(ordered, bool):
        raise ValueError('ordered must be explicit bool')
    if len(metric_names) != 7 or len(set(metric_names)) != 7:
        raise ValueError('Exactly seven pinned temporal metrics required')
    allowed = {None, 'NA', 'SATURATED', 'DATA-LIMITED', 'MODEL-LIMITED', 'MODEL-FAILS', 'MODEL-OK'}
    verdicts = {m: metrics.get(m, {}).get('verdict') for m in metric_names}
    if any(v not in allowed for v in verdicts.values()):
        raise ValueError('Unknown metric verdict')
    informative = [v for v in verdicts.values() if v not in (None, 'NA', 'SATURATED')]
    n = len(informative)
    n_ok = informative.count('MODEL-OK')
    majority = n_ok / n >= .5 if n else None
    raw = bool(majority and l4_status == 'VALID') if n else None
    if not ordered:
        formal, reason = 'NA', 'no_temporal_claim'
    else:
        if not isinstance(candidate_contract, Contract) or candidate_contract != reference_contract:
            raise ValueError('Candidate/reference contract mismatch or missing binding')
        if reference_verdict not in ('resolved', 'range-limited', 'support-limited'):
            raise ValueError('Unresolved reference-policy provenance')
        if reference_verdict != 'resolved':
            formal, reason = 'NR', reference_verdict
        elif not n:
            formal, reason = 'UNDEFINED', 'no_informative_protein_metrics'
        elif l4_status not in ('VALID', 'INVALID_GEOMETRY', 'TOO_HOT_OR_DIVERGED', 'TOO_COLD'):
            formal, reason = 'UNEVALUABLE', 'missing_or_unsupported_L4_status'
        else:
            formal = 'PASS' if raw else 'NON_PASS'
            reason = 'joint_criteria' if raw else 'temporal_or_geometry_criterion_not_met'
    return dict(metric_verdicts=verdicts, n_informative=n, n_ok=n_ok,
                temporal_majority=majority, l4_status=l4_status,
                raw_post_gate_pass=raw, reference_status=reference_verdict,
                formal_status=formal, reason=reason,
                prediction_eligibility='not_decided_by_this_wrapper')

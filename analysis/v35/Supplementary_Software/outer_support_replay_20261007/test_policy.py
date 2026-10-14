import unittest
from dataclasses import replace
from policy import Contract, compose, reference_status

NAMES = tuple(f'm{i}' for i in range(7))
C = Contract('2ns/50frames/0-98ns/no_stitch', 'ATLAS73', 'hash-pinned', 'class-specific')


class PolicyTests(unittest.TestCase):
    def call(self, votes=('MODEL-OK',)*7, **kw):
        args = dict(ordered=True, candidate_contract=C, reference_contract=C,
                    reference_verdict='resolved', metric_names=NAMES,
                    metrics={m: {'verdict': v} for m, v in zip(NAMES, votes)}, l4_status='VALID')
        args.update(kw)
        return compose(**args)

    def test_ci_requirement_legacy_counterexample(self):
        self.assertEqual(reference_status(.4, -.01, .8, 4), 'range-limited')

    def test_boundary_gap_and_support_inclusive(self):
        self.assertEqual(reference_status(.3, .01, .7, 3), 'resolved')

    def test_ci_touching_zero_is_unresolved(self):
        self.assertEqual(reference_status(.3, 0., .7, 3), 'range-limited')

    def test_support_reason_precedes_range(self):
        self.assertEqual(reference_status(.01, -.01, .04, 2), 'support-limited')

    def test_invalid_support_values(self):
        for v in (float('nan'), float('inf'), None, True):
            with self.subTest(v=v), self.assertRaises(ValueError):
                reference_status(v, 0., .5, 4)
        with self.assertRaises(ValueError):
            reference_status(.4, .8, .3, 4)

    def test_NR_overrides_raw_pass(self):
        r = self.call(reference_verdict='range-limited')
        self.assertTrue(r['raw_post_gate_pass'])
        self.assertEqual(r['formal_status'], 'NR')

    def test_unordered_NA_even_with_votes(self):
        self.assertEqual(self.call(ordered=False)['formal_status'], 'NA')

    def test_contract_fields_cannot_mix(self):
        for field in ('clock', 'cohort', 'scorer', 'comparator_regime'):
            with self.subTest(field=field), self.assertRaises(ValueError):
                self.call(reference_contract=replace(C, **{field:'different'}))

    def test_no_support_not_observed_failure(self):
        r = self.call(votes=('NA',)*7)
        self.assertEqual(r['formal_status'], 'UNDEFINED')
        self.assertIsNone(r['raw_post_gate_pass'])

    def test_data_limited_in_denominator(self):
        r = self.call(votes=('MODEL-OK', 'DATA-LIMITED', 'DATA-LIMITED'))
        self.assertEqual(r['n_informative'], 3)
        self.assertEqual(r['formal_status'], 'NON_PASS')

    def test_half_pass_inclusive(self):
        self.assertEqual(self.call(votes=('MODEL-OK', 'DATA-LIMITED'))['formal_status'], 'PASS')

    def test_geometry_gate(self):
        for status in ('INVALID_GEOMETRY', 'TOO_HOT_OR_DIVERGED', 'TOO_COLD'):
            self.assertEqual(self.call(l4_status=status)['formal_status'], 'NON_PASS')

    def test_model_fails_valid_state(self):
        self.assertEqual(self.call(votes=('MODEL-FAILS',))['formal_status'], 'NON_PASS')

    def test_missing_geometry_explicit(self):
        self.assertEqual(self.call(l4_status=None)['formal_status'], 'UNEVALUABLE')

    def test_unknown_state_rejected(self):
        with self.assertRaises(ValueError):
            self.call(votes=('MISSING',))
        with self.assertRaises(ValueError):
            self.call(reference_verdict='assumed')


if __name__ == '__main__':
    unittest.main(verbosity=2)

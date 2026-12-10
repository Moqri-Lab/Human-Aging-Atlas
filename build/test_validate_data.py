"""Regression tests for source-replay comparison helpers."""

import unittest

from validate_data import fail, require_source_value


class RequireSourceValueTests(unittest.TestCase):
    def test_upper_bound_pvalue_matches_source_despite_spacing(self):
        # probability() tags below-threshold p-values with qualifier
        # "upper_bound" (see v4_gene_sources.py); the raw source cell can
        # use different spacing around the "<" than the generated display
        # string does, so the comparison must fall back to the numeric
        # value rather than the literal display text.
        actual = {"value": 0.001, "display": "<0.001", "qualifier": "upper_bound"}
        require_source_value(actual, "< 0.001", "test")

    def test_mismatched_upper_bound_value_still_fails(self):
        actual = {"value": 0.001, "display": "<0.001", "qualifier": "upper_bound"}
        with self.assertRaises(AssertionError):
            require_source_value(actual, "< 0.002", "test")


if __name__ == "__main__":
    unittest.main()

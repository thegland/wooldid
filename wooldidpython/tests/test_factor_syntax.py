"""Regression tests for factor operators in Stata-style commands."""

import unittest

import pandas as pd

from wooldid import WooldidError
from wooldid._syntax import parse_command


class FactorSyntaxTests(unittest.TestCase):
    def setUp(self):
        self.data = pd.DataFrame([[1, 1, 1, 1, 1, 1]], columns=["y", "i", "t", "onset", "g", "x"])

    def controls(self, term):
        cmd = parse_command(f"y i t onset, controls({term})", data=self.data, current=True)
        return cmd.options["controls"]

    def test_levels_and_interactions(self):
        for term in ("12bn.g", "ib-123.g", "i12b34.g", "i(12 34).g", "ib(last).g"):
            with self.subTest(term=term):
                self.assertEqual(self.controls(term), term)
        self.assertEqual(self.controls("IB12.g##c.x"), "ib12.g x ib12.g#c.x")

    def test_long_numeric_suffix_is_part_of_a_plain_name(self):
        # Without a dot, the operator match must fail and leave the name intact.
        name = "x" + "0" * 28
        self.data[name] = 1
        self.assertEqual(self.controls(name), name)

    def test_invalid_operator_after_long_level(self):
        # The dot allows the prefix to match, but x is not a factor operator.
        term = "ib" + "0" * 28 + "x.g"
        with self.assertRaises(WooldidError) as caught:
            self.controls(term)
        self.assertEqual(caught.exception.rc, 198)
        self.assertEqual(caught.exception.message, f"{term} invalid name\n(error in option controls())")

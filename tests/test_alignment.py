import itertools
import unittest

from classic import fitting_align, local_align
from space_efficient import space_efficient_fitting_align, space_efficient_local_align


def scoring(match, mismatch, gap):
    return {
        left: {
            right: gap if "-" in (left, right) else match if left == right else mismatch
            for right in "ABXY-"
        }
        for left in "ABXY-"
    }


class AlignmentTests(unittest.TestCase):
    def test_local_alignment_can_restart_after_a_mismatch(self):
        score, left, right = space_efficient_local_align("XAB", "YAB", scoring(1, -1, -1))
        self.assertEqual((score, left, right), (2, "AB", "AB"))

    def test_local_alignment_with_no_positive_match_is_empty(self):
        self.assertEqual(
            space_efficient_local_align("AAA", "BBB", scoring(1, -1, -1)),
            (0, "", ""),
        )

    def test_both_modes_match_classic_and_reconstruct_at_that_score(self):
        strings = ["".join(chars) for length in range(6)
                   for chars in itertools.product("AB", repeat=length)]
        modes = (
            (fitting_align, space_efficient_fitting_align),
            (local_align, space_efficient_local_align),
        )

        for scheme in ((1, -1, -1), (3, -2, -1), (2, -3, -4)):
            delta = scoring(*scheme)
            for short, reference in itertools.product(strings, repeat=2):
                for classic, efficient in modes:
                    expected, _ = classic(short, reference, delta)
                    actual, left, right = efficient(short, reference, delta)
                    diagnostic = (scheme, classic.__name__, short, reference, left, right)
                    self.assertEqual(expected, actual, diagnostic)
                    self.assertEqual(len(left), len(right), diagnostic)
                    self.assertEqual(actual, sum(delta[a][b] for a, b in zip(left, right)), diagnostic)
                    self.assertIn(right.replace("-", ""), reference, diagnostic)
                    if classic is fitting_align:
                        self.assertEqual(left.replace("-", ""), short, diagnostic)
                    else:
                        self.assertIn(left.replace("-", ""), short, diagnostic)


if __name__ == "__main__":
    unittest.main()

import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from count_polyT import K_MAX, K_MIN, count_runs  # noqa: E402


def brute_force(seqs):
    """Canonical count of T^k the way jellyfish -C does it: every k-window that is T^k or A^k."""
    out = {}
    for k in range(K_MIN, K_MAX + 1):
        t, a = "T" * k, "A" * k
        out[k] = sum(s[i:i + k] in (t, a) for s in seqs for i in range(len(s) - k + 1))
    return out


class CountPolyT(unittest.TestCase):
    def test_matches_brute_force(self):
        rng = random.Random(1)
        # Biased toward T/A so long runs appear; N breaks runs like in jellyfish
        seqs = ["".join(rng.choice("TTTTAAACGN") for _ in range(rng.randint(1, 150))) for _ in range(300)]
        seqs.append("T" * 60)  # longer than K_MAX
        lines = []
        for i, s in enumerate(seqs):
            lines.append(f">r{i}\n")
            # split some records over several lines
            lines += [s[j:j + 40] + "\n" for j in range(0, len(s), 40)] if i % 2 else [s + "\n"]
        self.assertEqual(count_runs(lines), brute_force(seqs))

    def test_lowercase_and_empty(self):
        self.assertEqual(count_runs([">a\n", "tttt\n"])[3], 2)
        self.assertEqual(set(count_runs([]).values()), {0})


if __name__ == "__main__":
    unittest.main()

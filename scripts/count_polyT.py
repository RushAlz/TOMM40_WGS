#!/usr/bin/env python3
"""Count poly-T k-mers (k = 3..50) in FASTA reads read from stdin.

Gives the same numbers as `jellyfish count -C -m k` followed by
`jellyfish query <T*k>` for every k, in one pass: a canonical count of T^k
equals the overlapping occurrences of T^k plus A^k, and a maximal run of
length L holds L - k + 1 of them.

Output: one line per k, "k<TAB>count".
"""
import re
import sys

K_MIN, K_MAX = 3, 50
RUN = re.compile(r"T{%d,}|A{%d,}" % (K_MIN, K_MIN))


def count_runs(lines):
    """Return {k: count} for k in K_MIN..K_MAX from FASTA lines."""
    run_lengths = {}
    seq = []

    def flush():
        for m in RUN.finditer("".join(seq).upper()):
            n = m.end() - m.start()
            run_lengths[n] = run_lengths.get(n, 0) + 1
        seq.clear()

    for line in lines:
        if line.startswith(">"):
            flush()
        else:
            seq.append(line.strip())
    flush()

    return {k: sum(c * (n - k + 1) for n, c in run_lengths.items() if n >= k)
            for k in range(K_MIN, K_MAX + 1)}


if __name__ == "__main__":
    for k, c in count_runs(sys.stdin).items():
        print(f"{k}\t{c}")

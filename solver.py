"""Exact integer solver for OEIS A329851, n=0..19.

The solver counts zero final differences on the A131502 domain 1..n+1
(A131502 uses half this count). At n=0 that domain is {1}, so the zero
count is 0; A329851 still uses {0}.
Requires NumPy. Worker threads share the previous histogram layer.
"""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, permutations
from math import comb, factorial, gcd, prod
import numpy as np


def weights_for(n):
    """Return compressed core weights, outside weights, residue and scale."""
    # Tested split boundaries, measured from the nearest end of Pascal's row.
    low, high = (0 if n <= 7 else 2), n // 2 + 1
    if n in (14, 16):
        low = 4
    if n in (15, 18, 19):
        low = 3
    if n >= 17:
        high -= 1

    core, outer = [], []
    for i in range(n + 1):
        group = core if low <= min(i, n - i) < high else outer
        group.append((-1)**i * comb(n, i))

    core.sort(key=lambda w: (abs(w), w))
    residue = core[0]
    scale = gcd(*(w - residue for w in core)) or 1
    return [(w - residue) // scale for w in core], outer, residue, scale


def histogram(hist, subset, weight):
    """Build (minimum score, frequency array) from smaller histograms."""
    shifted = []
    for i, v in enumerate(subset):
        low, counts = hist[subset[:i] + subset[i + 1:]]
        shifted.append((low + weight * v, counts))

    low = min(start for start, _ in shifted)
    end = max(start + len(counts) for start, counts in shifted)
    counts = np.zeros(end - low, dtype=np.uint32)
    for start, smaller in shifted:
        offset = start - low
        counts[offset:offset + len(smaller)] += smaller
    return low, counts


def solve(n, workers=4, show_histogram=None):
    """Return (A329851 sum, A131502-domain zero count, permutation count).

    For an optional core subset, print its nonzero histogram frequencies
    using actual, uncompressed core scores. The string 'first' chooses
    the first subset. These are partial scores unless the outer block is empty.
    """
    values = tuple(range(n + 1))
    core, outer, residue, scale = weights_for(n)

    # Equal outside weights share an order; odd n also permits sign reversal.
    sign = 2 if n % 2 and outer else 1
    multiplicity = sign * prod(factorial(c) for c in Counter(outer).values())
    orders = np.array([p for p in set(permutations(outer))
                       if sign == 1 or p[0] < 0], dtype=np.int32)

    hist = {(): (0, np.array([1], dtype=np.uint32))}
    # Keep only the previous layer; calculate the final layer on demand.
    for size, weight in enumerate(core[:-1], 1):
        hist = {s: histogram(hist, s, weight)
                for s in combinations(values, size)}

    if show_histogram is not None:
        s = values[:len(core)] if show_histogram == "first" else show_histogram
        if len(s) != len(core) or tuple(sorted(set(s))) != s or not set(s) <= set(values):
            raise ValueError(f"Choose {len(core)} distinct increasing values from 0..{n}.")
        low, counts = histogram(hist, s, core[-1])
        print(f"# Core subset: {s}; original-score frequencies")
        print("score frequency")
        for j, count in enumerate(counts):
            if count:
                print(residue * sum(s) + scale * (low + j), int(count))
        print(f"# Sum of core frequencies: {int(counts.sum(dtype=np.int64))}")

    # Reflecting all values v -> n-v preserves the absolute sum and zeros.
    subsets = []
    for s in combinations(values, len(core)):
        mirror = tuple(n - v for v in reversed(s))
        if s <= mirror:
            subsets.append((s, 1 if s == mirror else 2))

    def evaluate(batch):
        total = zeros = coverage = 0
        for subset, reflection in batch:
            low, counts = histogram(hist, subset, core[-1])
            offset = residue * sum(subset) + scale * low
            remaining = np.array(sorted(set(values) - set(subset)), dtype=np.int32)
            x = -offset - orders @ remaining

            # C[j] counts bins below j; W[j] sums their lattice scores.
            C = np.r_[0, np.cumsum(counts, dtype=np.int64)]
            W = np.r_[0, np.cumsum(counts * (scale * np.arange(len(counts),
                                                             dtype=np.int64)))]
            j = np.clip(x // scale + 1, 0, len(counts))
            payoff = x * (2 * C[j] - C[-1]) + W[-1] - 2 * W[j]

            # A full score is zero precisely at a matching lattice bin.
            match = (x % scale == 0) & (x >= 0) & (x < scale * len(counts))
            zero_count = int(counts[x[match] // scale].sum(dtype=np.int64))
            # Small int64 batches avoid overflow before Python integer sums.
            subtotal = sum(map(int, np.add.reduceat(payoff, np.arange(0, len(payoff), 512))))
            factor = reflection * multiplicity
            total += factor * subtotal
            zeros += factor * zero_count
            coverage += factor * len(orders) * int(C[-1])
        return total, zeros, coverage

    # Thread workers read the same histogram dictionary, not separate copies.
    batches = [subsets[i::workers] for i in range(workers)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        total, zeros, coverage = map(sum, zip(*pool.map(evaluate, batches)))
    # At n=0 the zeroth difference is the number itself. A131502 uses {1},
    # not the A329851 input {0}; there are no zero differences in {1}.
    return total, zeros if n else 0, coverage


def main():
    """Run all indices or a selected index, with optional histogram output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", nargs="?", type=int, help="index 0..19; omit for all")
    parser.add_argument("--workers", type=int, default=4, help="CPU threads (default 4)")
    parser.add_argument("--histogram", nargs="?", const="first",
                        help="print first core histogram, or comma-separated core values")
    args = parser.parse_args()
    if args.n is not None and not 0 <= args.n <= 19 or args.workers < 1:
        parser.error("n must be 0..19 and workers must be positive")
    if args.histogram is not None and args.n is None:
        parser.error("select one n when printing a histogram")
    chosen = args.histogram
    if chosen not in (None, "first"):
        chosen = tuple(map(int, chosen.split(",")))
    print("n A329851 zero_differences A131502 permutations")
    for n in range(20) if args.n is None else (args.n,):
        value, zeros, coverage = solve(n, args.workers, chosen)
        print(n, value, zeros, zeros // 2, coverage, flush=True)


if __name__ == "__main__":
    main()

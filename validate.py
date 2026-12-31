"""Recompute n=0..19 and perform four reproducible validation checks."""

import argparse
import csv
from itertools import permutations
from math import factorial
from time import perf_counter
from solver import solve

# Published A329851 terms, n=0..13: https://oeis.org/A329851
PUBLISHED = (
    0, 2, 12, 120, 1320, 17856, 273056, 4772624, 92626944,
    1986317024, 46556867456, 1184827221584, 32524270418432,
    958020105786536,
)
# Published A131502 terms, n=0..18: https://oeis.org/A131502
HALF_ZEROS = (
    0, 0, 1, 1, 8, 3, 136, 29, 928, 942, 66496, 6175, 2785856,
    205678, 11122048, 134432251, 8816046848, 623303057, 906019171328,
)


def brute_force(n):
    """Original definition: literal differences, no binomial coefficients."""
    total = zeros = 0
    for p in permutations(range(n + 1)):
        while len(p) > 1:
            p = tuple(b - a for a, b in zip(p, p[1:]))
        total += abs(p[0])
        zeros += p[0] == 0
    # A131502 uses {1} at n=0; for n>=1 translation does not change differences.
    return total, zeros if n else 0


def require(condition, message):
    """Fail with a clear message even if Python is run with -O."""
    if not condition:
        raise ArithmeticError(message)


def validate(workers=4):
    """Verify brute force, published A329851, published zeros and coverage."""
    rows = []
    for n in range(20):
        value, zeros, coverage = solve(n, workers)

        # 1. Independent small-case brute force (absolute sum and zeros).
        if n <= 8:
            require((value, zeros) == brute_force(n), f"Brute force failed at n={n}")

        # 2. Previously published sequence terms.
        if n <= 13:
            require(value == PUBLISHED[n], f"A329851 mismatch at n={n}")

        # 3. Published zero-difference sequence (conventional n=0 is 0).
        if n <= 18:
            expected_zeros = 2 * HALF_ZEROS[n]
            require(zeros == expected_zeros, f"A131502 mismatch at n={n}")

        # 4. Sum of actual histogram frequencies, with multiplicities.
        require(coverage == factorial(n + 1), f"Permutation coverage failed at n={n}")

        rows.append((n, value, zeros, zeros // 2, coverage))
        print(f"PASS n={n}: {value} | zeros={zeros} | permutations={coverage}", flush=True)

    print("PASS 1: literal brute force n=0..8")
    print("PASS 2: published A329851 n=0..13")
    print("PASS 3: published A131502 n=0..18")
    print("PASS 4: factorial coverage n=0..19")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", help="optional CSV file for newly verified results")
    args = parser.parse_args()
    start = perf_counter()
    rows = validate(args.workers)
    if args.output:
        with open(args.output, "w", encoding="ascii", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(("n", "a329851", "zero_differences", "a131502", "permutations"))
            writer.writerows(rows)
    print(f"Complete validation finished in {perf_counter() - start:.2f} seconds.")


if __name__ == "__main__":
    main()

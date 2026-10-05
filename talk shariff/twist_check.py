#!/usr/bin/env python3
"""
Search over integer triplets (r, c1, c2) and study the quantity

    D(r, c1, c2) = 2*r*c2 - (r-1)*c1^2          (Bogomolov-type discriminant)

For pairs of triplets sharing the same rank r and the same D, test whether they
are related by the "twist by O(k)" action, i.e. whether there is an integer k with

    c1' = c1 + k*r
    c2' = c2 + k*c1*(r-1) + k^2*(r-1)*r/2

Background
----------
These are exactly the Chern classes of V (x) O(k) for a rank-r sheaf V with
Chern classes (c1, c2) on a surface (c1 read as an integer multiple of H, H^2=1).
D is invariant under this action, so D = D' is necessary for the two triplets to
be twist-related, but NOT sufficient: the twist also forces c1 = c1' (mod r).
Given D = D', that congruence is necessary and sufficient.
"""

import argparse
from collections import defaultdict


def D(r, c1, c2):
    """The discriminant 2*r*c2 - (r-1)*c1^2."""
    return 2 * r * c2 - (r - 1) * c1 * c1


def twist(r, c1, c2, k):
    """Chern classes of (r, c1, c2) twisted by O(k). (r-1)*r is even => exact."""
    new_c1 = c1 + k * r
    new_c2 = c2 + k * c1 * (r - 1) + k * k * (r - 1) * r // 2
    return new_c1, new_c2


def find_twist_k(r, c1, c2, c1p, c2p):
    """
    Return integer k with (c1', c2') = twist(r, c1, c2, k), or None if no such
    integer k exists. Handles the degenerate r == 0 case gracefully.
    """
    if r != 0:
        dc1 = c1p - c1
        if dc1 % r != 0:
            return None
        k = dc1 // r
        if twist(r, c1, c2, k) == (c1p, c2p):
            return k
        return None

    # r == 0: c1' = c1 (k drops out of c1), and c2' = c2 - k*c1.
    if c1p != c1:
        return None
    if c1 == 0:
        return 0 if c2p == c2 else None
    if (c2 - c2p) % c1 == 0:
        return (c2 - c2p) // c1
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--r-min", type=int, default=2)
    ap.add_argument("--r-max", type=int, default=4)
    ap.add_argument("--c1-min", type=int, default=-6)
    ap.add_argument("--c1-max", type=int, default=6)
    ap.add_argument("--c2-min", type=int, default=-6)
    ap.add_argument("--c2-max", type=int, default=6)
    ap.add_argument("--max-examples", type=int, default=10,
                    help="How many counterexamples / matches to print.")
    args = ap.parse_args()

    # Sanity check: D really is invariant under the twist.
    for r in range(max(1, args.r_min), args.r_max + 1):
        for k in (-3, -1, 1, 2, 5):
            c1, c2 = 3, 1
            assert D(r, c1, c2) == D(r, *twist(r, c1, c2, k)), "D not twist-invariant!"

    # Group every triplet by (r, D).
    groups = defaultdict(list)
    total = 0
    for r in range(args.r_min, args.r_max + 1):
        for c1 in range(args.c1_min, args.c1_max + 1):
            for c2 in range(args.c2_min, args.c2_max + 1):
                groups[(r, D(r, c1, c2))].append((c1, c2))
                total += 1

    related_pairs = 0
    unrelated_pairs = 0
    counterexamples = []   # D = D' but NOT twist-related
    matches = []           # D = D' and twist-related (with the witnessing k)

    for (r, d), members in groups.items():
        m = len(members)
        for i in range(m):
            for j in range(i + 1, m):
                c1, c2 = members[i]
                c1p, c2p = members[j]
                k = find_twist_k(r, c1, c2, c1p, c2p)
                if k is None:
                    unrelated_pairs += 1
                    if len(counterexamples) < args.max_examples:
                        counterexamples.append((r, d, (c1, c2), (c1p, c2p)))
                else:
                    related_pairs += 1
                    if len(matches) < args.max_examples:
                        matches.append((r, d, (c1, c2), (c1p, c2p), k))

    print(f"Scanned {total} triplets over "
          f"r in [{args.r_min},{args.r_max}], "
          f"c1 in [{args.c1_min},{args.c1_max}], "
          f"c2 in [{args.c2_min},{args.c2_max}].")
    print(f"(r, D) groups with >= 2 members: "
          f"{sum(1 for v in groups.values() if len(v) >= 2)}")
    print(f"Same-D pairs that ARE twist-related:  {related_pairs}")
    print(f"Same-D pairs that are NOT twist-related: {unrelated_pairs}")
    print()

    print("Sample twist-related pairs (same r, same D, integer k exists):")
    for r, d, a, b, k in matches:
        print(f"  r={r} D={d}: {a} ~ {b}   (k={k})")
    print()

    print("Sample counterexamples (same r, same D, but NO integer k):")
    if not counterexamples:
        print("  none found in this range")
    for r, d, a, b in counterexamples:
        ca, cb = a[0], b[0]
        print(f"  r={r} D={d}: {a} vs {b}   "
              f"(c1 mod r: {ca % r} vs {cb % r})")


if __name__ == "__main__":
    main()

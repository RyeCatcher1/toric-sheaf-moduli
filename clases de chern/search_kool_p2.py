"""
search_kool_p2.py — Fast search for stable rank-2 toric vector bundles on P²
using Kool's notation and GIT stability criterion.

For rank 2 on P² with 3 rays:
  - Fix A₁ = A₂ = 0 (gauge)
  - Enumerate Δ₁(1), Δ₂(1), Δ₃(1) ≥ 1
  - A₃ is determined by c₁ constraint
  - 3 incidence patterns for lines: all equal, two equal, all distinct
  - Stability: for each point P, Σ_{i: p_i=P} Δ_i < (Σ Δ_i) / 2

Cross-validates against search_stable_p2.py results.
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import sys
import time
from fractions import Fraction
from itertools import product as iterproduct

import numpy as np

from toric_stability import fan_P2
from kool_bundle import KoolBundle, KoolFiltration, kool_to_klyachko


# --- Chern class computation (pure arithmetic for rank 2, P²) ---

def compute_c1_c2_kool_p2(A1, A2, A3, d1, d2, d3, pattern):
    """Compute c1, c2 for rank 2 on P² using Kool's Chern character formula.

    Parameters
    ----------
    A1, A2, A3 : int
        Starting indices for each ray.
    d1, d2, d3 : int
        Δ_i(1) for each ray (the single gap width for rank 2).
    pattern : str
        "all_equal", "two_equal_01", "two_equal_02", "two_equal_12", "all_distinct"
        Describes which p_i(1) lines coincide.

    Returns
    -------
    (c1, c2) : (int, int)
        c1 as coefficient of H, c2 as integer.

    On P², D_i = H for all i, so all divisor classes are multiples of H.
    Intersection: H² = 1.
    """
    r = 2

    # ch1 = -Σ_i (r·A_i + (r-1)·Δ_i(1)) · D_i
    #      = -Σ_i (2·A_i + Δ_i) · H
    #      = -(2(A1+A2+A3) + (d1+d2+d3)) · H
    ch1 = -(2 * (A1 + A2 + A3) + (d1 + d2 + d3))

    # ch2 = (1/2)(Σ A_i · H)² + (1/2)(Σ (A_i + Δ_i) · H)² - Σ #π_i
    # On P²: (Σ A_i · H)² = (A1+A2+A3)² · H² = (A1+A2+A3)²
    sum_A = A1 + A2 + A3
    sum_A_plus_D = (A1 + d1) + (A2 + d2) + (A3 + d3)

    term1 = Fraction(sum_A * sum_A, 2)
    term2 = Fraction(sum_A_plus_D * sum_A_plus_D, 2)

    # π-correction: #π_i(j) for each cone
    # For rank 2, j only goes to r=2 (j=1 and j=2)
    # The bifiltration χ_σ(λ1, λ2) = dim(E_ρ1(λ1) ∩ E_ρ2(λ2))
    # For rank 2 with lines p1, p2:
    #   χ(λ1, λ2):
    #     0 if λ1 < A_ρ1 or λ2 < A_ρ2
    #     depending on filtration values...
    #
    # Let me work this out for rank 2.
    # E_ρi(λ) = 0 for λ < Ai, p_i for Ai ≤ λ < Ai+di, C² for λ ≥ Ai+di
    #
    # For cone (ρ1, ρ2):
    # χ(λ1, λ2) = dim(E_ρ1(λ1) ∩ E_ρ2(λ2))
    #
    # Cases for each (λ1, λ2):
    #   E_ρ1(λ1) = 0 → χ = 0
    #   E_ρ2(λ2) = 0 → χ = 0
    #   E_ρ1(λ1) = C², E_ρ2(λ2) = C² → χ = 2
    #   E_ρ1(λ1) = C², E_ρ2(λ2) = p2 → χ = 1
    #   E_ρ1(λ1) = p1, E_ρ2(λ2) = C² → χ = 1
    #   E_ρ1(λ1) = p1, E_ρ2(λ2) = p2 → χ = 1 if p1==p2, else 0

    # For cones on P²: (0,1), (1,2), (2,0)
    cones = [(0, 1), (1, 2), (2, 0)]
    As = [A1, A2, A3]
    Ds = [d1, d2, d3]

    # Determine which lines are equal
    # pattern encodes this
    def same_line(i, j):
        if pattern == "all_equal":
            return True
        elif pattern == "all_distinct":
            return False
        elif pattern == "two_equal_01":
            return (i in (0, 1) and j in (0, 1))
        elif pattern == "two_equal_02":
            return (i in (0, 2) and j in (0, 2))
        elif pattern == "two_equal_12":
            return (i in (1, 2) and j in (1, 2))
        return False

    pi_total = 0
    for (r1, r2) in cones:
        a1, a2 = As[r1], As[r2]
        dd1, dd2 = Ds[r1], Ds[r2]
        lines_equal = same_line(r1, r2)

        # Compute #π for this cone (sum over j=1,2)
        # The relevant λ ranges:
        # ρ1: 0 for λ < a1, line for a1 ≤ λ < a1+dd1, full for λ ≥ a1+dd1
        # ρ2: 0 for λ < a2, line for a2 ≤ λ < a2+dd2, full for λ ≥ a2+dd2

        # Build the χ matrix in the interesting range
        l1_range = range(a1 - 1, a1 + dd1 + 1)
        l2_range = range(a2 - 1, a2 + dd2 + 1)

        def chi_val(l1, l2):
            # dim E_ρ1(l1)
            if l1 < a1:
                d_r1 = 0
            elif l1 < a1 + dd1:
                d_r1 = 1
            else:
                d_r1 = 2
            # dim E_ρ2(l2)
            if l2 < a2:
                d_r2 = 0
            elif l2 < a2 + dd2:
                d_r2 = 1
            else:
                d_r2 = 2

            if d_r1 == 0 or d_r2 == 0:
                return 0
            if d_r1 == 2 and d_r2 == 2:
                return 2
            if d_r1 == 2:
                return d_r2
            if d_r2 == 2:
                return d_r1
            # Both dim 1
            return 1 if lines_equal else 0

        # Count blocked cells
        for j in range(1, 3):  # j=1 and j=2
            for l1 in l1_range:
                for l2 in l2_range:
                    if chi_val(l1, l2) >= j:
                        continue
                    # Check row: exists l1' >= l1 with chi >= j
                    row_ok = any(chi_val(l1p, l2) >= j for l1p in l1_range if l1p >= l1)
                    if not row_ok:
                        continue
                    # Check col: exists l2' >= l2 with chi >= j
                    col_ok = any(chi_val(l1, l2p) >= j for l2p in l2_range if l2p >= l2)
                    if col_ok:
                        pi_total += 1

    ch2 = term1 + term2 - pi_total

    # c1 = ch1, c2 = (1/2)c1² - ch2
    c1 = ch1
    c2 = Fraction(c1 * c1, 2) - ch2

    return int(c1), int(c2)


def is_stable_kool_p2(d1, d2, d3, pattern) -> bool:
    """GIT stability for rank 2 on P².

    Stable iff for every point P in {p_i(1)}:
        Σ_{i: p_i(1)=P} Δ_i(1) < (Σ Δ_i(1)) / 2
    """
    total = d1 + d2 + d3

    if pattern == "all_equal":
        # All lines equal → single point carries all weight
        return total < total / 2  # Always false (total < total/2 impossible)
        # Actually: the sum for P = total, and total < total/2 is false
        return False

    elif pattern == "all_distinct":
        # Each line is a separate point, max weight = max(d1, d2, d3)
        return 2 * max(d1, d2, d3) < total

    elif pattern == "two_equal_01":
        # p0 = p1 ≠ p2. Weights: P={p0,p1} carries d1+d2, P={p2} carries d3
        return 2 * (d1 + d2) < total and 2 * d3 < total

    elif pattern == "two_equal_02":
        # p0 = p2 ≠ p1
        return 2 * (d1 + d3) < total and 2 * d2 < total

    elif pattern == "two_equal_12":
        # p1 = p2 ≠ p0
        return 2 * (d2 + d3) < total and 2 * d1 < total

    return False


def search_stable_kool_p2(target_c1: int = -1, target_c2: int | None = None,
                           max_delta: int = 10, verbose: bool = True):
    """Search for all stable rank-2 bundles on P² with given c1 (and optionally c2).

    Parameters
    ----------
    target_c1 : int
        Target first Chern class as coefficient of H.
    target_c2 : int or None
        If given, only return bundles with this c2.
    max_delta : int
        Maximum value for each Δ_i(1).
    verbose : bool
        Print progress.

    Returns
    -------
    list of dicts with keys: A, deltas, pattern, c1, c2
    """
    # A1 = A2 = 0 (gauge choice)
    # ch1 = -(2(A1+A2+A3) + (d1+d2+d3)) = -(2·A3 + d1+d2+d3)
    # c1 = ch1 = target_c1
    # So: A3 = -(target_c1 + d1 + d2 + d3) / 2
    # For A3 to be integer, target_c1 + d1+d2+d3 must be even.

    patterns = ["all_distinct", "two_equal_01", "two_equal_02", "two_equal_12", "all_equal"]
    results = []
    checked = 0
    t0 = time.time()

    if verbose:
        print(f"Searching rank-2 stable bundles on P²")
        print(f"  c1 = {target_c1}·H" + (f", c2 = {target_c2}" if target_c2 else ""))
        print(f"  Δ range: [1, {max_delta}]")
        print()

    for d1 in range(1, max_delta + 1):
        for d2 in range(1, max_delta + 1):
            for d3 in range(1, max_delta + 1):
                sum_d = d1 + d2 + d3
                # A3 = -(target_c1 + sum_d) / 2
                num = -(target_c1 + sum_d)
                if num % 2 != 0:
                    continue  # A3 must be integer
                A3 = num // 2

                for pattern in patterns:
                    checked += 1

                    # Stability check (instant)
                    if not is_stable_kool_p2(d1, d2, d3, pattern):
                        continue

                    # Chern class
                    c1, c2 = compute_c1_c2_kool_p2(0, 0, A3, d1, d2, d3, pattern)

                    if c1 != target_c1:
                        continue  # Shouldn't happen but safety check

                    if target_c2 is not None and c2 != target_c2:
                        continue

                    results.append({
                        'A': (0, 0, A3),
                        'deltas': (d1, d2, d3),
                        'pattern': pattern,
                        'c1': c1,
                        'c2': c2,
                    })

    elapsed = time.time() - t0

    if verbose:
        print(f"  Checked: {checked}")
        print(f"  Found: {len(results)} stable bundles")
        print(f"  Time: {elapsed:.3f}s")

        # Group by c2
        c2_counts = {}
        for r in results:
            c2_counts[r['c2']] = c2_counts.get(r['c2'], 0) + 1

        if c2_counts:
            print(f"\n  By c2:")
            for c2_val in sorted(c2_counts.keys()):
                print(f"    c2={c2_val}: {c2_counts[c2_val]} bundles")

    return results


def format_result(r: dict) -> str:
    """Format a search result for display."""
    A1, A2, A3 = r['A']
    d1, d2, d3 = r['deltas']
    p = r['pattern']
    return (f"A=({A1},{A2},{A3}), Δ=({d1},{d2},{d3}), "
            f"pattern={p}, c1={r['c1']}H, c2={r['c2']}")


# --- Cross-validation ---

def cross_validate(target_c1: int, target_c2: int, max_delta: int = 10):
    """Compare results with search_stable_p2."""
    print(f"\n{'='*60}")
    print(f"  CROSS-VALIDATION: c1={target_c1}H, c2={target_c2}")
    print(f"{'='*60}")

    # Our search
    kool_results = search_stable_kool_p2(target_c1, target_c2, max_delta, verbose=False)
    print(f"  Kool search: {len(kool_results)} bundles (Δ ≤ {max_delta})")

    # Build actual KoolBundles and verify c1, c2
    fan = fan_P2()
    for r in kool_results:
        A1, A2, A3 = r['A']
        d1, d2, d3 = r['deltas']
        pattern = r['pattern']

        # Build subspaces based on pattern
        # Use (1,0), (1,1), (1,2) as representatives
        L = [np.array([[1.0, 0.0]]),  # line 0
             np.array([[1.0, 1.0]]),  # line 1
             np.array([[1.0, 2.0]])]  # line 2

        if pattern == "all_equal":
            subs = [L[0], L[0], L[0]]
        elif pattern == "all_distinct":
            subs = [L[0], L[1], L[2]]
        elif pattern == "two_equal_01":
            subs = [L[0], L[0], L[1]]
        elif pattern == "two_equal_02":
            subs = [L[0], L[1], L[0]]
        elif pattern == "two_equal_12":
            subs = [L[0], L[1], L[1]]
        else:
            continue

        filts = {
            0: KoolFiltration(2, A1, [d1], [subs[0]]),
            1: KoolFiltration(2, A2, [d2], [subs[1]]),
            2: KoolFiltration(2, A3, [d3], [subs[2]]),
        }
        kb = KoolBundle(fan, 2, filts)
        c1_check, c2_check = kb.chern_classes()
        assert int(c1_check[0]) == r['c1'], f"c1 mismatch: {c1_check} vs {r['c1']}"
        assert int(c2_check) == r['c2'], f"c2 mismatch: {c2_check} vs {r['c2']}"

    print(f"  All Chern classes verified via KoolBundle ✓")

    # Compare with existing search
    try:
        from search_stable_p2 import search
        old_results = search(target_c1, target_c2, range(-max_delta, max_delta + 1),
                             verbose=False)
        print(f"  Old search: {len(old_results)} bundles")

        if len(kool_results) == len(old_results):
            print(f"  ✓ COUNTS MATCH")
        elif len(kool_results) > len(old_results):
            print(f"  ⚠ Kool found MORE ({len(kool_results)} vs {len(old_results)})")
        else:
            print(f"  ⚠ Kool found FEWER ({len(kool_results)} vs {len(old_results)})")
            print(f"    (May need larger max_delta)")
    except Exception as e:
        print(f"  Old search failed: {e}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--c1", type=int, default=-1)
    parser.add_argument("--c2", type=int, default=None)
    parser.add_argument("--max-delta", type=int, default=10)
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()

    results = search_stable_kool_p2(args.c1, args.c2, args.max_delta)

    if results:
        print(f"\n{'='*60}")
        print(f"STABLE BUNDLES ({len(results)}):")
        print(f"{'='*60}")
        for idx, r in enumerate(results, 1):
            print(f"  #{idx}: {format_result(r)}")

    if args.validate:
        if args.c2 is not None:
            cross_validate(args.c1, args.c2, args.max_delta)
        else:
            # Validate for each c2 found
            c2_vals = sorted(set(r['c2'] for r in results))
            for c2v in c2_vals:
                cross_validate(args.c1, c2v, args.max_delta)

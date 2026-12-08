"""
fast_chern.py — Fast Chern class computation using Klyachko's direct formula.

Formula (from Klyachko [4,5]):

  c1(E) = Σ_{i,α} i · dim E^[α](i)

  c2(E) = (1/2)·c1²  - (1/2)·Σ_{i,α} i²·dim E^[α](i)
           - Σ_{i,j, {α,β}} i·j · dim E^[αβ](i,j)

where:
  E^[α](i) = E^α(i) / E^α(i+1)               (graded piece at ray α, index i)
  E^[αβ](i,j) = E^α(i)∩E^β(j) / (E^α(i+1)∩E^β(j) + E^α(i)∩E^β(j+1))

and the last sum is over unordered pairs α ≠ β.

We compare this with the existing compute_chern_class (product formula) to verify
they agree on line bundles, direct sums, TP², and random bundles.
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


from fractions import Fraction

import numpy as np

from toric_stability import (
    Fan,
    KlyachkoBundle,
    KlyachkoFiltration,
    fan_P2,
    fan_P1xP1,
    bundle_tangent_P2,
    bundle_direct_sum_P1xP1,
    compute_chern_class,
    subspace_dim,
    intersect_subspaces,
    sum_subspaces,
)


# ---------------------------------------------------------------------------
# Fast Chern class via Klyachko's direct formula
# ---------------------------------------------------------------------------


def fast_chern(bundle: KlyachkoBundle) -> tuple[list[Fraction], Fraction]:
    """Compute c1 and c2 using Klyachko's direct formula.

    Returns
    -------
    tuple[list[Fraction], Fraction]
        (c1_coeffs, c2_value) where c1_coeffs are coefficients in pic_basis
        and c2_value is the degree-2 intersection number.
    """
    fan = bundle.fan
    rank = bundle.rank
    n = rank  # ambient dimension of fibre
    k = len(fan.pic_basis)
    num_rays = fan.num_rays()

    # --- c1 = Σ_{α,i} i · dim E^[α](i) · [D_α] ---
    # where E^[α](i) = E^α(i)/E^α(i+1) has dim = graded_dim(i)
    # and [D_α] is the class of D_α in Pic(X).
    # So c1 = Σ_α (Σ_i i·gr_α(i)) · [D_α]

    c1 = [Fraction(0)] * k

    # Also store s_alpha = Σ_i i·gr_α(i) for each ray (used in c2)
    s_alpha = {}
    # And Σ_i i²·gr_α(i) for each ray
    s2_alpha = {}

    for alpha in range(num_rays):
        filt = bundle.filtrations[alpha]
        support = filt.support()
        s_a = Fraction(0)
        s2_a = Fraction(0)

        if len(support) > 0:
            for i in range(support.start, support.stop + 1):
                gr = filt.graded_dim(i)
                if gr > 0:
                    s_a += Fraction(i) * gr
                    s2_a += Fraction(i * i) * gr

        s_alpha[alpha] = s_a
        s2_alpha[alpha] = s2_a

        # Add s_a · [D_alpha] to c1
        for coeff, basis_idx in fan.ray_classes[alpha]:
            c1[basis_idx] += s_a * coeff

    # c1² using intersection pairing
    c1_sq = fan.intersect(c1, c1)

    # --- Second term: (1/2) Σ_{α,i} i² · dim E^[α](i) · ??? ---
    # Wait — the formula says c2 is a NUMBER (in A²(X) ≅ Z), not a divisor class.
    # 
    # The formula from Klyachko is for c2 as an element of A²(X).
    # On a surface A²(X) ≅ Z, so c2 is an integer.
    #
    # But the formula involves:
    #   c1² → this is in A²(X), i.e., a number. ✓
    #   Σ_{i,α} i² · dim E^[α](i) → this needs to be in A²(X) too.
    #
    # Looking more carefully at the formula, it seems like the terms involve
    # intersection products. Let me re-read:
    #
    # c1(E) = Σ_{i,α} i · dim E^[α](i) · D_α   (a divisor class)
    # c2(E) = (1/2)c1² - (1/2)Σ_{i,α} i²·dim E^[α](i)·D_α²  
    #          - Σ_{i,j,{α,β}} i·j·dim E^[αβ](i,j)·D_α·D_β
    #
    # Actually I think the formula involves D_α·D_β intersection products.
    # Let me reconsider. The original formula from Klyachko's paper has:
    #
    # c1 = Σ_{α} (Σ_i i·gr_α(i)) · D_α
    # c2 = (1/2)c1² - (1/2)Σ_α (Σ_i i²·gr_α(i))·D_α² 
    #      - Σ_{α<β} (Σ_{i,j} i·j·dim E^[αβ](i,j))·D_α·D_β
    #
    # This makes sense dimensionally: all terms are in A²(X) ≅ Z.

    # Second term: (1/2) Σ_α (Σ_i i²·gr_α(i)) · D_α²
    term2 = Fraction(0)
    for alpha in range(num_rays):
        # D_alpha as a divisor class
        D_alpha = [Fraction(0)] * k
        for coeff, basis_idx in fan.ray_classes[alpha]:
            D_alpha[basis_idx] += coeff
        D_alpha_sq = fan.intersect(D_alpha, D_alpha)
        term2 += s2_alpha[alpha] * D_alpha_sq

    # Third term: Σ_{α<β} (Σ_{i,j} i·j · dim E^[αβ](i,j)) · D_α·D_β
    term3 = Fraction(0)
    for alpha in range(num_rays):
        for beta in range(alpha + 1, num_rays):
            filt_a = bundle.filtrations[alpha]
            filt_b = bundle.filtrations[beta]
            sup_a = filt_a.support()
            sup_b = filt_b.support()

            if len(sup_a) == 0 or len(sup_b) == 0:
                continue

            # D_alpha · D_beta
            D_alpha = [Fraction(0)] * k
            for coeff, basis_idx in fan.ray_classes[alpha]:
                D_alpha[basis_idx] += coeff
            D_beta = [Fraction(0)] * k
            for coeff, basis_idx in fan.ray_classes[beta]:
                D_beta[basis_idx] += coeff
            D_ab = fan.intersect(D_alpha, D_beta)

            if D_ab == 0:
                continue  # optimization: if D_α·D_β = 0, skip

            # Σ_{i,j} i·j · dim E^[αβ](i,j)
            ij_sum = Fraction(0)
            for i in range(sup_a.start, sup_a.stop + 1):
                for j in range(sup_b.start, sup_b.stop + 1):
                    # dim E^[αβ](i,j) = dim(E^α(i)∩E^β(j)) 
                    #   - dim(E^α(i+1)∩E^β(j) + E^α(i)∩E^β(j+1))
                    # The denominator is the SUM of two subspaces, not intersection!
                    Eai = filt_a.filtration_at(i)
                    Ebi = filt_b.filtration_at(j)
                    Eai1 = filt_a.filtration_at(i + 1)
                    Ebi1 = filt_b.filtration_at(j + 1)

                    numerator = intersect_subspaces(Eai, Ebi, n)
                    num_dim = subspace_dim(numerator, n)

                    if num_dim == 0:
                        continue

                    # Denominator: E^α(i+1)∩E^β(j) + E^α(i)∩E^β(j+1)
                    part1 = intersect_subspaces(Eai1, Ebi, n)
                    part2 = intersect_subspaces(Eai, Ebi1, n)
                    denom = sum_subspaces(part1, part2, n)
                    den_dim = subspace_dim(denom, n)

                    gr_dim = num_dim - den_dim
                    if gr_dim > 0:
                        ij_sum += Fraction(i) * Fraction(j) * gr_dim

            term3 += ij_sum * D_ab

    # c2 = (1/2)c1² - (1/2)·term2 - term3
    c2 = (c1_sq - term2) / 2 - term3

    return c1, c2


# ---------------------------------------------------------------------------
# Comparison tests
# ---------------------------------------------------------------------------


def test_line_bundles_P2():
    """Test on line bundles O(a) on P² for a in [-3, 3]."""
    print("=== Line bundles O(a) on P² ===")
    fan = fan_P2()
    all_pass = True

    for a in range(-3, 4):
        filtrations = {
            0: KlyachkoFiltration(1, {a: np.array([[1.0]])}),
            1: KlyachkoFiltration(1, {0: np.array([[1.0]])}),
            2: KlyachkoFiltration(1, {0: np.array([[1.0]])}),
        }
        bundle = KlyachkoBundle(fan, 1, filtrations)

        # Old method
        chern_old = compute_chern_class(bundle)
        c1_old = chern_old.deg1
        c2_old = chern_old.deg2

        # New method
        c1_new, c2_new = fast_chern(bundle)

        match = (c1_old == c1_new and c2_old == c2_new)
        status = "✓" if match else "✗ MISMATCH"
        print(f"  O({a}): c1_old={c1_old}, c1_new={c1_new}, "
              f"c2_old={c2_old}, c2_new={c2_new}  {status}")
        if not match:
            all_pass = False

    return all_pass


def test_direct_sums_P1xP1():
    """Test on direct sums O(a1,b1)⊕O(a2,b2) on P¹×P¹."""
    print("\n=== Direct sums on P¹×P¹ ===")
    all_pass = True
    test_cases = [
        (1, 0, 0, 0),
        (1, -3, 0, 3),
        (2, 1, 1, 2),
        (0, 0, 0, 0),
        (1, 1, -1, -1),
        (3, -2, -1, 2),
    ]

    for (a1, b1, a2, b2) in test_cases:
        bundle = bundle_direct_sum_P1xP1(a1, b1, a2, b2)

        chern_old = compute_chern_class(bundle)
        c1_old = chern_old.deg1
        c2_old = chern_old.deg2

        c1_new, c2_new = fast_chern(bundle)

        match = (c1_old == c1_new and c2_old == c2_new)
        status = "✓" if match else "✗ MISMATCH"
        print(f"  O({a1},{b1})⊕O({a2},{b2}): c1_old={c1_old}, c1_new={c1_new}, "
              f"c2_old={c2_old}, c2_new={c2_new}  {status}")
        if not match:
            all_pass = False

    return all_pass


def test_tangent_P2():
    """Test on TP²."""
    print("\n=== Tangent bundle TP² ===")
    bundle = bundle_tangent_P2()

    chern_old = compute_chern_class(bundle)
    c1_old = chern_old.deg1
    c2_old = chern_old.deg2

    c1_new, c2_new = fast_chern(bundle)

    match = (c1_old == c1_new and c2_old == c2_new)
    status = "✓" if match else "✗ MISMATCH"
    print(f"  TP²: c1_old={c1_old}, c1_new={c1_new}, "
          f"c2_old={c2_old}, c2_new={c2_new}  {status}")
    return match


def test_random_rank2_P2():
    """Test on random rank-2 bundles on P² with various filtration configs."""
    print("\n=== Random rank-2 bundles on P² ===")
    fan = fan_P2()
    all_pass = True

    # Various configurations: (type0, type1, type2)
    # D(n) = double jump at n
    # S(i,ip,L) = simple jumps at i<ip with line L
    configs = [
        # All double jumps
        [('D', 0), ('D', 0), ('D', 0)],
        [('D', 1), ('D', -1), ('D', 0)],
        [('D', 2), ('D', -1), ('D', -1)],
        # Mixed: some double, some simple, same line
        [('S', 0, 1, 0), ('S', -1, 0, 0), ('D', 0)],
        [('S', 0, 2, 0), ('D', -1), ('S', -1, 0, 0)],
        # All simple, same line
        [('S', 0, 1, 0), ('S', -1, 0, 0), ('S', 0, 1, 0)],
        # All simple, different lines
        [('S', 0, 1, 0), ('S', -1, 0, 1), ('S', 0, 1, 2)],
        [('S', -1, 1, 0), ('S', -1, 1, 1), ('S', -2, 0, 2)],
        # Two same, one different
        [('S', 0, 1, 0), ('S', -1, 0, 0), ('S', 0, 1, 1)],
    ]

    LINES = {
        0: np.array([[1.0, 0.0]]),
        1: np.array([[0.0, 1.0]]),
        2: np.array([[1.0, 1.0]]),
    }

    for cfg in configs:
        filtrations = {}
        for r, spec in enumerate(cfg):
            if spec[0] == 'D':
                filtrations[r] = KlyachkoFiltration(2, {spec[1]: np.eye(2)})
            else:
                _, i, ip, lab = spec
                L = LINES[lab]
                if i + 1 == ip:
                    levels = {i: np.eye(2), ip: L}
                else:
                    levels = {i: np.eye(2), i + 1: L, ip: L}
                filtrations[r] = KlyachkoFiltration(2, levels)

        bundle = KlyachkoBundle(fan, 2, filtrations)

        chern_old = compute_chern_class(bundle)
        c1_old = chern_old.deg1
        c2_old = chern_old.deg2

        c1_new, c2_new = fast_chern(bundle)

        match = (c1_old == c1_new and c2_old == c2_new)
        status = "✓" if match else "✗ MISMATCH"
        desc = " | ".join(
            f"D@{s[1]}" if s[0] == 'D' else f"S[{s[1]},{s[2]}]L{s[3]}"
            for s in cfg
        )
        print(f"  {desc}: c1_old={c1_old}, c1_new={c1_new}, "
              f"c2_old={c2_old}, c2_new={c2_new}  {status}")
        if not match:
            all_pass = False

    return all_pass


if __name__ == "__main__":
    p1 = test_line_bundles_P2()
    p2 = test_direct_sums_P1xP1()
    p3 = test_tangent_P2()
    p4 = test_random_rank2_P2()

    print("\n" + "=" * 50)
    if p1 and p2 and p3 and p4:
        print("ALL TESTS PASSED ✓")
    else:
        print("SOME TESTS FAILED ✗")
        if not p1: print("  - Line bundles P²")
        if not p2: print("  - Direct sums P¹×P¹")
        if not p3: print("  - TP²")
        if not p4: print("  - Random rank-2 P²")

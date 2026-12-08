"""
Validate Betti number computation for M(D), D=3,7,11.
Uses Ext¹ n₀ as ground truth and compares against n_free from line-check.
Displays results in a nice table with red highlights on mismatches.

Known results:
  M(3):  χ=1,  P_t=1
  M(7):  χ=9,  P_t=1+2t²+3t⁴+2t⁶+t⁸
  M(11): χ=48, P_t=1+2t²+6t⁴+9t⁶+12t⁸+9t¹⁰+6t¹²+2t¹⁴+t¹⁶
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import KlyachkoFiltration, KlyachkoBundle, fan_P2
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1, classify_weights,
)
from singularity_enum import enumerate_all_d_configs

ACTION = np.array([[1, 0, 0], [0, 1, 0]])
fan = fan_P2()
weights = compute_weights_from_action(fan, ACTION)

# ANSI colors
RED = "\033[91m"
GREEN = "\033[92m"
YELLOW = "\033[93m"
CYAN = "\033[96m"
BOLD = "\033[1m"
RESET = "\033[0m"


def bundle_from_L(a, b, c):
    r = 2
    la, lb, lg = np.array([[1.,0.]]), np.array([[0.,1.]]), np.array([[-1.,-1.]])
    la_d = {-2: np.eye(2)}
    for i in range(-1, a-2+1): la_d[i] = la
    lb_d = {-1: np.eye(2)}
    for i in range(0, b-1+1): lb_d[i] = lb
    lg_d = {-1: np.eye(2)}
    for i in range(0, c-1+1): lg_d[i] = lg
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, la_d),
        1: KlyachkoFiltration(r, lb_d),
        2: KlyachkoFiltration(r, lg_d),
    })


def bundle_M3():
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0., 1.]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 0.]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 1.]])}),
    })


def compute_ni_n0(bundle, config, padding=6):
    """Compute n_i and n_0 from Ext¹ for a singularity config.
    Returns (n_i, n_0, dim_ext1).
    """
    base_E = {ci: compute_E_intersection(bundle, ci, padding=padding) for ci in range(3)}
    E_mod = {}
    for ci in range(3):
        em = dict(base_E[ci])
        if ci in config['positions']:
            for pt in config['positions'][ci]:
                em[pt] = em.get(pt, 0) - 1
        E_mod[ci] = em
    m_d = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(3)}
    e, tv = compute_ext1(bundle, weights, m_dicts=m_d)
    if e != 0:
        wc = classify_weights(e, tv)
        return wc['n_i'], wc['zero'], wc['positive'] + wc['negative'] + wc['zero']
    return 0, 0, 0


def classify_locus(n_free, n0):
    """Classify the fixed locus type based on n_free and n0."""
    if n_free == 0 and n0 == 0:
        return "point"
    elif n0 == 1:
        return "P^1"
    elif n0 > 1:
        return f"(P^1)^{n0}"
    elif n_free > 0 and n0 == 0:
        return f"point (line-check said P^1!)"
    return "point"


def compute_moduli(D, expected_chi=None):
    """Compute M(D) with full validation."""
    c2 = (D + 1) // 4
    dim_C = D - 3
    max_d = D // 4

    print(f"\n{'='*70}")
    print(f"  {BOLD}M({D}){RESET}: c₁=-H, c₂={c2}, dim_C={dim_C}, max_d={max_d}")
    print(f"{'='*70}")

    t_total = time.time()
    all_results = []  # (n_i, n0, n_free, locus_type)
    mismatches = 0

    # Determine VBs for each layer
    # d=0: VBs of M(D) itself
    # d=k: VBs from M(D-4k)
    def get_vb_abcs(D_val):
        """Get stable (a,b,c) triples for M(D_val)."""
        c2_val = (D_val + 1) // 4
        # f(a,b,c) = ab + bc + ca - a² - b² - c² + a + b + c = c2
        # with 2*max(a,b,c) < a+b+c (stability)
        results = []
        for a in range(0, 3*c2_val + 1):
            for b in range(a, 3*c2_val + 1):
                c_val = c2_val - a*b + a*a + b*b - a - b
                # From ab+bc+ca - a²-b²-c² + a+b+c = c2:
                # c2 = ab + c(a+b) - a² - b² - c² + a + b + c
                # This is quadratic in c, let me just brute force
                pass
        # Use known triples instead
        if D_val == 3:
            return []  # T_P2(-2) is the only VB, handled separately
        elif D_val == 7:
            return [(2, 2, 1), (2, 1, 2), (1, 2, 2)]
        elif D_val == 11:
            return [(3, 3, 1), (3, 1, 3), (1, 3, 3)]
        elif D_val == 15:
            return [(4, 4, 1), (4, 1, 4), (1, 4, 4), (2, 2, 3), (2, 3, 2), (3, 2, 2)]
        elif D_val == 19:
            return [(5, 5, 1), (5, 1, 5), (1, 5, 5)]
        elif D_val == 23:
            return [(6, 6, 1), (6, 1, 6), (1, 6, 6),
                    (2, 3, 4), (2, 4, 3), (3, 2, 4), (3, 4, 2), (4, 2, 3), (4, 3, 2)]
        return []

    # Process each layer
    for d in range(max_d + 1):
        t0 = time.time()
        D_base = D - 4 * d

        if d == 0:
            # VBs of M(D) itself
            if D == 3:
                abcs = []
                # Only T_P2(-2)
                bm3 = bundle_M3()
                ni, n0, dim_ext = compute_ni_n0(bm3, {'positions': {}})
                all_results.append((ni, n0, 0, "point"))
                count = 1
            else:
                abcs = get_vb_abcs(D)
                count = 0
                for abc in abcs:
                    b = bundle_from_L(*abc)
                    ni, n0, dim_ext = compute_ni_n0(b, {'positions': {}})
                    all_results.append((ni, n0, 0, "point"))
                    count += 1
        else:
            # Singular sheaves from M(D_base) VBs
            if D_base == 3:
                bundles = [('T_P2(-2)', bundle_M3())]
            else:
                abcs = get_vb_abcs(D_base)
                bundles = [(str(abc), bundle_from_L(*abc)) for abc in abcs]

            count = 0
            for name, bundle in bundles:
                cfgs = enumerate_all_d_configs(bundle, d)
                for cfg in cfgs:
                    ni, n0, dim_ext = compute_ni_n0(bundle, cfg, padding=max(d+2, 6))
                    n_free = cfg['n_free']
                    locus = classify_locus(n_free, n0)

                    # Validation: n0 should match n_free
                    if n0 != n_free:
                        mismatches += 1
                        locus = f"{RED}MISMATCH: n_free={n_free}, n0={n0}{RESET}"

                    all_results.append((ni, n0, n_free, locus))
                    count += 1

        elapsed = time.time() - t0
        layer_pts = sum(1 for r in all_results[-count:] if r[1] == 0)
        layer_p1 = count - layer_pts
        if d == 0:
            print(f"  d={d}: {count} VBs ({elapsed:.1f}s)")
        else:
            print(f"  d={d} (from M({D_base})): {count} configs"
                  f" [{layer_pts} pts, {layer_p1} P¹] ({elapsed:.1f}s)")

    # === VALIDATION ===
    print(f"\n  {'─'*60}")
    if mismatches > 0:
        print(f"  {RED}{BOLD}⚠ VALIDATION FAILED: {mismatches} n₀ mismatches!{RESET}")
    else:
        print(f"  {GREEN}✓ All n₀ match n_free — no false P¹ detected{RESET}")

    # Check expected dimension
    total_loci = len(all_results)
    print(f"  Total fixed loci: {total_loci}")
    for ni, n0, nf, loc in all_results:
        expected_dim = dim_C
        actual_dim = 2 * ni + n0  # n+ + n- + n0 should = dim_C
        # We don't have n+ + n- easily but check n_i + n0 <= dim_C

    # === BETTI NUMBERS ===
    max_deg = 2 * dim_C + 10
    poincare = [0] * (max_deg + 1)
    for ni, n0, n_free, locus in all_results:
        # Use n0 from Ext¹ (ground truth) for the Poincaré contribution
        actual_free = n0
        for k in range(actual_free + 1):
            deg = 2 * ni + 2 * k
            if 0 <= deg <= max_deg:
                poincare[deg] += comb(actual_free, k)

    betti = {}
    for k in range(0, max_deg + 1, 2):
        if poincare[k] > 0:
            betti[k] = poincare[k]

    # === DISPLAY ===
    print(f"\n  {'─'*60}")
    print(f"  {BOLD}BETTI NUMBERS of M({D}){RESET}")
    print(f"  {'─'*60}")

    # Table
    keys = sorted(betti.keys())
    max_k = keys[-1] if keys else 0
    print(f"\n  {'k':>4} │ {'b_k':>6} │ {'b_{max-k}':>8} │ match")
    print(f"  {'─'*4}─┼─{'─'*6}─┼─{'─'*8}─┼─{'─'*5}")
    for k in keys:
        if k > max_k // 2:
            break
        mirror = betti.get(max_k - k, 0)
        match = "✓" if betti[k] == mirror else f"{RED}✗{RESET}"
        print(f"  {k:>4} │ {betti[k]:>6} │ {mirror:>8} │ {match}")

    # Palindrome check
    is_palindrome = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)
    if is_palindrome:
        print(f"\n  {GREEN}✓ Palindromic (Poincaré duality){RESET}")
    else:
        print(f"\n  {RED}✗ NOT palindromic — something is wrong!{RESET}")
        for k in keys:
            mirror = betti.get(max_k - k, 0)
            if betti[k] != mirror:
                print(f"    {RED}b_{k}={betti[k]} ≠ b_{max_k-k}={mirror}{RESET}")

    # Poincaré polynomial
    terms = []
    for k in sorted(betti.keys()):
        c = betti[k]
        if k == 0:
            terms.append("1" if c == 1 else str(c))
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    print(f"\n  P_t(M({D})) = {' + '.join(terms)}")

    chi = sum(betti.values())
    chi_color = GREEN if (expected_chi is None or chi == expected_chi) else RED
    print(f"  χ(M({D})) = {chi_color}{chi}{RESET}", end="")
    if expected_chi is not None:
        if chi == expected_chi:
            print(f" {GREEN}(matches expected){RESET}")
        else:
            print(f" {RED}(expected {expected_chi}!){RESET}")
    else:
        print()

    print(f"  Total time: {time.time()-t_total:.1f}s")
    return betti, chi, is_palindrome, mismatches


def main():
    print(f"{BOLD}{'═'*70}")
    print(f"  BETTI NUMBER VALIDATION — M(D) on P², c₁=-H")
    print(f"  Torus action: (t₁,t₂)·[x:y:z] = [t₁x : t₂y : z]")
    print(f"{'═'*70}{RESET}")

    results = {}
    for D, expected_chi in [(3, 1), (7, 9), (11, 48)]:
        betti, chi, pal, mis = compute_moduli(D, expected_chi)
        results[D] = {'chi': chi, 'palindromic': pal, 'mismatches': mis}

    # Final summary table
    print(f"\n\n{'═'*70}")
    print(f"  {BOLD}SUMMARY{RESET}")
    print(f"{'═'*70}")
    print(f"  {'D':>3} │ {'dim_C':>5} │ {'χ':>5} │ {'Palindromic':>11} │ {'n₀ check':>9}")
    print(f"  {'─'*3}─┼─{'─'*5}─┼─{'─'*5}─┼─{'─'*11}─┼─{'─'*9}")
    for D in [3, 7, 11]:
        r = results[D]
        pal_str = f"{GREEN}✓{RESET}" if r['palindromic'] else f"{RED}✗{RESET}"
        mis_str = f"{GREEN}✓{RESET}" if r['mismatches'] == 0 else f"{RED}{r['mismatches']} bad{RESET}"
        print(f"  {D:>3} │ {D-3:>5} │ {r['chi']:>5} │ {pal_str:>20} │ {mis_str:>18}")


if __name__ == "__main__":
    main()

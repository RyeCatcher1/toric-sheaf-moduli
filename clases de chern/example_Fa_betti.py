"""
example_Fa_betti.py — Compute Betti numbers on F_a for the case:
  c_1 = D_2 + Σ_{i∈S} D_i,  S ⊂ {3,4}
  4c_2 - c_1^2 - 3 = 3  (i.e., 4c_2 - c_1^2 = 6)
  4c_2 - c_1^2 > (3/2)(c_1^2 + 4) - 16

We choose:  F_0 = P1×P1,  S = {3},  c_1 = D_2 + D_3 = F + E = E + F
  c_1^2 = (E+F)^2 = 2EF = 2  (since E^2=0, F^2=0 on F_0)
  4c_2 - c_1^2 = 6 → c_2 = (6 + 2)/4 = 2
  Check: 6 > (3/2)(2+4) - 16 = 9 - 16 = -7  ✓

So we compute M^H(2, E+F, 2) on F_0 with H = 2E + F (ample).
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'calculo_numeros_de_betti'))

from math import comb
from fractions import Fraction
import numpy as np

from toric_stability import Fan, KlyachkoBundle, KlyachkoFiltration
from search_kool_Fa import fan_Fa, search_stable_Fa, compute_c1_c2_kool_Fa
from betti_helpers import (
    compute_E_intersection, m_from_E_intersection,
    classify_weights_fast, compute_ext1_fast,
)
from betti_F0 import compute_dual_basis, compute_ext1_general, build_klyachko_bundle


def main():
    print("=" * 70)
    print("Example: Betti numbers on F_0 = P1×P1")
    print("  c_1 = D_2 + D_3 = F + E = E + F")
    print("  c_1^2 = 2,  c_2 = 2")
    print("  4c_2 - c_1^2 = 6")
    print("  Constraint 1: 4c_2 - c_1^2 - 3 = 3  ✓")
    print("  Constraint 2: 4c_2 - c_1^2 > (3/2)(c_1^2 + 4) - 16")
    print("                6 > (3/2)(6) - 16 = -7  ✓")
    print()
    print("  H = 2E + F  (ample on F_0: β=1>0, α-aβ=2>0)")
    print("=" * 70)
    print()

    a = 0  # F_0 = P1×P1
    # c_1 = E + F means c1_E = 1, c1_F = 1
    target_c1_E = 1
    target_c1_F = 1
    target_c2 = 2
    # H = 2E + F: ample since β=1>0, α'=α-aβ=2-0=2>0
    H_coeffs = (2, 1)

    fan = fan_Fa(a)

    # --- Step 1: Find stable bundles ---
    print("Step 1: Search for stable rank-2 bundles with c1=E+F, c2=2 on F_0")
    print(f"  Polarization H = {H_coeffs[0]}E + {H_coeffs[1]}F")
    print()

    results = search_stable_Fa(a=0, target_c1_E=target_c1_E, target_c1_F=target_c1_F,
                               target_c2=target_c2, max_delta=8,
                               verbose=True, H_coeffs=H_coeffs)

    print(f"\n  Found {len(results)} stable bundles with c2={target_c2}")
    print()

    if not results:
        print("  No stable bundles found. Trying larger delta range...")
        results = search_stable_Fa(a=0, target_c1_E=target_c1_E, target_c1_F=target_c1_F,
                                   target_c2=target_c2, max_delta=15,
                                   verbose=True, H_coeffs=H_coeffs)
        print(f"\n  Found {len(results)} stable bundles")

    # --- Step 2: Compute Ext^1 for each ---
    print("\nStep 2: Compute Ext^1(E,E) for each T-fixed bundle")
    print("-" * 70)

    all_ni = []
    for idx, r in enumerate(results):
        A_vals = r['A']
        deltas = r['deltas']
        pat_str = r['pattern']

        if pat_str == 'all_distinct':
            pattern = 'all_distinct'
        elif pat_str == 'all_equal':
            pattern = 'all_equal'
        else:
            pattern = eval(pat_str)

        bundle = build_klyachko_bundle(fan, A_vals, deltas, pattern)

        ext1 = compute_ext1_general(bundle, fan)

        if ext1:
            wc = classify_weights_fast(ext1)
            ni, n0 = wc['n_i'], wc['zero']
            all_ni.append((ni, n0))
            print(f"  #{idx+1}: A={A_vals}, Δ={deltas}, pat={pat_str}")
            print(f"        Ext^1 weights: {ext1}")
            print(f"        n_+ = {ni}, n_0 = {n0}")
        else:
            all_ni.append((0, 0))
            print(f"  #{idx+1}: A={A_vals}, Δ={deltas}, pat={pat_str}")
            print(f"        Ext^1 = 0  (isolated point)")

    # --- Step 3: Compute Betti numbers ---
    print("\n" + "=" * 70)
    print("Step 3: Betti numbers via Białynicki-Birula")
    print("=" * 70)

    poincare = {}
    for ni, n0 in all_ni:
        for k in range(n0 + 1):
            deg = 2 * ni + 2 * k
            poincare[deg] = poincare.get(deg, 0) + comb(n0, k)

    betti = {k: v for k, v in sorted(poincare.items()) if v > 0}
    if not betti:
        print("\n  No Betti numbers computed (empty moduli space?)")
        return

    keys = sorted(betti.keys())
    max_k = keys[-1] if keys else 0
    dim_M = max_k
    chi = sum(betti.values())
    is_pal = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)

    print(f"\n  Moduli space: M^H(2, E+F, 2) on F_0")
    print(f"  Expected complex dim = 4c_2 - c_1^2 - 3 = 4·2 - 2 - 3 = 3")
    print(f"  Computed complex dim (from Poincaré, top degree/2) = {dim_M // 2}")
    print(f"  Euler characteristic χ = {chi}")
    print(f"  Palindromic (Poincaré duality): {is_pal}")
    print()
    print(f"  Betti numbers: {betti}")
    print()

    terms = []
    for k in keys:
        c = betti[k]
        if k == 0:
            terms.append(str(c))
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    print(f"  P_t(M) = {' + '.join(terms)}")
    print()

    # Also try additional cases
    print("\n" + "=" * 70)
    print("Additional cases satisfying the constraints:")
    print("=" * 70)

    # S = {3}, a = 2: c1=E+F, c1^2 = 2-2=0, 4c2=6, c2=3/2 — not integer
    # S = {3}, a = 1: c1=E+F, c1^2 = 2-1=1... not even? F^2=-1, (E+F)^2=2EF+F^2=2-1=1
    #   4c2 = 6 + 1 = 7, c2 = 7/4 not integer.
    # S = {3,4}, a=0: c1 = E+2F, c1^2=2*1*2=4, 4c2=6+4=10, c2=5/2 not int
    # S = {3,4}, a=1: c1 = 2E+2F, c1^2=2*2*2-1*4=8-4=4, 4c2=10, c2=5/2 not int
    # S = {3}, a=2: c1=E+F, c1^2=2*1-2*1=0, 4c2=6, c2=3/2 not int

    # Let's try with different s that also gives integer c2:
    # s = c1^2 must satisfy: 6 + s ≡ 0 mod 4, i.e., s ≡ 2 mod 4
    # s = 2: c2 = 2 (done above)
    # s = 6: c2 = 3, need c1^2=6. Check condition 2: 6 > (3/2)(10)-16=15-16=-1 ✓
    #   On F_a, c1 = F + D3 + D4 = F+E+(aE+F) = (a+1)E+2F, c1^2 = 2(a+1)*2-a*4=4
    #   That gives 4, not 6. Hmm.
    # s = -2: c2 = 1, need c1^2=-2 → F_2, c1=F, c1^2=-2. Check: 6>(3/2)(2)-16=3-16=-13 ✓
    #   But S must be non-empty for c1=D2+... Actually S=∅ gives c1=D2=F, valid.

    # Actually let's check: S=∅ means c1=D2=F
    # On F_2: F^2=-2. 4c2-(-2)=6 → 4c2=4 → c2=1. Check: 6>(3/2)(-2+4)-16=3-16=-13 ✓
    print("\n  Case 2: F_2, S=∅, c_1 = D_2 = F")
    print("    c_1^2 = F^2 = -2,  c_2 = 1")
    print("    4c_2 - c_1^2 = 4+2 = 6  ✓")
    print("    6 > (3/2)(-2+4) - 16 = -13  ✓")
    print()

    results2 = search_stable_Fa(a=2, target_c1_E=0, target_c1_F=1,
                                target_c2=1, max_delta=8,
                                verbose=False, H_coeffs=(3, 1))
    print(f"  Found {len(results2)} stable bundles on F_2 with c1=F, c2=1")

    if results2:
        fan2 = fan_Fa(2)
        all_ni2 = []
        for idx, r in enumerate(results2):
            A_vals = r['A']
            deltas = r['deltas']
            pat_str = r['pattern']
            if pat_str == 'all_distinct':
                pattern = 'all_distinct'
            elif pat_str == 'all_equal':
                pattern = 'all_equal'
            else:
                pattern = eval(pat_str)
            bundle = build_klyachko_bundle(fan2, A_vals, deltas, pattern)
            ext1 = compute_ext1_general(bundle, fan2)
            if ext1:
                wc = classify_weights_fast(ext1)
                all_ni2.append((wc['n_i'], wc['zero']))
                print(f"    #{idx+1}: A={A_vals}, Δ={deltas} → n_+={wc['n_i']}, n_0={wc['zero']}")
            else:
                all_ni2.append((0, 0))
                print(f"    #{idx+1}: A={A_vals}, Δ={deltas} → Ext^1=0")

        poincare2 = {}
        for ni, n0 in all_ni2:
            for k in range(n0 + 1):
                deg = 2 * ni + 2 * k
                poincare2[deg] = poincare2.get(deg, 0) + comb(n0, k)
        betti2 = {k: v for k, v in sorted(poincare2.items()) if v > 0}
        if betti2:
            keys2 = sorted(betti2.keys())
            terms2 = []
            for k in keys2:
                c = betti2[k]
                if k == 0:
                    terms2.append(str(c))
                elif c == 1:
                    terms2.append(f"t^{k}")
                else:
                    terms2.append(f"{c}t^{k}")
            print(f"    P_t(M) = {' + '.join(terms2)}")
            print(f"    dim = {keys2[-1]}, χ = {sum(betti2.values())}")


if __name__ == "__main__":
    main()

"""
Betti numbers for moduli M(11) on P2: D=11, c1=-H, c2=3.

Vector bundle fixed points:
  E(a,b,c) from 0 -> O(-2a-b-g) -> L1+L2+L3 -> E(a,b,c) -> 0
  where L(a,b,c) = O(aD_alpha) + O(bD_beta) + O(cD_gamma) tensored by O(-2a-b-g).
  (a,b,c) = permutations of (3,3,1).

Torus action: (t1,t2)*[x:y:z] = [t1*t2*x : t2*y : z]
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle,
    fan_P2, compute_chern_class,
)
from betti_helpers import (
    compute_weights_from_action, find_opposite_ray,
    compute_E_contribution, compute_ext1, classify_weights,
    compute_E_intersection, m_from_E_intersection,
    format_laurent_poly, poly_bar,
    print_bifiltration_matrix, print_E_intersection,
)


RAY_NAMES = {0: "alpha", 1: "beta", 2: "gamma"}

# Torus action: (t1,t2)*[x:y:z] = [t1*x : t2*y : z]
ACTION_MATRIX = np.array([
    [1, 0, 0],
    [0, 1, 0],
])



def bundle_from_L(a: int, b: int, c: int) -> KlyachkoBundle:
    """E(a,b,c) tensored by O(-2D_alpha - D_beta - D_gamma).

    After twist:
      Ray alpha: full at i <= -2, line (1,0) at i = -1..a-2, zero at i > a-2
      Ray beta:  full at i <= -1, line (0,1) at i = 0..b-1, zero at i > b-1
      Ray gamma: full at i <= -1, line (-1,-1) at i = 0..c-1, zero at i > c-1
    """
    fan = fan_P2()
    r = 2

    line_alpha = np.array([[1.0, 0.0]])
    line_beta = np.array([[0.0, 1.0]])
    line_gamma = np.array([[-1.0, -1.0]])

    # Ray alpha: full at i <= -2, line at i = -1..a-2
    levels_alpha = {-2: np.eye(2)}
    for i in range(-1, a - 2 + 1):
        levels_alpha[i] = line_alpha

    # Ray beta: full at i <= -1, line at i = 0..b-1
    levels_beta = {-1: np.eye(2)}
    for i in range(0, b - 1 + 1):
        levels_beta[i] = line_beta

    # Ray gamma: full at i <= -1, line at i = 0..c-1
    levels_gamma = {-1: np.eye(2)}
    for i in range(0, c - 1 + 1):
        levels_gamma[i] = line_gamma

    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, levels_alpha),
        1: KlyachkoFiltration(r, levels_beta),
        2: KlyachkoFiltration(r, levels_gamma),
    })


# The 3 vector bundles for M(11): (a,b,c) = permutations of (3,3,1)
BUNDLES_D11 = [
    ("E(3,3,1)", (3, 3, 1)),
    ("E(3,1,3)", (3, 1, 3)),
    ("E(1,3,3)", (1, 3, 3)),
]


def run_bundle(name: str, bundle: KlyachkoBundle, weights: dict):
    """Full Ext1 pipeline. Returns n_i."""
    fan = bundle.fan

    print(f"\n{'='*60}")
    print(f"  {name}")
    print(f"{'='*60}")

    chern = compute_chern_class(bundle)
    c1 = chern.deg1[0]
    c2 = chern.deg2
    D = 4 * c2 - c1**2
    print(f"  c1={c1}H, c2={c2}, D={D}")

    # m matrices
    for ci in range(len(fan.cones)):
        r1, r2 = fan.cones[ci]
        E_int = compute_E_intersection(bundle, ci)
        m = m_from_E_intersection(E_int)
        print_E_intersection(E_int, RAY_NAMES[r1], RAY_NAMES[r2])
        print_bifiltration_matrix(m, RAY_NAMES[r1], RAY_NAMES[r2])

    # E(x)
    print("  E(x_sigma):")
    for ci in range(len(fan.cones)):
        r1, r2 = fan.cones[ci]
        poly = compute_E_contribution(bundle, ci, weights)
        print(f"    E(x_{RAY_NAMES[r1]},{RAY_NAMES[r2]}) = {format_laurent_poly(poly, ['t1', 't2'])}")
    print()

    # Ext1
    ext1_expr, t_vars = compute_ext1(bundle, weights)
    print(f"  Ext1 = {ext1_expr}")

    if ext1_expr != 0:
        wclass = classify_weights(ext1_expr, t_vars)
        print(f"  n+ = {wclass['positive']}, n- = {wclass['negative']}, n0 = {wclass['zero']}")
        print(f"  n_i = {wclass['n_i']}")
        return wclass['n_i']
    else:
        print(f"  n_i = 0 (isolated)")
        return 0


def main():
    print("M(11): D=11, c1=-H, c2=3 on P2")
    print("Action: (t1,t2)*[x:y:z] = [t1*x : t2*y : z]")

    fan = fan_P2()
    weights = compute_weights_from_action(fan, ACTION_MATRIX)

    # Vector bundles
    vb_results = []
    for name, (a, b, c) in BUNDLES_D11:
        bundle = bundle_from_L(a, b, c)
        n_i = run_bundle(f"{name}: 0->O(-2a-b-g)->...->E->0", bundle, weights)
        vb_results.append({"name": name, "abc": (a, b, c), "n_i": n_i})

    # Singular sheaves from M(7)
    sing_results = compute_singular_sheaves_D11(weights)

    # Full summary
    all_n_i = [r['n_i'] for r in vb_results] + [r['n_i'] for r in sing_results]

    print("\n\n" + "=" * 60)
    print("  FULL SUMMARY — M(11)")
    print(f"  {len(vb_results)} vector bundles + {len(sing_results)} singular sheaves")
    print(f"  = {len(all_n_i)} total fixed points")
    print("=" * 60)

    print(f"\n  Vector bundles:")
    for r in vb_results:
        print(f"    {r['name']:12s}  n_i={r['n_i']}")

    print(f"\n  Singular sheaves (from M(7), d=1):")
    for r in sing_results:
        print(f"    {r['name']:45s}  n_i={r['n_i']}")

    # Betti numbers
    max_n = max(all_n_i) if all_n_i else 0
    print(f"\n  Betti numbers of M(11):")
    betti = {}
    for p in range(max_n + 1):
        count = all_n_i.count(p)
        if count > 0:
            betti[2 * p] = count
            print(f"    b_{2*p} = {count}")

    poincare_terms = []
    for k in sorted(betti.keys()):
        if betti[k] == 1:
            poincare_terms.append(f"t^{k}" if k > 0 else "1")
        else:
            poincare_terms.append(f"{betti[k]}t^{k}" if k > 0 else str(betti[k]))
    print(f"\n  P_t(M) = {' + '.join(poincare_terms)}")
    print(f"  chi(M) = {sum(betti.values())}")

    return vb_results, sing_results


# ─── Singular sheaves from M(7) bundles ──────────────────────────────────────

def bundles_M7():
    """The 3 vector bundles of M(7) = M(D=7), (a,b,c) permutations of (2,1,1).

    These use the same bundle_from_L with the twist, but with smaller (a,b,c).
    For M(7): 0 -> O(-alpha-beta-gamma) -> O(aD_a)xO(bD_b)xO(cD_g) (x) O(-a-b-g) -> E -> 0

    Actually from the earlier work, M(7) bundles have filtrations:
      Ray rho: full at i<=-1, line at i=0..width-1, zero after.
    With widths (2,1,1) permutations. But with the twist by O(-alpha-beta-gamma)
    the shifts are alpha:-1, beta:-1, gamma:-1, giving:
      Ray alpha: full at i<=-1, line at i=0..a-1-1=a-2
      Ray beta: full at i<=-1, line at i=0..b-1-1=b-2
    That doesn't match M(7)...

    Let's just use bundle_from_L with the appropriate (a,b,c) for M(7).
    M(7) has (a,b,c) permutations of (2,2,1) from count_solutions (odd parity, c2=2).
    But with our twist O(-2alpha-beta-gamma), we get:
      alpha: line at -1..a-2, beta: line at 0..b-1, gamma: line at 0..c-1
    For (2,2,1): alpha line at -1..0 (width 2), beta line at 0..1 (width 2), gamma line at 0 (width 1)
    That gives widths (2,2,1) -- matches M(7)!
    """
    perms = [(2, 2, 1), (2, 1, 2), (1, 2, 2)]
    bundles = []
    for abc in perms:
        bundles.append((f"M7_E{abc}", abc, bundle_from_L(*abc)))
    return bundles


def compute_singular_sheaves_D11(weights):
    """Compute all d=1 singular sheaves for M(11) coming from M(7) bundles.

    For each M(7) bundle, for each cone, find the 2 valid singularity positions,
    introduce them, and compute Ext1.

    Returns list of results.
    """
    from betti_helpers import (
        find_valid_singularities, introduce_singularity
    )

    fan = fan_P2()
    m7_bundles = bundles_M7()

    results = []

    print("\n\n" + "=" * 60)
    print("  SINGULAR SHEAVES in M(11) from M(7) bundles (d=1 sing.)")
    print("=" * 60)

    for bname, abc, bundle in m7_bundles:
        # Compute base E-intersection tables
        base_E_ints = {}
        for ci in range(len(fan.cones)):
            base_E_ints[ci] = compute_E_intersection(bundle, ci)

        # Find valid singularities for each cone
        for ci in range(len(fan.cones)):
            r1, r2 = fan.cones[ci]
            valid_sings = find_valid_singularities(base_E_ints[ci])

            for sing_pt in valid_sings:
                # Modify E-intersection on this cone only
                E_ints_mod = {}
                for ci2 in range(len(fan.cones)):
                    if ci2 == ci:
                        E_ints_mod[ci2] = introduce_singularity(base_E_ints[ci2], sing_pt)
                    else:
                        E_ints_mod[ci2] = dict(base_E_ints[ci2])

                # Compute m_dicts
                m_dicts = {}
                for ci2 in range(len(fan.cones)):
                    m_dicts[ci2] = m_from_E_intersection(E_ints_mod[ci2])

                # Compute Ext1
                ext1_expr, t_vars = compute_ext1(bundle, weights, m_dicts=m_dicts)

                if ext1_expr != 0:
                    wclass = classify_weights(ext1_expr, t_vars)
                    n_i = wclass['n_i']
                else:
                    n_i = 0

                name = f"{bname} sing@({RAY_NAMES[r1]},{RAY_NAMES[r2]}):{sing_pt}"
                results.append({"name": name, "n_i": n_i, "ext1": ext1_expr})

                print(f"\n  {name}")
                print(f"    Ext1 = {ext1_expr}")
                print(f"    n_i = {n_i}")

    return results


if __name__ == "__main__":
    main()

"""
Betti numbers for moduli of toric sheaves on P², discriminant D=3.

Fixed points:
- 1 toric vector bundle: T_{P²}(-2) = T_{P²}(-D_β-D_γ)
- 6 torsion-free sheaves obtained by introducing singularities

Torus action: (t₁,t₂)·[x:y:z] = [t₁x : t₂y : z]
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
    fan_P2, compute_chern_class, compute_bifiltration,
)
from betti_helpers import (
    compute_weights_from_action, find_opposite_ray,
    compute_E_contribution, compute_E_contribution_from_m,
    compute_ext1, classify_weights,
    compute_E_intersection, m_from_E_intersection, introduce_singularity,
    format_laurent_poly, poly_bar,
    print_bifiltration_matrix, print_E_intersection,
)


RAY_NAMES = {0: "α", 1: "β", 2: "γ"}

# Torus action: (t₁,t₂)·[x:y:z] = [t₁t₂x : t₂y : z]
ACTION_MATRIX = np.array([
    [1, 0, 0],
    [1, 1, 0],
])


# ─── The base vector bundle T_{P²}(-2) ───────────────────────────────────────

def bundle_TP2_minus2() -> KlyachkoBundle:
    """T_{P²}(-D_β - D_γ) = T_{P²}(-2).

    Filtrations:
      α: C² at i≤0, span{e₂} at i=1, 0 at i≥2
      β: C² at i≤-1, span{e₁} at i=0, 0 at i≥1
      γ: C² at i≤-1, span{(1,1)} at i=0, 0 at i≥1
    """
    fan = fan_P2()
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0.0, 1.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 1.0]])}),
    })


# ─── Singularity specifications ──────────────────────────────────────────────

# Each singularity is: (cone_index, (i, j)) where cone ordering is (α,β)=0, (β,γ)=1, (γ,α)=2
# The 6 singular sheaves, each with ONE singularity point:
SINGULARITIES = [
    {"name": "Sing at (α,β):(0,0)", "cone": 0, "point": (0, 0)},
    {"name": "Sing at (α,β):(1,-1)", "cone": 0, "point": (1, -1)},
    {"name": "Sing at (β,γ):(-1,0)", "cone": 1, "point": (-1, 0)},
    {"name": "Sing at (β,γ):(0,-1)", "cone": 1, "point": (0, -1)},
    {"name": "Sing at (γ,α):(0,0)", "cone": 2, "point": (0, 0)},
    {"name": "Sing at (γ,α):(-1,1)", "cone": 2, "point": (-1, 1)},
]


# ─── Pipeline ─────────────────────────────────────────────────────────────────

def run_bundle(name: str, bundle: KlyachkoBundle, weights: dict, m_dicts=None):
    """Full Ext¹ pipeline. If m_dicts provided, uses those (for singular sheaves)."""
    fan = bundle.fan

    print(f"\n{'─'*60}")
    print(f"  {name}")
    print(f"{'─'*60}")

    # Bifiltration matrices
    for cone_idx in range(len(fan.cones)):
        r1, r2 = fan.cones[cone_idx]
        if m_dicts:
            print_bifiltration_matrix(m_dicts[cone_idx], RAY_NAMES[r1], RAY_NAMES[r2])
        else:
            mults = compute_bifiltration(bundle, cone_idx)
            print_bifiltration_matrix(mults, RAY_NAMES[r1], RAY_NAMES[r2])

    # E(x_σ)
    print("  E(x_σ):")
    for cone_idx in range(len(fan.cones)):
        r1, r2 = fan.cones[cone_idx]
        opp = find_opposite_ray(fan, cone_idx)
        if m_dicts:
            poly = compute_E_contribution_from_m(m_dicts[cone_idx], fan, cone_idx, weights)
        else:
            poly = compute_E_contribution(bundle, cone_idx, weights)
        label = f"E(x_{{{RAY_NAMES[r1]}{RAY_NAMES[r2]}}})"
        print(f"    {label} = {format_laurent_poly(poly, ['t₁', 't₂'])}")
    print()

    # Ext¹
    ext1_expr, t_vars = compute_ext1(bundle, weights, m_dicts=m_dicts)
    print(f"  Ext¹ = {ext1_expr}")

    # Weight classification
    if ext1_expr != 0:
        wclass = classify_weights(ext1_expr, t_vars)
        print(f"  n⁺={wclass['positive']}, n⁻={wclass['negative']}, n⁰={wclass['zero']}, n_i={wclass['n_i']}")
    else:
        print(f"  n_i = 0 (isolated fixed point)")

    return ext1_expr, t_vars


def main():
    print("=" * 60)
    print("  BETTI NUMBERS — P², c₁=-H, c₂=1, D=3")
    print("  Torus action: (t₁,t₂)·[x:y:z] = [t₁x:t₂y:z]")
    print("=" * 60)

    bundle = bundle_TP2_minus2()
    fan = bundle.fan
    weights = compute_weights_from_action(fan, ACTION_MATRIX)

    # ─── Base bundle ───
    ext1_base, t_vars = run_bundle("T_{P²}(-2)  [vector bundle]", bundle, weights)

    # ─── Compute base E-intersection matrices (needed for singularities) ───
    base_E_ints = {}
    for cone_idx in range(len(fan.cones)):
        base_E_ints[cone_idx] = compute_E_intersection(bundle, cone_idx)

    # ─── 6 singular torsion-free sheaves ───
    print("\n\n" + "=" * 60)
    print("  SINGULAR TORSION-FREE SHEAVES (one singularity each)")
    print("=" * 60)

    results = []
    for sing in SINGULARITIES:
        cone_idx = sing["cone"]
        point = sing["point"]

        # Start with base E-intersections, introduce singularity on one cone
        E_ints_modified = {}
        for ci in range(len(fan.cones)):
            if ci == cone_idx:
                E_ints_modified[ci] = introduce_singularity(base_E_ints[ci], point)
            else:
                E_ints_modified[ci] = dict(base_E_ints[ci])

        # Compute m_dicts from modified E-intersections
        m_dicts = {}
        for ci in range(len(fan.cones)):
            m_dicts[ci] = m_from_E_intersection(E_ints_modified[ci])

        ext1_expr, t_vars = run_bundle(
            f"Sheaf #{SINGULARITIES.index(sing)+1}: {sing['name']}",
            bundle, weights, m_dicts=m_dicts
        )
        results.append({
            'name': sing['name'],
            'ext1': ext1_expr,
            'n_i': classify_weights(ext1_expr, t_vars)['n_i'] if ext1_expr != 0 else 0,
        })

    # ─── Hodge numbers / Betti numbers ───
    # Collect n_i from ALL 9 fixed points: 3 exact seq bundles + 6 singular sheaves
    # The exact seq bundles were computed earlier (n_i = 1, 3, 2)
    all_n_i_bundles = [1, 3, 2]  # from bundle_exact_seq, bundle_exact_seq_2, bundle_exact_seq_3
    all_n_i_singular = [r['n_i'] for r in results]
    all_n_i = all_n_i_bundles + all_n_i_singular

    print("\n\n" + "=" * 60)
    print("  HODGE NUMBERS — D=7 moduli (9 fixed points total)")
    print("  H^{p,q}(M) = ⊕ H^{p-n_i, q-n_i}(F_i)")
    print("  3 exact seq bundles: n_i = 1, 3, 2")
    print(f"  6 singular sheaves:  n_i = {all_n_i_singular}")
    print("=" * 60)

    max_n = max(all_n_i)

    print(f"\n  Hodge diamond (only H^{{p,p}} nonzero):")
    for p in range(max_n + 1):
        count = all_n_i.count(p)
        if count > 0:
            print(f"    H^{{{p},{p}}} = {count}")

    print(f"\n  Betti numbers:")
    betti = {}
    for p in range(max_n + 1):
        count = all_n_i.count(p)
        if count > 0:
            betti[2 * p] = count
            print(f"    b_{{{2*p}}} = {count}")

    poincare_terms = []
    for k in sorted(betti.keys()):
        if betti[k] == 1:
            poincare_terms.append(f"t^{k}" if k > 0 else "1")
        else:
            poincare_terms.append(f"{betti[k]}·t^{k}" if k > 0 else str(betti[k]))
    print(f"\n  P_t(M) = {' + '.join(poincare_terms)}")
    print(f"  χ(M) = {sum(betti.values())}")


if __name__ == "__main__":
    main()

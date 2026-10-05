"""
Betti numbers for M(15): D=15, c1=-H, c2=4 on P2.

Fixed points:
  d=0: 6 VBs (permutations of (4,4,1) and (2,2,3))
  d=1: 18 sheaves from M(11) VBs (3 VBs x 6 corners)
  d=2: 81 sheaves from M(7) VBs (3 VBs x 27 configs)
  d=3: 95 sheaves from M(3) VB (1 VB x 95 configs, including 3 P^1)

Total: 200 fixed loci (197 points + 3 P^1)

Torus action: (t1,t2)*[x:y:z] = [t1*x : t2*y : z]
"""

import sys
import os
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2, compute_chern_class,
)
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1, classify_weights,
    find_valid_singularities, introduce_singularity,
    compute_E_contribution_from_m,
)
from singularity_enum import enumerate_all_d_configs

RAY_NAMES = {0: "alpha", 1: "beta", 2: "gamma"}
ACTION_MATRIX = np.array([[1, 0, 0], [0, 1, 0]])


def bundle_from_L(a, b, c):
    """E(a,b,c) tensored by O(-2D_alpha - D_beta - D_gamma)."""
    fan = fan_P2()
    r = 2
    la = np.array([[1.0, 0.0]])
    lb = np.array([[0.0, 1.0]])
    lg = np.array([[-1.0, -1.0]])

    levels_alpha = {-2: np.eye(2)}
    for i in range(-1, a - 2 + 1):
        levels_alpha[i] = la
    levels_beta = {-1: np.eye(2)}
    for i in range(0, b - 1 + 1):
        levels_beta[i] = lb
    levels_gamma = {-1: np.eye(2)}
    for i in range(0, c - 1 + 1):
        levels_gamma[i] = lg

    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, levels_alpha),
        1: KlyachkoFiltration(r, levels_beta),
        2: KlyachkoFiltration(r, levels_gamma),
    })


def bundle_M3():
    """T_{P2}(-2)."""
    fan = fan_P2()
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0.0, 1.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 1.0]])}),
    })


def compute_ext1_for_config(bundle, weights, config, padding=4):
    """Compute Ext1 for a singularity config (positions across cones).

    config['positions'] = {cone_idx: tuple_of_positions}
    Returns (ext1_expr, t_vars, n_i).
    """
    fan = bundle.fan
    base_E_ints = {ci: compute_E_intersection(bundle, ci, padding=padding) for ci in range(len(fan.cones))}

    # Apply singularities
    E_ints_mod = {}
    for ci in range(len(fan.cones)):
        E_mod = dict(base_E_ints[ci])
        if ci in config['positions']:
            for pt in config['positions'][ci]:
                E_mod[pt] = E_mod.get(pt, 0) - 1
        E_ints_mod[ci] = E_mod

    m_dicts = {ci: m_from_E_intersection(E_ints_mod[ci]) for ci in range(len(fan.cones))}
    ext1_expr, t_vars = compute_ext1(bundle, weights, m_dicts=m_dicts)

    if ext1_expr != 0:
        wclass = classify_weights(ext1_expr, t_vars)
        n_i = wclass['n_i']
    else:
        n_i = 0

    return ext1_expr, t_vars, n_i


def main():
    t_total = time.time()
    fan = fan_P2()
    weights = compute_weights_from_action(fan, ACTION_MATRIX)

    all_n_i = []  # (n_i, P_t_contribution) pairs
    # P_t contribution: for a point it's 1, for P^1 it's (1+t^2), for (P^1)^k it's (1+t^2)^k

    # === d=0: 6 vector bundles ===
    print("=" * 60)
    print("  d=0: Vector bundles")
    print("=" * 60)
    t0 = time.time()

    vb_abcs = [(4, 4, 1), (4, 1, 4), (1, 4, 4), (2, 2, 3), (2, 3, 2), (3, 2, 2)]
    for abc in vb_abcs:
        bundle = bundle_from_L(*abc)
        ext1, t_vars, n_i = compute_ext1_for_config(bundle, weights, {'positions': {}})
        all_n_i.append((n_i, 0))  # 0 free = point
        print(f"  E{abc}: n_i={n_i}")

    print(f"  Time: {time.time()-t0:.2f}s")

    # === d=1: 18 sheaves from M(11) VBs ===
    print(f"\n{'='*60}")
    print("  d=1: From M(11) vector bundles")
    print("=" * 60)
    t0 = time.time()

    m11_abcs = [(3, 3, 1), (3, 1, 3), (1, 3, 3)]
    for abc in m11_abcs:
        bundle = bundle_from_L(*abc)
        base_E_ints = {ci: compute_E_intersection(bundle, ci) for ci in range(3)}
        for ci in range(3):
            corners = find_valid_singularities(base_E_ints[ci])
            for pt in corners:
                config = {'positions': {ci: (pt,)}}
                _, _, n_i = compute_ext1_for_config(bundle, weights, config)
                all_n_i.append((n_i, 0))
                r1, r2 = fan.cones[ci]
                print(f"  E{abc} @({RAY_NAMES[r1]},{RAY_NAMES[r2]}):{pt} -> n_i={n_i}")

    print(f"  Time: {time.time()-t0:.2f}s")

    # === d=2: 81 sheaves from M(7) VBs ===
    print(f"\n{'='*60}")
    print("  d=2: From M(7) vector bundles")
    print("=" * 60)
    t0 = time.time()

    m7_abcs = [(2, 2, 1), (2, 1, 2), (1, 2, 2)]
    for abc in m7_abcs:
        bundle = bundle_from_L(*abc)
        configs = enumerate_all_d_configs(bundle, 2)
        for cfg in configs:
            _, _, n_i = compute_ext1_for_config(bundle, weights, cfg)
            all_n_i.append((n_i, cfg['n_free']))

    print(f"  {len(m7_abcs)*27} sheaves computed")
    print(f"  Time: {time.time()-t0:.2f}s")

    # === d=3: 95 sheaves from M(3) VB ===
    print(f"\n{'='*60}")
    print("  d=3: From M(3) vector bundle")
    print("=" * 60)
    t0 = time.time()

    bundle_m3 = bundle_M3()
    configs_d3 = enumerate_all_d_configs(bundle_m3, 3)
    for cfg in configs_d3:
        _, _, n_i = compute_ext1_for_config(bundle_m3, weights, cfg)
        all_n_i.append((n_i, cfg['n_free']))

    print(f"  {len(configs_d3)} sheaves computed ({sum(1 for _,nf in all_n_i[-len(configs_d3):] if nf>0)} with P^1)")
    print(f"  Time: {time.time()-t0:.2f}s")

    # === Betti numbers ===
    print(f"\n{'='*60}")
    print(f"  BETTI NUMBERS of M(15)")
    print(f"  Total fixed loci: {len(all_n_i)}")
    print("=" * 60)

    # Compute Poincare polynomial
    # Each fixed locus contributes t^{2*n_i} * P_t(F_i)
    # F_i = point: P_t = 1
    # F_i = (P^1)^k: P_t = (1+t^2)^k
    # So contribution to b_{2p}: coeff of t^{2p} in t^{2*n_i} * (1+t^2)^{n_free}

    max_deg = 30  # more than enough
    poincare = [0] * (max_deg + 1)

    for n_i, n_free in all_n_i:
        # (1+t^2)^{n_free} has coefficients C(n_free, k) at degree 2k
        from math import comb
        for k in range(n_free + 1):
            deg = 2 * n_i + 2 * k
            if deg <= max_deg:
                poincare[deg] += comb(n_free, k)

    # Print Betti numbers
    print(f"\n  Betti numbers (b_{{2k}} only nonzero):")
    betti = {}
    for k in range(0, max_deg + 1, 2):
        if poincare[k] > 0:
            betti[k] = poincare[k]
            print(f"    b_{k} = {poincare[k]}")

    # Poincare polynomial
    terms = []
    for k in sorted(betti.keys()):
        c = betti[k]
        if k == 0:
            terms.append(str(c) if c > 1 else "1")
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    print(f"\n  P_t(M(15)) = {' + '.join(terms)}")
    print(f"  chi(M(15)) = {sum(betti.values())}")
    print(f"\n  Total computation time: {time.time()-t_total:.2f}s")


if __name__ == "__main__":
    main()

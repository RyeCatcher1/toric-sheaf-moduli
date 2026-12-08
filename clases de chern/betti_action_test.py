"""
betti_action_test.py — Compare Betti numbers of M(D) on P² 
computed with different torus actions.

The BB decomposition depends on the choice of action (weights),
but the Betti numbers should be independent of the generic 1-PS choice.

Usage:
    python betti_action_test.py [D] [--action MATRIX]

Default: D=7, compares standard action vs alternative.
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
sys.path.insert(0, os.path.join(os.path.dirname(__file__), 'calculo_numeros_de_betti'))
sys.path.insert(0, os.path.dirname(__file__))

import numpy as np
from toric_stability import KlyachkoFiltration, KlyachkoBundle, fan_P2
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1_fast, classify_weights_fast,
)
from singularity_enum import enumerate_all_d_configs


fan = fan_P2()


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


def get_vb_data(D):
    if D == 3:
        return [('T_P2(-2)', bundle_M3())]
    abcs_map = {
        7: [(2,2,1),(2,1,2),(1,2,2)],
        11: [(3,3,1),(3,1,3),(1,3,3)],
        15: [(4,4,1),(4,1,4),(1,4,4),(2,2,3),(2,3,2),(3,2,2)],
    }
    abcs = abcs_map.get(D, [])
    return [(f"E{abc}", bundle_from_L(*abc)) for abc in abcs]


def compute_betti(D, action_matrix, label=""):
    """Compute Betti numbers of M(D) with the given action matrix."""
    weights = compute_weights_from_action(fan, action_matrix)
    max_d = D // 4

    t0 = time.time()
    all_results = []  # (n_i, n0)

    for d in range(max_d + 1):
        D_base = D - 4 * d
        vbs = get_vb_data(D_base)

        for vb_name, bundle in vbs:
            if d == 0:
                cfg = {'positions': {}}
            else:
                pass  # handled below

        if d == 0:
            for vb_name, bundle in vbs:
                base_E = {ci: compute_E_intersection(bundle, ci, padding=6) for ci in range(3)}
                m_d = {ci: m_from_E_intersection(base_E[ci]) for ci in range(3)}
                ext1 = compute_ext1_fast(bundle, weights, m_dicts=m_d)
                if ext1:
                    wc = classify_weights_fast(ext1)
                    all_results.append((wc['n_i'], wc['zero']))
                else:
                    all_results.append((0, 0))

    # For d > 0, enumerate singularities
    for d in range(1, max_d + 1):
        D_base = D - 4 * d
        vbs = get_vb_data(D_base)
        for vb_name, bundle in vbs:
            cfgs = enumerate_all_d_configs(bundle, d)
            padding = max(d + 2, 6)
            base_E = {ci: compute_E_intersection(bundle, ci, padding=padding) for ci in range(3)}
            for cfg in cfgs:
                E_mod = {}
                for ci in range(3):
                    em = dict(base_E[ci])
                    if ci in cfg['positions']:
                        for pt in cfg['positions'][ci]:
                            em[pt] = em.get(pt, 0) - 1
                    E_mod[ci] = em
                m_d = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(3)}
                ext1 = compute_ext1_fast(bundle, weights, m_dicts=m_d)
                if ext1:
                    wc = classify_weights_fast(ext1)
                    all_results.append((wc['n_i'], wc['zero']))
                else:
                    all_results.append((0, 0))

    # Compute Betti numbers
    poincare = {}
    for ni, n0 in all_results:
        for k in range(n0 + 1):
            deg = 2 * ni + 2 * k
            poincare[deg] = poincare.get(deg, 0) + comb(n0, k)

    betti = {k: v for k, v in sorted(poincare.items()) if v > 0}
    elapsed = time.time() - t0

    print(f"\n{'='*60}")
    print(f"  M({D}) with action: {label}")
    print(f"  Action matrix:\n    {action_matrix.tolist()}")
    print(f"  Weights: {dict(enumerate(action_matrix.T.tolist()))}")
    print(f"  Time: {elapsed:.1f}s, Loci: {len(all_results)}")
    print(f"{'='*60}")

    keys = sorted(betti.keys())
    max_k = keys[-1] if keys else 0
    is_pal = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)
    chi = sum(betti.values())

    print(f"  chi = {chi}, palindromic = {is_pal}")
    print(f"  Betti: {betti}")

    return betti


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("D", type=int, nargs="?", default=7)
    args = parser.parse_args()
    D = args.D

    # Standard action: (t1,t2)·[x:y:z] = [t1*x : t2*y : z]
    # Weights on homogeneous coords: w_x=(1,0), w_y=(0,1), w_z=(0,0)
    action1 = np.array([[1, 0, 0],
                        [0, 1, 0]])

    # Alternative: (t1,t2)·[x:y:z] = [t1*x : t2*y : t1^{-1}t2^{-1}*z]
    # Weights: w_x=(1,0), w_y=(0,1), w_z=(-1,-1)
    action2 = np.array([[1, 0, -1],
                        [0, 1, -1]])

    print(f"Comparing Betti numbers of M({D}) on P² with two actions:")

    b1 = compute_betti(D, action1, label="standard [t1:t2:1]")
    b2 = compute_betti(D, action2, label="alternative [t1:t2:t1^-1*t2^-1]")

    print(f"\n{'='*60}")
    if b1 == b2:
        print("  ✓ BETTI NUMBERS AGREE")
    else:
        print("  ✗ BETTI NUMBERS DIFFER!")
        for k in sorted(set(list(b1.keys()) + list(b2.keys()))):
            v1 = b1.get(k, 0)
            v2 = b2.get(k, 0)
            if v1 != v2:
                print(f"    b_{k}: action1={v1}, action2={v2}")
    print(f"{'='*60}")

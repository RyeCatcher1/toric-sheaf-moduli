"""
Betti numbers for M(19): D=19, c1=-H, c2=5 on P2.
Expected complex dimension = 16, max cohomological degree = b_32.

Layers:
  d=0: 3 VBs (permutations of (5,5,1))
  d=1: 36 from M(15) VBs (6 VBs x 6 corners)
  d=2: 81 from M(11) VBs (3 VBs x 27)
  d=3: 285 from M(7) VBs (3 VBs x 95)
  d=4: 297 from M(3) VB (1 VB x 297, includes 24 P^1)

Total: 702 fixed loci.
"""

import sys
import os
import time
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2, compute_chern_class,
)
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1, classify_weights,
    find_valid_singularities,
)
from singularity_enum import enumerate_all_d_configs

RAY_NAMES = {0: "alpha", 1: "beta", 2: "gamma"}
ACTION_MATRIX = np.array([[1, 0, 0], [0, 1, 0]])


def bundle_from_L(a, b, c):
    fan = fan_P2()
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
    fan = fan_P2()
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0., 1.]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 0.]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 1.]])}),
    })


def compute_ni_for_config(bundle, weights, config, padding=6):
    fan = bundle.fan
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
        return wc['n_i'], wc['positive'] + wc['negative'] + wc['zero']
    return 0, 0


def main():
    t_total = time.time()
    fan = fan_P2()
    weights = compute_weights_from_action(fan, ACTION_MATRIX)

    all_results = []  # (n_i, n_free)

    # d=0: 3 VBs
    print("d=0: 3 VBs (5,5,1) permutations")
    t0 = time.time()
    for abc in [(5,5,1), (5,1,5), (1,5,5)]:
        b = bundle_from_L(*abc)
        ni, dim_ext = compute_ni_for_config(b, weights, {'positions': {}})
        all_results.append((ni, 0))
        print(f"  E{abc}: n_i={ni}, dim_ext1={dim_ext}")
    print(f"  Time: {time.time()-t0:.1f}s")

    # d=1: from M(15) VBs (6 VBs x 6 corners)
    print(f"\nd=1: from M(15) VBs")
    t0 = time.time()
    m15_abcs = [(4,4,1),(4,1,4),(1,4,4),(2,2,3),(2,3,2),(3,2,2)]
    for abc in m15_abcs:
        b = bundle_from_L(*abc)
        cfgs = enumerate_all_d_configs(b, 1)
        for cfg in cfgs:
            ni, dim_ext = compute_ni_for_config(b, weights, cfg)
            all_results.append((ni, cfg['n_free']))
    print(f"  {len(m15_abcs)*6} configs. Time: {time.time()-t0:.1f}s")

    # d=2: from M(11) VBs (3 VBs x 27)
    print(f"\nd=2: from M(11) VBs")
    t0 = time.time()
    m11_abcs = [(3,3,1),(3,1,3),(1,3,3)]
    for abc in m11_abcs:
        b = bundle_from_L(*abc)
        cfgs = enumerate_all_d_configs(b, 2)
        for cfg in cfgs:
            ni, dim_ext = compute_ni_for_config(b, weights, cfg)
            all_results.append((ni, cfg['n_free']))
    print(f"  {len(m11_abcs)*27} configs. Time: {time.time()-t0:.1f}s")

    # d=3: from M(7) VBs (3 VBs x 95)
    print(f"\nd=3: from M(7) VBs")
    t0 = time.time()
    m7_abcs = [(2,2,1),(2,1,2),(1,2,2)]
    for abc in m7_abcs:
        b = bundle_from_L(*abc)
        cfgs = enumerate_all_d_configs(b, 3)
        for cfg in cfgs:
            ni, dim_ext = compute_ni_for_config(b, weights, cfg)
            all_results.append((ni, cfg['n_free']))
    print(f"  {len(m7_abcs)*95} configs. Time: {time.time()-t0:.1f}s")

    # d=4: from M(3) VB (1 VB x 297)
    print(f"\nd=4: from M(3) VB")
    t0 = time.time()
    bm3 = bundle_M3()
    cfgs = enumerate_all_d_configs(bm3, 4)
    for cfg in cfgs:
        ni, dim_ext = compute_ni_for_config(bm3, weights, cfg, padding=5)
        all_results.append((ni, cfg['n_free']))
    print(f"  {len(cfgs)} configs. Time: {time.time()-t0:.1f}s")

    # === Validation ===
    print(f"\n{'='*60}")
    print(f"  VALIDATION")
    print(f"{'='*60}")
    print(f"  Total fixed loci: {len(all_results)}")

    # Check for negative n_i
    neg = [(ni, nf) for ni, nf in all_results if ni < 0]
    if neg:
        print(f"  WARNING: {len(neg)} configs with n_i < 0!")

    # Check dim_ext1 = 16 for all (not stored, just validate n_i range)
    max_ni = max(ni for ni, _ in all_results)
    min_ni = min(ni for ni, _ in all_results)
    print(f"  n_i range: [{min_ni}, {max_ni}]")

    # === Betti numbers ===
    print(f"\n{'='*60}")
    print(f"  BETTI NUMBERS of M(19)")
    print(f"{'='*60}")

    max_deg = 40
    poincare = [0] * (max_deg + 1)
    for n_i, n_free in all_results:
        for k in range(n_free + 1):
            deg = 2 * n_i + 2 * k
            if 0 <= deg <= max_deg:
                poincare[deg] += comb(n_free, k)

    betti = {}
    for k in range(0, max_deg + 1, 2):
        if poincare[k] > 0:
            betti[k] = poincare[k]
            print(f"    b_{k} = {poincare[k]}")

    # Palindrome check
    keys = sorted(betti.keys())
    max_k = keys[-1] if keys else 0
    is_palindrome = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)
    print(f"\n  Palindromic: {is_palindrome}")
    print(f"  b_0 = {betti.get(0, 0)}, b_{max_k} = {betti.get(max_k, 0)}")

    terms = []
    for k in sorted(betti.keys()):
        c = betti[k]
        if k == 0:
            terms.append(str(c) if c > 1 else "1")
        elif c == 1:
            terms.append(f"t^{k}")
        else:
            terms.append(f"{c}t^{k}")
    print(f"\n  P_t(M(19)) = {' + '.join(terms)}")
    print(f"  chi(M(19)) = {sum(betti.values())}")
    print(f"\n  Total time: {time.time()-t_total:.1f}s")


if __name__ == "__main__":
    main()

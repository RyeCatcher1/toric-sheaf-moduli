"""
Betti numbers for M(23): D=23, c1=-H, c2=6 on P2.
Expected complex dimension = 20.

Layers:
  d=0: 9 VBs (perms of (6,6,1) and (2,3,4))
  d=1: from M(19) 3 VBs (perms of (5,5,1))
  d=2: from M(15) 6 VBs (perms of (4,4,1) and (2,2,3))
  d=3: from M(11) 3 VBs (perms of (3,3,1))
  d=4: from M(7) 3 VBs (perms of (2,2,1))
  d=5: from M(3) 1 VB (T_P2(-2))
"""

import sys, os, time
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1, classify_weights,
)
from singularity_enum import enumerate_all_d_configs

ACTION = np.array([[1, 0, 0], [0, 1, 0]])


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


def compute_ni(bundle, weights, config, padding=6):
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
        return wc['n_i'], wc['zero']
    return 0, 0


def process_layer(label, bundles_abcs, d, weights, all_results):
    """Process a full layer: enumerate configs and compute n_i for each."""
    t0 = time.time()
    count = 0
    for abc in bundles_abcs:
        bundle = bundle_from_L(*abc)
        cfgs = enumerate_all_d_configs(bundle, d)
        for cfg in cfgs:
            ni, n0 = compute_ni(bundle, weights, cfg)
            all_results.append((ni, cfg['n_free']))
            count += 1
    elapsed = time.time() - t0
    pts = sum(1 for ni, nf in all_results[-count:] if nf == 0)
    p1s = count - pts
    print(f"  {label}: {count} configs ({pts} pts, {p1s} P^1). Time: {elapsed:.1f}s")
    return count


def main():
    t_total = time.time()
    fan = fan_P2()
    weights = compute_weights_from_action(fan, ACTION)
    all_results = []

    print("M(23): D=23, c1=-H, c2=6. Expected dim=20.")
    print()

    # d=0
    t0 = time.time()
    d0_abcs = [(6,6,1),(6,1,6),(1,6,6),(2,3,4),(2,4,3),(3,2,4),(3,4,2),(4,2,3),(4,3,2)]
    for abc in d0_abcs:
        b = bundle_from_L(*abc)
        ni, n0 = compute_ni(b, weights, {'positions': {}})
        all_results.append((ni, 0))
    print(f"  d=0: {len(d0_abcs)} VBs. Time: {time.time()-t0:.1f}s")

    # d=1: from M(19) VBs
    m19_abcs = [(5,5,1),(5,1,5),(1,5,5)]
    process_layer("d=1 (M19 VBs)", m19_abcs, 1, weights, all_results)

    # d=2: from M(15) VBs
    m15_abcs = [(4,4,1),(4,1,4),(1,4,4),(2,2,3),(2,3,2),(3,2,2)]
    process_layer("d=2 (M15 VBs)", m15_abcs, 2, weights, all_results)

    # d=3: from M(11) VBs
    m11_abcs = [(3,3,1),(3,1,3),(1,3,3)]
    process_layer("d=3 (M11 VBs)", m11_abcs, 3, weights, all_results)

    # d=4: from M(7) VBs
    m7_abcs = [(2,2,1),(2,1,2),(1,2,2)]
    process_layer("d=4 (M7 VBs)", m7_abcs, 4, weights, all_results)

    # d=5: from M(3) VB
    t0 = time.time()
    bm3 = bundle_M3()
    cfgs = enumerate_all_d_configs(bm3, 5)
    for cfg in cfgs:
        ni, n0 = compute_ni(bm3, weights, cfg)
        all_results.append((ni, cfg['n_free']))
    count = len(cfgs)
    pts = sum(1 for ni, nf in all_results[-count:] if nf == 0)
    p1s = count - pts
    print(f"  d=5 (M3 VB): {count} configs ({pts} pts, {p1s} P^1). Time: {time.time()-t0:.1f}s")

    # Betti numbers
    print(f"\n{'='*60}")
    print(f"  Total fixed loci: {len(all_results)}")
    max_deg = 50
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

    keys = sorted(betti.keys())
    max_k = keys[-1] if keys else 0
    is_pal = all(betti.get(k, 0) == betti.get(max_k - k, 0) for k in keys)
    print(f"\n  Palindromic: {is_pal}")
    print(f"  chi = {sum(betti.values())}")
    print(f"  Total time: {time.time()-t_total:.1f}s")


if __name__ == "__main__":
    main()

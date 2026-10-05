"""Check that P^1 configs have exactly n_free zero-weight monomials in Ext1."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import *
from betti_helpers import *
from singularity_enum import enumerate_all_d_configs

fan = fan_P2()
ACTION = np.array([[1,0,0],[0,1,0]])
weights = compute_weights_from_action(fan, ACTION)

def bundle_M3():
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0.,1.]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.,0.]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.,1.]])}),
    })

bm3 = bundle_M3()
cfgs = enumerate_all_d_configs(bm3, 4)
p1_cfgs = [c for c in cfgs if c['n_free'] > 0]
print(f"d=4: {len(cfgs)} total, {len(p1_cfgs)} with P^1")

bad = 0
for idx, cfg in enumerate(p1_cfgs):
    base_E = {ci: compute_E_intersection(bm3, ci, padding=6) for ci in range(3)}
    E_mod = {}
    for ci in range(3):
        em = dict(base_E[ci])
        if ci in cfg['positions']:
            for pt in cfg['positions'][ci]:
                em[pt] = em.get(pt, 0) - 1
        E_mod[ci] = em
    m_d = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(3)}
    e, tv = compute_ext1(bm3, weights, m_dicts=m_d)
    if e != 0:
        wc = classify_weights(e, tv)
        n0 = wc['zero']
        ni = wc['n_i']
        dim = wc['positive'] + wc['negative'] + wc['zero']
        ok = "OK" if n0 == cfg['n_free'] else "BAD"
        if n0 != cfg['n_free']:
            bad += 1
            print(f"  BAD: n_free={cfg['n_free']} but n0={n0}, ni={ni}, dim={dim}")
            print(f"       part={cfg['partition']} pos={cfg['positions']}")
    else:
        if cfg['n_free'] > 0:
            bad += 1
            print(f"  BAD: Ext1=0 but n_free={cfg['n_free']}")

print(f"\nTotal P^1 configs: {len(p1_cfgs)}, mismatches: {bad}")
if bad == 0:
    print("All P^1 configs have correct number of zero-weight monomials!")

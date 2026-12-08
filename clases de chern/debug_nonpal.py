"""
debug_nonpal.py — Dump full representation data for the non-palindromic case.

Surface: rays (1,0),(0,1),(-1,-1),(0,-1), H=[8,7], c1=[1,1], c2=3
Outputs every locus with its full Klyachko filtration data, E-intersection
tables, modified tables, m_dicts, and Ext1 polynomial.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, json
sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from math import comb
from fractions import Fraction
from itertools import product as iterproduct
import numpy as np

from betti_general import (
    build_fan_from_rays, build_bundle, compute_ext1, compute_ext1_with_m,
    search_stable, enumerate_d_configs,
)
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
H = [8, 7]
c1 = [1, 1]
c2_target = 3
MAX_DELTA = 12

fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e = len(rays); k = len(fan.pic_basis); nc = fan.num_cones()

def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t

max_d = c2_target - 1
all_data = []

for d in range(max_d + 1):
    c2b = c2_target - d
    print(f"Layer d={d}: searching c2={c2b}...")
    vbs = [v for v in search_stable(fan, D_in_basis, int_matrix, c1, H, MAX_DELTA) if v['c2'] == c2b]
    print(f"  {len(vbs)} VBs")

    for vi, vb in enumerate(vbs):
        bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])

        if d == 0:
            base_E = {ci: compute_E_intersection(bundle, ci, padding=6) for ci in range(nc)}
            m_dicts = {ci: m_from_E_intersection(base_E[ci]) for ci in range(nc)}
            ext1 = compute_ext1(bundle, fan)
            wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}

            # Filtration data
            filt_data = {}
            for ray_i in range(e):
                filt = bundle.filtrations[ray_i]
                levels_str = {str(k): v.tolist() for k, v in filt.levels.items()}
                filt_data[ray_i] = levels_str

            all_data.append({
                'layer': d, 'vb_index': vi,
                'A': list(vb['A']), 'deltas': list(vb['deltas']),
                'pattern': str(vb['pattern']),
                'filtrations': filt_data,
                'base_E': {str(ci): {f"{k[0]},{k[1]}": v for k, v in base_E[ci].items() if v > 0} for ci in range(nc)},
                'm_dicts': {str(ci): {f"{k[0]},{k[1]}": v for k, v in m_dicts[ci].items() if v != 0} for ci in range(nc)},
                'ext1': {f"{k[0]},{k[1]}": v for k, v in (ext1 or {}).items()},
                'n_i': wc['n_i'], 'n0': wc['zero'],
                'n_plus': wc['positive'], 'n_minus': wc['negative'],
            })
        else:
            cfgs = enumerate_d_configs(bundle, d)
            base_E = {ci: compute_E_intersection(bundle, ci, padding=max(d+2, 6)) for ci in range(nc)}

            for ci_idx, cfg in enumerate(cfgs):
                E_mod = {}
                for ci in range(nc):
                    em = dict(base_E[ci])
                    if ci in cfg['positions']:
                        for pt in cfg['positions'][ci]:
                            em[pt] = em.get(pt, 0) - 1
                    E_mod[ci] = em

                md = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(nc)}
                ext1 = compute_ext1_with_m(fan, md)
                wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}

                # Filtration data
                filt_data = {}
                for ray_i in range(e):
                    filt = bundle.filtrations[ray_i]
                    levels_str = {str(k): v.tolist() for k, v in filt.levels.items()}
                    filt_data[ray_i] = levels_str

                all_data.append({
                    'layer': d, 'vb_index': vi, 'cfg_index': ci_idx,
                    'A': list(vb['A']), 'deltas': list(vb['deltas']),
                    'pattern': str(vb['pattern']),
                    'filtrations': filt_data,
                    'positions': {str(ci): [list(p) for p in cfg['positions'][ci]] for ci in cfg['positions']},
                    'partition': list(cfg['partition']),
                    'n_free': cfg['n_free'],
                    'base_E': {str(ci): {f"{k[0]},{k[1]}": v for k, v in base_E[ci].items() if v > 0} for ci in range(nc)},
                    'E_mod': {str(ci): {f"{k[0]},{k[1]}": v for k, v in E_mod[ci].items() if v > 0} for ci in range(nc)},
                    'm_dicts': {str(ci): {f"{k[0]},{k[1]}": v for k, v in md[ci].items() if v != 0} for ci in range(nc)},
                    'ext1': {f"{k[0]},{k[1]}": v for k, v in (ext1 or {}).items()},
                    'n_i': wc['n_i'], 'n0': wc['zero'],
                    'n_plus': wc['positive'], 'n_minus': wc['negative'],
                })

    print(f"  Layer d={d} done, {len(all_data)} total loci so far")

# Save
with open('debug_nonpal_data.json', 'w') as f:
    json.dump({
        'surface': {'rays': rays, 'H': H, 'c1': c1, 'c2': c2_target},
        'int_matrix': int_matrix,
        'D_in_basis': D_in_basis,
        'loci': all_data,
    }, f, indent=2)

print(f"\nSaved {len(all_data)} loci to debug_nonpal_data.json")

# Quick summary
poincare = {}
for loc in all_data:
    ni, n0 = loc['n_i'], loc['n0']
    for kk in range(n0 + 1):
        deg = 2 * ni + 2 * kk
        poincare[deg] = poincare.get(deg, 0) + comb(n0, kk)
betti = {kk: v for kk, v in sorted(poincare.items()) if v > 0}
keys = sorted(betti.keys())
terms = [f"{betti[kk]}t^{kk}" if kk > 0 else str(betti[kk]) for kk in keys]
max_k = keys[-1] if keys else 0
is_pal = all(betti.get(kk, 0) == betti.get(max_k - kk, 0) for kk in keys)
print(f"P_t = {' + '.join(terms)}")
print(f"palindromic = {is_pal}")

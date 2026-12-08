"""
loci_compute.py -- enumeracion de los loci T-fijos de M_H(2, c1, c2) sobre una
superficie torica (precompute_all_loci), SIN dependencias de GUI.

Antes vivia en moduli_viewer_general.py, que importa tkinter al cargarse, asi
que nada se podia calcular en una maquina sin tkinter.  moduli_viewer_general
re-exporta estos nombres, de modo que los imports viejos (y los pickles de
_loci_cache, que referencian moduli_viewer_general.BettiResult) siguen
funcionando.
"""
import os
import sys
import time
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import (
    build_fan_from_rays, build_bundle, search_stable,
    compute_ext1, compute_ext1_with_m, enumerate_d_configs,
)
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast


# --- Presets ---
PRESETS = {
    "P2": {
        "rays": [(1, 0), (0, 1), (-1, -1)],
        "H": [1], "c1": [1], "c2": 1,
    },
    "F0": {
        "rays": [(1, 0), (0, 1), (-1, 0), (0, -1)],
        "H": [1, 1], "c1": [1, 0], "c2": 1,
    },
    "F1": {
        "rays": [(1, 0), (0, 1), (-1, 1), (0, -1)],
        "H": [1, 2], "c1": [0, 1], "c2": 1,
    },
    "dP7": {
        "rays": [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
        "H": [2, 3, 2], "c1": [0, 1, 0], "c2": 1,
    },
    "dP6": {
        "rays": [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
        "H": [1, 2, 2, 1], "c1": [0, 1, 0, 0], "c2": 1,
    },
    "dP5": {
        "rays": [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)],
        "H": [2, 3, 5, 3, 2], "c1": [0, 0, 1, 0, 0], "c2": 1,
    },
}


def precompute_all_loci(rays, H_basis, target_c1, c2_target, max_delta=10, progress_cb=None):
    """Compute all fixed loci organized by singularity depth. Returns layers list."""
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e = len(rays)
    k = len(fan.pic_basis)
    nc = fan.num_cones()

    def iv(d1, d2):
        t = 0
        for a in range(k):
            for b in range(k):
                t += d1[a] * d2[b] * int_matrix[a][b]
        return t

    c1H = iv(target_c1, H_basis)
    c1sq = iv(target_c1, target_c1)
    exp_dim = 4 * c2_target - c1sq - 3
    # Bogomolov: a semistable sheaf needs c2_base >= c1^2/4, so the torsion
    # (singularity) layers go up to d = c2_target - ceil(c1^2/4), not just
    # c2_target-1 (which silently assumed c2_base >= 1 and skipped the
    # c2_base=0, negative, ... layers even when stable bundles live there).
    min_c2_base = -(-c1sq // 4)          # ceil(c1sq / 4), integer-safe
    # if c2_target is already below the Bogomolov floor, no d has a chance
    # (not even d=0) -- still try d=0 so the search runs (and correctly
    # returns empty) instead of skipping the loop and leaving layers=[].
    max_d = max(0, c2_target - min_c2_base)

    from progress_eta import Progress, fmt_dt

    def say(msg):
        if progress_cb:
            progress_cb(msg)
        print(msg, flush=True)

    # --- plan (cheap): the stable-bundle search does not depend on d, so run
    # it ONCE (it used to be repeated per layer), then enumerate every torsion
    # config.  This gives the exact number of Ext^1 computations -- the only
    # expensive step -- before spending any time on them, so a real ETA can
    # be shown.
    say(f"Planning: stable bundles (c2 of layers d=0..{max_d}) ...")
    t_plan = time.time()
    # Solo se usan los c2 de las capas d = 0..max_d, asi que se pasan a
    # search_stable para que NO materialice las demas particiones (medido:
    # 34004 resultados construidos para quedarse con 8).
    c2_keep = set(c2_target - d for d in range(max_d + 1))
    all_vbs = search_stable(fan, D_in_basis, int_matrix, target_c1,
                            H_basis, max_delta, c2_keep=c2_keep)
    plan = []                                   # (d, c2b, [(vb, bundle, cfgs)])
    for d in range(max_d + 1):
        c2b = c2_target - d
        items = []
        for vb in (v for v in all_vbs if v['c2'] == c2b):
            bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])
            cfgs = None if d == 0 else enumerate_d_configs(bundle, d)
            items.append((vb, bundle, cfgs))
        plan.append((d, c2b, items))
    units = [sum(1 if d == 0 else len(c) for _, _, c in items)
             for d, _, items in plan]
    total_units = sum(units)
    say(f"Plan ready in {fmt_dt(time.time() - t_plan)}: "
        + ", ".join(f"d={d}: {len(items)} VBs -> {u} loci"
                    for (d, _, items), u in zip(plan, units))
        + f"   TOTAL {total_units} Ext^1 computations")

    prog = Progress(total_units, "Ext^1", every=10.0, cb=progress_cb)
    layers = []
    total_loci = 0

    for (d, c2b, items), u in zip(plan, units):
        say(f"Layer d={d} (c2={c2b}): {len(items)} VBs, {u} loci")
        layer_entries = []

        for vb, bundle, cfgs in items:
            if d == 0:
                # Vector bundle locus
                base_E = {ci: compute_E_intersection(bundle, ci, padding=6) for ci in range(nc)}
                ext1 = compute_ext1(bundle, fan)
                wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0,
                                                                'positive': 0, 'negative': 0}
                layer_entries.append({
                    'A': vb['A'], 'deltas': vb['deltas'],
                    'pattern': str(vb['pattern']),
                    'config': {'positions': {}, 'n_free': 0, 'partition': tuple([0]*nc)},
                    'base_E': base_E,
                    'ext1_weights': ext1,
                    'n_i': wc['n_i'], 'n_zero': wc['zero'],
                    'n_plus': wc.get('positive', 0), 'n_minus': wc.get('negative', 0),
                })
                prog.step(note=f"(layer d={d})")
            else:
                # Torsion-free sheaves with singularities
                base_E = {ci: compute_E_intersection(bundle, ci, padding=max(d+2, 6))
                          for ci in range(nc)}

                for cfg in cfgs:
                    E_mod = {}
                    for ci in range(nc):
                        em = dict(base_E[ci])
                        if ci in cfg['positions']:
                            for pt in cfg['positions'][ci]:
                                em[pt] = em.get(pt, 0) - 1
                        E_mod[ci] = em

                    md = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(nc)}
                    ext1 = compute_ext1_with_m(fan, md)
                    wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0,
                                                                    'positive': 0, 'negative': 0}
                    layer_entries.append({
                        'A': vb['A'], 'deltas': vb['deltas'],
                        'pattern': str(vb['pattern']),
                        'config': cfg,
                        'base_E': base_E,
                        'ext1_weights': ext1,
                        'n_i': wc['n_i'], 'n_zero': wc['zero'],
                        'n_plus': wc.get('positive', 0), 'n_minus': wc.get('negative', 0),
                    })
                    prog.step(note=f"(layer d={d})")

        total_loci += len(layer_entries)
        layers.append({'d': d, 'c2_base': c2b, 'entries': layer_entries})
        say(f"  Layer d={d}: {len(layer_entries)} loci")

    prog.finish()

    # Betti numbers.
    #
    # OLD ("raw") rule: every stratum is its own connected fixed component AND
    # that component is (P^1)^{n_0}.  Both halves are wrong -- a component
    # mixes several torsion layers d, and (P^1)^b //_w PGL_2 is only a product
    # of lines for b <= 4.  Kept for comparison only; see verify_bb.py, where
    # the raw rule fails lambda-independence (it is not even well defined).
    poincare = {}
    for layer in layers:
        for entry in layer['entries']:
            ni, n0 = entry['n_i'], entry['n_zero']
            for kk in range(n0 + 1):
                deg = 2 * ni + 2 * kk
                poincare[deg] = poincare.get(deg, 0) + comb(n0, kk)
    betti_raw = {kk: v for kk, v in sorted(poincare.items()) if v > 0}

    # Correct Bialynicki-Birula assembly.
    try:
        import betti_bb                      # local: avoids an import cycle
        P, _comps, _iso, _skip = betti_bb.assemble_layers(
            layers, betti_bb.HD_of(rays, H_basis))
        betti = betti_bb.betti_dict(P)
    except Exception as exc:                 # noqa: BLE001
        print(f"  [warn] BB assembly failed ({exc}); falling back to raw")
        betti = betti_raw

    return layers, BettiResult(betti, betti_raw), exp_dim, total_loci


class BettiResult(dict):
    """The corrected Betti dict, carrying the old/raw one as `.raw` so every
    existing caller (which just treats it as a dict) keeps working."""

    def __init__(self, betti, raw):
        super().__init__(betti)
        self.raw = dict(raw)

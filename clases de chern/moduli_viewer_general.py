"""
moduli_viewer_general.py — Viewer for fixed loci of M(r=2, c1, c2) on any smooth toric surface.

Shows E-intersection tables for each cone, singularity marks, Ext¹ data,
locus classification, and Betti number contribution.

Controls:
  Left/Right: navigate sheaves within current layer
  Up/Down: change singularity layer (d)
  Q: quit

Usage:
  python moduli_viewer_general.py --rays "(1,0),(0,1),(-1,1),(0,-1)" --H "1,2" --c1 "0,1" --c2 1
  python moduli_viewer_general.py --preset F0
"""

import sys
import os, time, re, argparse
from math import comb
from fractions import Fraction
from itertools import product as iterproduct
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np
import tkinter as tk
from tkinter import ttk

from betti_general import (
    build_fan_from_rays, build_bundle, search_stable,
    compute_ext1, compute_ext1_with_m, compute_dual_basis,
    enumerate_d_configs,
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
    all_vbs = search_stable(fan, D_in_basis, int_matrix, target_c1, H_basis, max_delta)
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


class GeneralModuliViewer:
    """Tkinter viewer for fixed loci on any toric surface."""

    def __init__(self, rays, H, c1, c2, layers, betti, exp_dim, total_loci):
        self.rays = rays
        self.H = H
        self.c1 = c1
        self.c2 = c2
        self.layers = layers
        self.betti = betti
        self.exp_dim = exp_dim
        self.total_loci = total_loci
        self.e = len(rays)
        self.nc = self.e  # number of cones = number of rays for complete fan

        self.current_layer = 0
        self.current_idx = 0

        self._build_ui()

    def _build_ui(self):
        self.root = tk.Tk()
        self.root.title(f"Moduli Viewer — {self.e} rays, c₂={self.c2}")
        self.root.configure(bg='#f0f0f0')

        # Key bindings
        self.root.bind('<Left>', self.prev_config)
        self.root.bind('<Right>', self.next_config)
        self.root.bind('<Up>', self.prev_layer)
        self.root.bind('<Down>', self.next_layer)
        self.root.bind('<q>', lambda e: self.root.quit())

        # Top: navigation
        top = tk.Frame(self.root, bg='#f0f0f0')
        top.pack(fill='x', padx=10, pady=5)

        self.nav_label = tk.Label(top, text="", font=("Consolas", 11, "bold"), bg='#f0f0f0')
        self.nav_label.pack(side='left')

        tk.Label(top, text="←→: loci  ↑↓: layer  Q: quit",
                 font=("Consolas", 9), fg='gray', bg='#f0f0f0').pack(side='right')

        # Info frame
        info_frame = tk.Frame(self.root, bg='#f0f0f0')
        info_frame.pack(fill='x', padx=10)

        self.info_label = tk.Label(info_frame, text="", font=("Consolas", 9),
                                   bg='#f0f0f0', justify='left')
        self.info_label.pack(side='left')

        # Canvas for E-intersection tables
        canvas_width = min(1600, 50 + self.nc * 350)
        self.canvas = tk.Canvas(self.root, width=canvas_width, height=400, bg='white',
                                highlightthickness=1, highlightbackground='#ccc')
        self.canvas.pack(padx=10, pady=5, fill='both', expand=True)

        # Ext¹ display
        ext_frame = tk.Frame(self.root, bg='#f0f0f0')
        ext_frame.pack(fill='x', padx=10)

        self.ext_label = tk.Label(ext_frame, text="", font=("Consolas", 9),
                                  bg='#f0f0f0', fg='#333', wraplength=1400, justify='left')
        self.ext_label.pack(side='left', pady=2)

        # Bottom: Betti numbers
        bottom = tk.Frame(self.root, bg='#e8e8e8', relief='sunken', bd=1)
        bottom.pack(fill='x', padx=10, pady=5)

        betti_text = self._format_betti()
        tk.Label(bottom, text=betti_text, font=("Consolas", 9),
                 bg='#e8e8e8', justify='left').pack(padx=5, pady=3)

        self.draw_current()

    def _format_betti(self):
        keys = sorted(self.betti.keys())
        if not keys:
            return "P_t = 0"
        max_k = keys[-1]
        is_pal = all(self.betti.get(k, 0) == self.betti.get(max_k - k, 0) for k in keys)
        chi = sum(self.betti.values())

        terms = []
        for k in keys:
            c = self.betti[k]
            if k == 0:
                terms.append(str(c))
            elif c == 1:
                terms.append(f"t^{k}")
            else:
                terms.append(f"{c}t^{k}")

        pal_str = "palindromic ✓" if is_pal else "NOT palindromic ✗"
        out = (f"P_t = {' + '.join(terms)}   |   "
               f"χ={chi}   |   {pal_str}   |   "
               f"{self.total_loci} loci   |   dim={self.exp_dim}")

        raw = getattr(self.betti, "raw", None)
        if raw and raw != dict(self.betti):
            rk = sorted(raw)
            rterms = [str(raw[k]) if k == 0 else
                      (f"t^{k}" if raw[k] == 1 else f"{raw[k]}t^{k}") for k in rk]
            out += (f"\n(old per-stratum rule, over-counts: "
                    f"{' + '.join(rterms)}   χ={sum(raw.values())})")
        return out

    def prev_config(self, event=None):
        entries = self.layers[self.current_layer]['entries']
        if entries:
            self.current_idx = (self.current_idx - 1) % len(entries)
            self.draw_current()

    def next_config(self, event=None):
        entries = self.layers[self.current_layer]['entries']
        if entries:
            self.current_idx = (self.current_idx + 1) % len(entries)
            self.draw_current()

    def prev_layer(self, event=None):
        self.current_layer = (self.current_layer - 1) % len(self.layers)
        self.current_idx = 0
        self.draw_current()

    def next_layer(self, event=None):
        self.current_layer = (self.current_layer + 1) % len(self.layers)
        self.current_idx = 0
        self.draw_current()

    def draw_current(self):
        layer = self.layers[self.current_layer]
        entries = layer['entries']

        if not entries:
            self.nav_label.config(text=f"Layer d={layer['d']}: no loci")
            self.info_label.config(text="")
            self.ext_label.config(text="")
            self.canvas.delete("all")
            return

        entry = entries[self.current_idx]
        d = layer['d']
        cfg = entry['config']
        ni, n0 = entry['n_i'], entry['n_zero']
        n_plus, n_minus = entry['n_plus'], entry['n_minus']

        # Nav label
        self.nav_label.config(
            text=f"d={d} (VB c₂={layer['c2_base']})  |  "
                 f"Locus {self.current_idx+1}/{len(entries)}")

        # Info
        locus = "pt" if n0 == 0 else (f"P¹" if n0 == 1 else f"(P¹)^{n0}")
        contrib = f"t^{2*ni}·(1+t²)^{n0}" if n0 > 0 else f"t^{2*ni}"

        info = (f"A={entry['A']}  Δ={entry['deltas']}  pat={entry['pattern']}   |   "
                f"n_i={ni}  n⁺={n_plus}  n⁻={n_minus}  n⁰={n0}   |   "
                f"locus: {locus}   |   contrib: {contrib}")
        if d > 0:
            info += f"   |   partition={cfg['partition']}  n_free={cfg['n_free']}"
        self.info_label.config(text=info)

        # Ext¹ weights
        ext1 = entry['ext1_weights']
        if ext1:
            terms = []
            for (e1, e2), coeff in sorted(ext1.items()):
                if coeff == 0:
                    continue
                # Build monomial string
                parts = []
                if e1 == 1:
                    parts.append("t₁")
                elif e1 == -1:
                    parts.append("t₁⁻¹")
                elif e1 != 0:
                    parts.append(f"t₁^{e1}")
                if e2 == 1:
                    parts.append("t₂")
                elif e2 == -1:
                    parts.append("t₂⁻¹")
                elif e2 != 0:
                    parts.append(f"t₂^{e2}")
                if not parts:
                    # zero weight (e1=e2=0): the term is just the coefficient,
                    # never concatenate it with the "1" placeholder (that
                    # produced "21" instead of "2" for a multiplicity-2 term)
                    terms.append(str(coeff))
                elif coeff == 1:
                    terms.append("·".join(parts))
                elif coeff == -1:
                    terms.append(f"-{'·'.join(parts)}")
                else:
                    terms.append(f"{coeff}·{'·'.join(parts)}")
            poly_str = " + ".join(terms).replace(" + -", " - ")
            self.ext_label.config(text=f"Ext¹ = {poly_str}")
        else:
            self.ext_label.config(text="Ext¹ = 0")

        # Draw tables
        self.canvas.delete("all")
        self._draw_tables(entry)

    def _draw_tables(self, entry):
        base_E = entry['base_E']
        positions = entry['config']['positions']

        cell_size = 28
        x_offset = 20
        y_start = 25
        nc = len(base_E)

        for ci in range(nc):
            E_int = base_E[ci]
            sing_positions = list(positions.get(ci, ()))
            sing_counts = Counter(sing_positions)

            # Display range — only show cells with value > 0
            nonzero = [(i, j) for (i, j), v in E_int.items() if v > 0]
            if not nonzero:
                # Draw empty cone label and skip
                self.canvas.create_text(x_offset + 30, y_start,
                                        text=f"σ{ci}", font=("Consolas", 9, "bold"))
                x_offset += 80
                continue

            i_min = min(i for i, j in nonzero)
            i_max = max(i for i, j in nonzero)
            j_min = min(j for i, j in nonzero)
            j_max = max(j for i, j in nonzero)

            cols = j_max - j_min + 1
            rows = i_max - i_min + 1

            # Cone title
            r1, r2 = ci, (ci + 1) % self.e
            cx = x_offset + cols * cell_size // 2
            self.canvas.create_text(cx, y_start - 10,
                                    text=f"σ{ci} ({r1},{r2})",
                                    font=("Consolas", 9, "bold"))

            # Column headers
            for j in range(j_min, j_max + 1):
                x = x_offset + (j - j_min) * cell_size + cell_size // 2
                self.canvas.create_text(x, y_start + 2, text=str(j),
                                        font=("Consolas", 7), fill='#666')

            # Cells
            for i in range(i_min, i_max + 1):
                y = y_start + 12 + (i - i_min) * cell_size
                # Row header
                self.canvas.create_text(x_offset - 10, y + cell_size // 2,
                                        text=str(i), font=("Consolas", 7), fill='#666')

                for j in range(j_min, j_max + 1):
                    x = x_offset + (j - j_min) * cell_size
                    val = E_int.get((i, j), 0)
                    sc = sing_counts.get((i, j), 0)
                    new_val = val - sc

                    # Background color
                    if sc > 0:
                        bg = '#ffe0e0' if new_val < val else '#cce5ff'
                    elif val == 2:
                        bg = '#e8f4e8'
                    elif val == 1:
                        bg = '#fff8dc'
                    else:
                        bg = '#f8f8f8'

                    self.canvas.create_rectangle(x, y, x + cell_size, y + cell_size,
                                                fill=bg, outline='#ccc')

                    if sc > 0:
                        self.canvas.create_text(x + cell_size//2, y + cell_size//2 - 5,
                                                text=str(val), font=("Consolas", 7), fill='#999')
                        self.canvas.create_text(x + cell_size//2, y + cell_size//2 + 5,
                                                text=f"→{new_val}", font=("Consolas", 8, "bold"),
                                                fill='red')
                    else:
                        color = 'black' if val > 0 else '#ddd'
                        self.canvas.create_text(x + cell_size//2, y + cell_size//2,
                                                text=str(val), font=("Consolas", 9), fill=color)

            x_offset += cols * cell_size + 40

    def run(self):
        self.root.mainloop()


def main():
    # Custom argv pre-processing: convert "--c1 -X,Y" to "--c1=-X,Y"
    # so argparse doesn't interpret -X as a flag
    argv = sys.argv[1:]
    fixed_argv = []
    i = 0
    while i < len(argv):
        if argv[i] in ('--c1', '--H') and i + 1 < len(argv):
            fixed_argv.append(f"{argv[i]}={argv[i+1]}")
            i += 2
        else:
            fixed_argv.append(argv[i])
            i += 1

    parser = argparse.ArgumentParser(description="General moduli viewer for toric surfaces")
    parser.add_argument("--preset", choices=list(PRESETS.keys()), help="Use a preset surface")
    parser.add_argument("--rays", help='Rays, e.g. "(1,0),(0,1),(-1,0),(0,-1)"')
    parser.add_argument("--H", help="Ample class in Pic basis, comma-separated")
    parser.add_argument("--c1", help='c1 in Pic basis, comma-separated')
    parser.add_argument("--c2", type=int, help="Target c2")
    parser.add_argument("--max-delta", type=int, default=10)
    args = parser.parse_args(fixed_argv)

    if args.preset:
        p = PRESETS[args.preset]
        rays = p["rays"]
        H = p["H"]
        c1 = p["c1"]
        c2 = args.c2 if args.c2 is not None else p["c2"]
    elif args.rays:
        rays = [(int(x), int(y)) for x, y in re.findall(r'\((-?\d+),\s*(-?\d+)\)', args.rays)]
        H = [int(x) for x in args.H.split(',')]
        c1 = [int(x) for x in args.c1.split(',')]
        c2 = args.c2
    else:
        parser.error("Provide --preset or --rays/--H/--c1/--c2")
        return

    print(f"Surface: {len(rays)} rays")
    print(f"  Rays: {rays}")
    print(f"  H={H}, c1={c1}, c2={c2}")
    print(f"  max_delta={args.max_delta}")
    print()

    t0 = time.time()
    layers, betti, exp_dim, total_loci = precompute_all_loci(
        rays, H, c1, c2, max_delta=args.max_delta)
    print(f"\nTotal: {total_loci} loci in {time.time()-t0:.1f}s")
    print(f"Betti: {betti}")
    print()

    viewer = GeneralModuliViewer(rays, H, c1, c2, layers, betti, exp_dim, total_loci)
    viewer.run()


if __name__ == "__main__":
    main()

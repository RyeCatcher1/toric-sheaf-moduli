"""
Unified GUI viewer for M(D) moduli spaces.

Displays all fixed loci organized by singularity depth d.
For each locus shows:
  - E-intersection tables (3 cones) with singularity marks
  - Source bundle, partition, Ext¹ weights
  - Locus classification and n₀ validation
  - Contribution to Poincaré polynomial

Controls:
  Left/Right: flip through sheaves within current layer
  Up/Down: change layer (singularity depth d)
  Q: quit
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import tkinter as tk
from tkinter import ttk
from collections import Counter
from math import comb

from toric_stability import KlyachkoFiltration, KlyachkoBundle, fan_P2
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1, classify_weights,
    compute_ext1_fast, classify_weights_fast,
)
from singularity_enum import enumerate_all_d_configs

ACTION = np.array([[1, 0, 0], [0, 1, 0]])
RAY_NAMES = {0: "α", 1: "β", 2: "γ"}
CONE_NAMES = {0: "(α,β)", 1: "(β,γ)", 2: "(γ,α)"}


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


def get_vb_data(D):
    """Get VB triples for M(D)."""
    if D == 3:
        return [('T_P²(-2)', bundle_M3())]
    abcs_map = {
        7: [(2,2,1),(2,1,2),(1,2,2)],
        11: [(3,3,1),(3,1,3),(1,3,3)],
        15: [(4,4,1),(4,1,4),(1,4,4),(2,2,3),(2,3,2),(3,2,2)],
        19: [(5,5,1),(5,1,5),(1,5,5)],
        23: [(6,6,1),(6,1,6),(1,6,6),(2,3,4),(2,4,3),(3,2,4),(3,4,2),(4,2,3),(4,3,2)],
    }
    abcs = abcs_map.get(D, [])
    return [(f"E{abc}", bundle_from_L(*abc)) for abc in abcs]


def compute_locus_data(bundle, config, weights, padding=6):
    """Compute full Ext¹ data for a config."""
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
        return {
            'n_i': wc['n_i'], 'n_plus': wc['positive'],
            'n_minus': wc['negative'], 'n_zero': wc['zero'],
            'dim_ext1': wc['positive'] + wc['negative'] + wc['zero'],
        }
    return {'n_i': 0, 'n_plus': 0, 'n_minus': 0, 'n_zero': 0, 'dim_ext1': 0}


def precompute_moduli(D):
    """Precompute all layers for M(D). Returns list of layer dicts."""
    fan = fan_P2()
    weights = compute_weights_from_action(fan, ACTION)
    max_d = D // 4
    dim_C = D - 3

    layers = []
    total_loci = 0

    for d in range(max_d + 1):
        D_base = D - 4 * d
        print(f"  Computing d={d} (from M({D_base}))...", end=" ", flush=True)
        t0 = time.time()

        vbs = get_vb_data(D_base)
        layer_entries = []

        for vb_name, bundle in vbs:
            if d == 0:
                # VB itself, no singularities
                cfg = {'positions': {}, 'n_free': 0, 'partition': (0,0,0)}
                ext_data = compute_locus_data(bundle, cfg, weights)
                base_E = {ci: compute_E_intersection(bundle, ci, padding=6)
                          for ci in range(3)}
                layer_entries.append({
                    'bundle_name': vb_name,
                    'bundle': bundle,
                    'config': cfg,
                    'base_E': base_E,
                    'ext': ext_data,
                })
            else:
                configs = enumerate_all_d_configs(bundle, d)
                base_E = {ci: compute_E_intersection(bundle, ci, padding=max(d+2, 6))
                          for ci in range(3)}
                for cfg in configs:
                    ext_data = compute_locus_data(bundle, cfg, weights, padding=max(d+2, 6))
                    layer_entries.append({
                        'bundle_name': vb_name,
                        'bundle': bundle,
                        'config': cfg,
                        'base_E': base_E,
                        'ext': ext_data,
                    })

        elapsed = time.time() - t0
        total_loci += len(layer_entries)
        print(f"{len(layer_entries)} loci ({elapsed:.1f}s)")

        layers.append({
            'd': d,
            'D_base': D_base,
            'entries': layer_entries,
        })

    # Compute Betti numbers
    poincare = {}
    for layer in layers:
        for entry in layer['entries']:
            n_i = entry['ext']['n_i']
            n0 = entry['ext']['n_zero']
            for k in range(n0 + 1):
                deg = 2 * n_i + 2 * k
                poincare[deg] = poincare.get(deg, 0) + comb(n0, k)

    betti = {k: v for k, v in sorted(poincare.items()) if v > 0}

    return layers, betti, dim_C, total_loci


class ModuliViewer:
    def __init__(self, D, layers, betti, dim_C, total_loci):
        self.D = D
        self.layers = layers
        self.betti = betti
        self.dim_C = dim_C
        self.total_loci = total_loci
        self.current_layer = 0
        self.current_idx = 0

        self.root = tk.Tk()
        self.root.title(f"M({D}) — Moduli of toric sheaves on P²")
        self.root.configure(bg='#f0f0f0')

        # Key bindings
        self.root.bind('<Left>', self.prev_config)
        self.root.bind('<Right>', self.next_config)
        self.root.bind('<Up>', self.prev_layer)
        self.root.bind('<Down>', self.next_layer)
        self.root.bind('<q>', lambda e: self.root.quit())

        # Top frame: navigation + info
        top = tk.Frame(self.root, bg='#f0f0f0')
        top.pack(fill='x', padx=10, pady=5)

        self.nav_label = tk.Label(top, text="", font=("Consolas", 12, "bold"),
                                  bg='#f0f0f0')
        self.nav_label.pack(side='left')

        self.help_label = tk.Label(top, text="←→: sheaves  ↑↓: layer  Q: quit",
                                   font=("Consolas", 9), fg='gray', bg='#f0f0f0')
        self.help_label.pack(side='right')

        # Info frame
        info_frame = tk.Frame(self.root, bg='#f0f0f0')
        info_frame.pack(fill='x', padx=10)

        self.info_label = tk.Label(info_frame, text="", font=("Consolas", 10),
                                   bg='#f0f0f0', justify='left')
        self.info_label.pack(side='left')

        self.validation_label = tk.Label(info_frame, text="", font=("Consolas", 10, "bold"),
                                         bg='#f0f0f0')
        self.validation_label.pack(side='right')

        # Canvas for E-intersection tables
        self.canvas = tk.Canvas(self.root, width=1400, height=500, bg='white',
                               highlightthickness=1, highlightbackground='#ccc')
        self.canvas.pack(padx=10, pady=5)

        # Ext¹ frame: button + display
        ext1_frame = tk.Frame(self.root, bg='#f0f0f0')
        ext1_frame.pack(fill='x', padx=10)

        self.ext1_button = tk.Button(ext1_frame, text="Compute Ext¹ polynomial",
                                     font=("Consolas", 9), command=self._compute_ext1)
        self.ext1_button.pack(side='left', pady=2)

        self.ext1_label = tk.Label(ext1_frame, text="", font=("Consolas", 9),
                                   bg='#f0f0f0', fg='#333', wraplength=1300, justify='left')
        self.ext1_label.pack(side='left', padx=10)

        # Bottom frame: Betti numbers
        bottom = tk.Frame(self.root, bg='#e8e8e8', relief='sunken', bd=1)
        bottom.pack(fill='x', padx=10, pady=5)

        betti_text = self._format_betti()
        self.betti_label = tk.Label(bottom, text=betti_text, font=("Consolas", 9),
                                    bg='#e8e8e8', justify='left')
        self.betti_label.pack(padx=5, pady=3)

        self.draw_current()
        self.root.mainloop()

    def _format_betti(self):
        keys = sorted(self.betti.keys())
        max_k = keys[-1] if keys else 0
        is_pal = all(self.betti.get(k, 0) == self.betti.get(max_k - k, 0) for k in keys)

        terms = []
        for k in keys:
            c = self.betti[k]
            if k == 0:
                terms.append("1" if c == 1 else str(c))
            elif c == 1:
                terms.append(f"t^{k}")
            else:
                terms.append(f"{c}t^{k}")

        chi = sum(self.betti.values())
        pal_str = "✓ palindromic" if is_pal else "✗ NOT palindromic"
        return (f"P_t(M({self.D})) = {' + '.join(terms)}\n"
                f"χ = {chi}   |   {pal_str}   |   {self.total_loci} fixed loci   |   dim_C = {self.dim_C}")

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
            return

        # Clear previous Ext¹ polynomial display
        self.ext1_label.config(text="")

        entry = entries[self.current_idx]
        cfg = entry['config']
        ext = entry['ext']
        n_free = cfg['n_free']
        n0 = ext['n_zero']
        n_i = ext['n_i']

        # Navigation label
        d = layer['d']
        D_base = layer['D_base']
        self.nav_label.config(
            text=f"d={d} (from M({D_base}))  |  "
                 f"Sheaf {self.current_idx+1}/{len(entries)}  |  "
                 f"Bundle: {entry['bundle_name']}")

        # Info label
        partition = cfg['partition']
        # Locus classification
        if n0 == 0:
            locus = "point"
        elif n0 == 1:
            locus = "P¹"
        else:
            locus = f"(P¹)^{n0}"

        # Contribution
        if n0 == 0:
            contrib = f"t^{2*n_i}"
        elif n0 == 1:
            contrib = f"t^{2*n_i} + t^{2*n_i+2}"
        else:
            contrib = f"t^{2*n_i}·(1+t²)^{n0}"

        info = (f"partition: {partition}   |   "
                f"n_i={n_i}  n⁺={ext['n_plus']}  n⁻={ext['n_minus']}  n⁰={n0}   |   "
                f"dim Ext¹={ext['dim_ext1']}   |   "
                f"locus: {locus}   |   "
                f"P_t contrib: {contrib}")
        self.info_label.config(text=info)

        # Validation
        if n0 == n_free:
            self.validation_label.config(text="n₀ ✓", fg='green')
        else:
            self.validation_label.config(
                text=f"n₀ MISMATCH: line_check={n_free}, Ext¹={n0}", fg='red')

        # Draw E-intersection tables
        self.canvas.delete("all")
        self._draw_tables(entry)

    def _compute_ext1(self):
        """Recompute and display the full Ext¹ Laurent polynomial for current sheaf."""
        layer = self.layers[self.current_layer]
        entries = layer['entries']
        if not entries:
            return
        entry = entries[self.current_idx]
        d = layer['d']

        # Reconstruct bundle
        bundle_name = entry['bundle_name']
        if bundle_name.startswith('E('):
            abc = tuple(int(x) for x in bundle_name[2:-1].split(', '))
            bundle = bundle_from_L(*abc)
        elif bundle_name.startswith('E'):
            abc = tuple(int(x) for x in bundle_name[1:].strip('()').split(', '))
            bundle = bundle_from_L(*abc)
        else:
            bundle = bundle_M3()

        # Rebuild config
        cfg = entry['config']
        padding = max(d + 2, 6)

        base_E = {ci: compute_E_intersection(bundle, ci, padding=padding) for ci in range(3)}
        E_mod = {}
        for ci in range(3):
            em = dict(base_E[ci])
            if ci in cfg['positions']:
                for pt in cfg['positions'][ci]:
                    em[pt] = em.get(pt, 0) - 1
            E_mod[ci] = em
        m_d = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(3)}

        fan = fan_P2()
        weights = compute_weights_from_action(fan, np.array([[1, 0, 0], [0, 1, 0]]))
        ext1_poly = compute_ext1_fast(bundle, weights, m_dicts=m_d)

        if not ext1_poly:
            self.ext1_label.config(text="Ext¹ = 0")
            return

        # Format as Laurent polynomial
        terms = []
        for (e1, e2), coeff in sorted(ext1_poly.items()):
            if coeff == 0:
                continue
            parts = []
            if e1 != 0:
                parts.append(f"t₁^{e1}" if abs(e1) > 1 else ("t₁" if e1 == 1 else "t₁⁻¹"))
            if e2 != 0:
                parts.append(f"t₂^{e2}" if abs(e2) > 1 else ("t₂" if e2 == 1 else "t₂⁻¹"))
            mono = "·".join(parts) if parts else "1"
            if coeff == 1:
                terms.append(mono)
            elif coeff == -1:
                terms.append(f"-{mono}")
            else:
                terms.append(f"{coeff}·{mono}")

        poly_str = " + ".join(terms).replace(" + -", " - ")
        self.ext1_label.config(text=f"Ext¹ = {poly_str}")

    def _draw_tables(self, entry):
        cfg = entry['config']
        base_E = entry['base_E']
        positions = cfg['positions']

        cell_size = 32
        x_offset = 20
        y_start = 30

        for ci in range(3):
            E_int = base_E[ci]
            sing_positions = list(positions.get(ci, ()))
            sing_counts = Counter(sing_positions)

            # Determine display range (only cells with value > 0)
            nonzero = [(i, j) for (i, j), v in E_int.items() if v > 0]
            if not nonzero:
                continue
            i_min = min(i for i, j in nonzero)
            i_max = max(i for i, j in nonzero)
            j_min = min(j for i, j in nonzero)
            j_max = max(j for i, j in nonzero)

            # Cone title
            cx = x_offset + (j_max - j_min + 1) * cell_size // 2
            self.canvas.create_text(cx, y_start - 15,
                                    text=CONE_NAMES[ci], font=("Consolas", 10, "bold"))

            # Column headers
            for j in range(j_min, j_max + 1):
                x = x_offset + (j - j_min) * cell_size + cell_size // 2
                self.canvas.create_text(x, y_start, text=str(j),
                                       font=("Consolas", 8), fill='#666')

            # Row headers and cells
            for i in range(i_min, i_max + 1):
                y = y_start + 10 + (i - i_min) * cell_size
                self.canvas.create_text(x_offset - 12, y + cell_size // 2,
                                       text=str(i), font=("Consolas", 8), fill='#666')

                for j in range(j_min, j_max + 1):
                    x = x_offset + (j - j_min) * cell_size
                    val = E_int.get((i, j), 0)
                    sc = sing_counts.get((i, j), 0)
                    new_val = val - sc

                    # Background
                    if sc > 0 and new_val == 1:
                        # 2→1: might be P¹ (blue) or forced (orange)
                        bg = '#cce5ff'  # light blue
                    elif sc > 0:
                        bg = '#ffe0e0'  # light red
                    elif val == 2:
                        bg = '#e8f4e8'
                    elif val == 1:
                        bg = '#fff8dc'
                    else:
                        bg = '#f5f5f5'

                    self.canvas.create_rectangle(x, y, x + cell_size, y + cell_size,
                                               fill=bg, outline='#bbb')

                    # Display: original → new
                    if sc > 0:
                        # Show the reduction
                        self.canvas.create_text(x + cell_size//2, y + cell_size//2 - 6,
                                              text=str(val), font=("Consolas", 8),
                                              fill='#999')
                        self.canvas.create_text(x + cell_size//2, y + cell_size//2 + 6,
                                              text=f"→{new_val}", font=("Consolas", 9, "bold"),
                                              fill='red')
                    else:
                        self.canvas.create_text(x + cell_size//2, y + cell_size//2,
                                              text=str(val), font=("Consolas", 10),
                                              fill='black' if val > 0 else '#ccc')

            # Move to next cone
            x_offset += (j_max - j_min + 2) * cell_size + 50


def load_from_json(D):
    """Load precomputed data from JSON file.
    
    Recomputes base_E tables on the fly (fast) since they're not stored.
    """
    import json
    json_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"moduli_M{D}.json")
    if not os.path.exists(json_path):
        return None

    print(f"Loading precomputed data from {json_path}...")
    with open(json_path, 'r') as f:
        data = json.load(f)

    dim_C = data['dim_C']
    total_loci = data['total_loci']

    # Precompute base_E for each bundle we'll need
    base_E_cache = {}  # (bundle_name, d) -> {ci: E_int}

    def get_base_E_for(bundle_name, d):
        key = (bundle_name, d)
        if key not in base_E_cache:
            padding = max(d + 2, 6)
            # Reconstruct bundle from name
            if bundle_name.startswith('E('):
                abc = tuple(int(x) for x in bundle_name[2:-1].split(', '))
                bundle = bundle_from_L(*abc)
            elif bundle_name.startswith('E'):
                # E(a, b, c) format
                abc = tuple(int(x) for x in bundle_name[1:].strip('()').split(', '))
                bundle = bundle_from_L(*abc)
            else:
                bundle = bundle_M3()
            base_E_cache[key] = {ci: compute_E_intersection(bundle, ci, padding=padding)
                                 for ci in range(3)}
        return base_E_cache[key]

    layers = []
    for layer_data in data['layers']:
        d = layer_data['d']
        entries = []
        for e in layer_data['entries']:
            # Reconstruct positions as {ci: tuple_of_tuples}
            positions = {}
            for ci_str, pts in e['positions'].items():
                ci = int(ci_str)
                positions[ci] = tuple(tuple(p) for p in pts)

            # Get or compute base_E
            if 'base_E' in e and e['base_E']:
                # Old format: base_E stored in entry
                base_E = {}
                for ci_str, e_dict in e['base_E'].items():
                    ci = int(ci_str)
                    base_E[ci] = {}
                    for key, val in e_dict.items():
                        i, j = key.split(',')
                        base_E[ci][(int(i), int(j))] = val
            else:
                # New format: recompute from bundle name
                base_E = get_base_E_for(e['bundle_name'], d)

            entries.append({
                'bundle_name': e['bundle_name'],
                'bundle': None,
                'config': {
                    'positions': positions,
                    'n_free': e['n_free'],
                    'partition': tuple(e['partition']),
                },
                'base_E': base_E,
                'ext': {
                    'n_i': e['n_i'],
                    'n_plus': e['n_plus'],
                    'n_minus': e['n_minus'],
                    'n_zero': e['n_zero'],
                    'dim_ext1': e['n_plus'] + e['n_minus'] + e['n_zero'],
                },
            })

        layers.append({
            'd': layer_data['d'],
            'D_base': layer_data['D_base'],
            'entries': entries,
        })

    # Compute Betti numbers
    poincare = {}
    for layer in layers:
        for entry in layer['entries']:
            n_i = entry['ext']['n_i']
            n0 = entry['ext']['n_zero']
            for k in range(n0 + 1):
                deg = 2 * n_i + 2 * k
                poincare[deg] = poincare.get(deg, 0) + comb(n0, k)

    betti = {k: v for k, v in sorted(poincare.items()) if v > 0}
    return layers, betti, dim_C, total_loci


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Unified M(D) moduli viewer")
    parser.add_argument('D', type=int, help='Discriminant (3, 7, 11, 15, 19, 23)')
    args = parser.parse_args()

    D = args.D
    print(f"M({D}): c₁=-H, c₂={(D+1)//4}, dim_C={D-3}")

    # Try loading from JSON first
    result = load_from_json(D)
    if result is not None:
        layers, betti, dim_C, total_loci = result
        print(f"Loaded {total_loci} loci from cache. Launching viewer...")
    else:
        print(f"No cache found. Precomputing all fixed loci...")
        t0 = time.time()
        layers, betti, dim_C, total_loci = precompute_moduli(D)
        print(f"Done in {time.time()-t0:.1f}s. Launching viewer...")

    ModuliViewer(D, layers, betti, dim_C, total_loci)


if __name__ == "__main__":
    main()

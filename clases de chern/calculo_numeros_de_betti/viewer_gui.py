"""
GUI viewer for singularity configurations.

Shows 3 cones side-by-side with E-intersection tables.
Red crosses mark singularized cells (reduced by 1).
Double-reduction cells show a red "X2".
Cells with P^1 (free line choice, 2->1) shown in blue.

Arrow keys: left/right to flip between configs.
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import tkinter as tk
from tkinter import font as tkfont
from collections import Counter
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2,
)
from betti_helpers import compute_E_intersection
from singularity_enum import (
    enumerate_all_d_configs, enumerate_same_cone_configs,
    check_line_inclusion, is_valid_staircase, get_line_at_cell,
)

RAY_NAMES = {0: "alpha", 1: "beta", 2: "gamma"}


def bundle_M3():
    fan = fan_P2()
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0., 1.]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 0.]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1., 1.]])}),
    })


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


class ConfigViewer:
    def __init__(self, bundle, configs, title="Singularity Viewer", D=None, d=None, r=2):
        self.bundle = bundle
        self.fan = bundle.fan
        self.configs = configs
        self.current_idx = 0
        self.padding = 6
        self.D = D
        self.d_sing = d
        self.r = r

        # Precompute base E-intersections
        self.base_E = {ci: compute_E_intersection(bundle, ci, padding=self.padding)
                       for ci in range(3)}

        # Precompute Ext1 data for each config
        from betti_helpers import (
            compute_weights_from_action, m_from_E_intersection,
            compute_ext1, classify_weights,
        )
        ACTION = np.array([[1, 0, 0], [0, 1, 0]])
        self.weights = compute_weights_from_action(self.fan, ACTION)

        print("Precomputing Ext1 for all configs...")
        self.ext1_data = []
        for i, cfg in enumerate(configs):
            E_mod = {}
            for ci in range(3):
                em = dict(self.base_E[ci])
                if ci in cfg['positions']:
                    for pt in cfg['positions'][ci]:
                        em[pt] = em.get(pt, 0) - 1
                E_mod[ci] = em
            m_d = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(3)}
            e, tv = compute_ext1(bundle, self.weights, m_dicts=m_d)
            if e != 0:
                wc = classify_weights(e, tv)
                self.ext1_data.append(wc)
            else:
                self.ext1_data.append({'positive': 0, 'negative': 0, 'zero': 0, 'n_i': 0})
            if (i + 1) % 20 == 0:
                print(f"  {i+1}/{len(configs)}")
        print("Done.")

        self.root = tk.Tk()
        self.root.title(title)
        self.root.bind('<Left>', self.prev_config)
        self.root.bind('<Right>', self.next_config)
        self.root.bind('<q>', lambda e: self.root.quit())

        self.label = tk.Label(self.root, text="", font=("Courier", 11))
        self.label.pack(pady=3)

        self.info_label = tk.Label(self.root, text="", font=("Courier", 10), fg="blue")
        self.info_label.pack(pady=2)

        self.canvas = tk.Canvas(self.root, width=1600, height=500, bg='white')
        self.canvas.pack(padx=10, pady=10)

        self.draw_current()
        self.root.mainloop()

    def prev_config(self, event=None):
        self.current_idx = (self.current_idx - 1) % len(self.configs)
        self.draw_current()

    def next_config(self, event=None):
        self.current_idx = (self.current_idx + 1) % len(self.configs)
        self.draw_current()

    def draw_current(self):
        cfg = self.configs[self.current_idx]
        positions = cfg['positions']
        n_free = cfg['n_free']
        partition = cfg['partition']
        ext1 = self.ext1_data[self.current_idx]

        n_i = ext1['n_i']
        n_plus = ext1['positive']
        n_minus = ext1['negative']
        n_zero = ext1['zero']
        dim_ext1 = n_plus + n_minus + n_zero

        header = (f"Config {self.current_idx+1}/{len(self.configs)}  "
                  f"partition={partition}  n_free(line_check)={n_free}  "
                  f"[Left/Right, Q=quit]")
        self.label.config(text=header)

        info_parts = []
        if self.D is not None:
            info_parts.append(f"D={self.D}")
        if self.d_sing is not None:
            info_parts.append(f"d={self.d_sing}")
        info_parts.append(f"r={self.r}")
        info_parts.append(f"dim Ext1={dim_ext1}")
        info_parts.append(f"n_i={n_i}")
        info_parts.append(f"n+={n_plus} n-={n_minus} n0={n_zero}")
        if n_free > 0 and n_zero == 0:
            info_parts.append("!! P^1 MISMATCH !!")
        elif n_free > 0:
            info_parts.append(f"P^1 (n0={n_zero})")
        self.info_label.config(text="  |  ".join(info_parts))

        self.canvas.delete("all")

        cell_size = 35
        x_offset = 30

        for ci in range(3):
            r1, r2 = self.fan.cones[ci]
            E_int = self.base_E[ci]

            # Get singularity positions for this cone
            sing_positions = list(positions.get(ci, ()))
            sing_counts = Counter(sing_positions)

            # Determine axis range (only show interesting part)
            nonzero = [(i, j) for (i, j), v in E_int.items() if v > 0]
            if not nonzero:
                continue
            i_min = min(i for i, j in nonzero) - 1
            i_max = max(i for i, j in nonzero) + 1
            j_min = min(j for i, j in nonzero) - 1
            j_max = max(j for i, j in nonzero) + 1

            # Draw title
            cx = x_offset + (j_max - j_min + 1) * cell_size // 2
            self.canvas.create_text(cx, 15, text=f"({RAY_NAMES[r1]},{RAY_NAMES[r2]})",
                                    font=("Courier", 11, "bold"))

            # Draw grid
            for i in range(i_min, i_max + 1):
                for j in range(j_min, j_max + 1):
                    x = x_offset + (j - j_min) * cell_size
                    y = 35 + (i - i_min) * cell_size

                    val = E_int.get((i, j), 0)
                    sc = sing_counts.get((i, j), 0)

                    # Background color
                    if val == 2:
                        bg = '#e8f4e8'  # light green
                    elif val == 1:
                        bg = '#fff3cd'  # light yellow
                    else:
                        bg = '#f8f8f8'  # light gray

                    if sc > 0:
                        bg = '#ffe0e0'  # light red for singularized

                    self.canvas.create_rectangle(x, y, x + cell_size, y + cell_size,
                                                fill=bg, outline='gray')

                    # Value text
                    self.canvas.create_text(x + cell_size//2, y + cell_size//2,
                                          text=str(val), font=("Courier", 10),
                                          fill='black' if val > 0 else '#ccc')

                    # Red cross for singularity
                    if sc == 1:
                        self.canvas.create_line(x+4, y+4, x+cell_size-4, y+cell_size-4,
                                              fill='red', width=2)
                        self.canvas.create_line(x+cell_size-4, y+4, x+4, y+cell_size-4,
                                              fill='red', width=2)
                    elif sc == 2:
                        self.canvas.create_text(x + cell_size//2, y + cell_size//2 + 10,
                                              text="X2", font=("Courier", 8, "bold"),
                                              fill='red')

            # Axis labels
            for j in range(j_min, j_max + 1):
                x = x_offset + (j - j_min) * cell_size + cell_size//2
                self.canvas.create_text(x, 30, text=str(j), font=("Courier", 8), fill='blue')
            for i in range(i_min, i_max + 1):
                y = 35 + (i - i_min) * cell_size + cell_size//2
                self.canvas.create_text(x_offset - 12, y, text=str(i), font=("Courier", 8), fill='blue')

            x_offset += (j_max - j_min + 2) * cell_size + 40


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--bundle', default='M3', help='M3 or M7_abc (e.g. M7_221)')
    parser.add_argument('--d', type=int, default=3, help='singularity depth')
    parser.add_argument('--D', type=int, default=None, help='discriminant of target moduli')
    args = parser.parse_args()

    if args.bundle == 'M3':
        bundle = bundle_M3()
        title = f"T_P2(-2), d={args.d}"
        source_D = 3
    elif args.bundle.startswith('M7_'):
        abc = tuple(int(x) for x in args.bundle[3:])
        bundle = bundle_from_L(*abc)
        title = f"E{abc}, d={args.d}"
        source_D = 7
    elif args.bundle.startswith('M11_'):
        abc = tuple(int(x) for x in args.bundle[4:])
        bundle = bundle_from_L(*abc)
        title = f"E{abc}, d={args.d}"
        source_D = 11
    elif args.bundle.startswith('M15_'):
        abc = tuple(int(x) for x in args.bundle[4:])
        bundle = bundle_from_L(*abc)
        title = f"E{abc}, d={args.d}"
        source_D = 15
    else:
        print(f"Unknown bundle: {args.bundle}")
        return

    target_D = args.D if args.D else source_D + 4 * args.d

    configs = enumerate_all_d_configs(bundle, args.d)
    print(f"Loaded {len(configs)} configs for {title}")
    print(f"Target moduli: M({target_D}), source: M({source_D}), d={args.d}")

    # Filter to show BAD ones first if desired
    # Sort: mismatches first
    ConfigViewer(bundle, configs, title=title, D=target_D, d=args.d, r=2)


if __name__ == "__main__":
    main()

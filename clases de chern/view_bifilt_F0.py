"""
view_bifilt_F0.py — Visualize E^sigma(lam1, lam2) bifiltration tables
for stable bundles on F_0 using Tkinter with colored cells.

Similar style to moduli_viewer.py but for F_0 bundles in Kool convention.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
sys.path.insert(0, '.')
sys.path.insert(0, os.path.join('.', 'calculo_numeros_de_betti'))

import numpy as np
import tkinter as tk
from toric_stability import Fan, KlyachkoFiltration, KlyachkoBundle
from betti_helpers import compute_E_intersection, m_from_E_intersection
from betti_F0 import fan_F0, build_klyachko_bundle


def draw_bifiltration(canvas, E_int_kly, cone_idx, fan, bd, x_off, y_off):
    """Draw one cone's bifiltration table on the canvas."""
    r1, r2 = fan.cones[cone_idx]
    A1, A2 = bd["A"][r1], bd["A"][r2]
    d1, d2 = bd["deltas"][r1], bd["deltas"][r2]
    top1, top2 = A1 + d1, A2 + d2

    lam1_range = list(range(A1 - 2, top1 + 2))
    lam2_range = list(range(A2 - 2, top2 + 2))

    cell_size = 60
    pad = 5

    # Title
    canvas.create_text(
        x_off + len(lam2_range) * cell_size // 2,
        y_off - 20,
        text=f"Cone {cone_idx}: (ρ{r1}={fan.rays[r1]}, ρ{r2}={fan.rays[r2]})",
        font=("Consolas", 10, "bold"))

    # Column headers (lam2)
    for ci, l2 in enumerate(lam2_range):
        x = x_off + ci * cell_size + cell_size // 2
        canvas.create_text(x, y_off, text=f"λ₂={l2}", font=("Consolas", 8), fill='#555')

    # Row headers and cells
    for ri, l1 in enumerate(lam1_range):
        y = y_off + 15 + ri * cell_size
        canvas.create_text(x_off - 30, y + cell_size // 2, text=f"λ₁={l1}",
                          font=("Consolas", 8), fill='#555')

        for ci, l2 in enumerate(lam2_range):
            x = x_off + ci * cell_size
            # Kool(lam1,lam2) = Klyachko(-lam1, -lam2)
            val = E_int_kly.get((-l1, -l2), 0)

            # Color by value
            if val == 2:
                bg = '#b8e6b8'  # green = full rank
            elif val == 1:
                bg = '#ffffb0'  # yellow = dim 1
            else:
                bg = '#f0f0f0'  # grey = zero

            canvas.create_rectangle(x, y, x + cell_size, y + cell_size,
                                   fill=bg, outline='#999')
            canvas.create_text(x + cell_size // 2, y + cell_size // 2,
                             text=str(val), font=("Consolas", 18, "bold"),
                             fill='black' if val > 0 else '#ccc')

    # Show m values
    m_kly = m_from_E_intersection(E_int_kly)
    m_text = "m: " + ", ".join(f"({-i},{-j})→{v}" for (i,j),v in sorted(m_kly.items()) if v != 0)
    canvas.create_text(
        x_off + len(lam2_range) * cell_size // 2,
        y_off + 15 + len(lam1_range) * cell_size + 15,
        text=m_text, font=("Consolas", 9), fill='#333')

    return y_off + 15 + len(lam1_range) * cell_size + 40


def main():
    fan = fan_F0()
    
    bundles_data = [
        {"A": (0, 0, -1, -1), "deltas": (0, 1, 1, 1), "name": "Bundle 1 (c2=1)"},
        {"A": (0, 0, -1, -1), "deltas": (1, 1, 0, 1), "name": "Bundle 2 (c2=1)"},
        {"A": (0, 0, -2, -1), "deltas": (1, 1, 2, 1), "name": "Bundle 3 (c2=2, pat {0,1})",
         "pattern": (frozenset({0,1}), frozenset({2}), frozenset({3}))},
    ]

    root = tk.Tk()
    root.title("F₀ Bifiltration Viewer — c₁=E, c₂=1, H=E+F")
    root.geometry("1400x1000")

    # Notebook for each bundle
    from tkinter import ttk
    notebook = ttk.Notebook(root)
    notebook.pack(fill='both', expand=True)

    for bd in bundles_data:
        pat = bd.get("pattern", "all_distinct")
        bundle = build_klyachko_bundle(fan, bd["A"], bd["deltas"], pat)

        frame = ttk.Frame(notebook)
        notebook.add(frame, text=bd["name"])

        # Info label
        info = (f"{bd['name']}: A={bd['A']}, Δ={bd['deltas']}, all_distinct\n"
                f"Kool: ")
        for ray in range(4):
            A = bd["A"][ray]
            d = bd["deltas"][ray]
            if d == 0:
                info += f"  ρ{ray}: 0→C² at λ={A}"
            else:
                info += f"  ρ{ray}: 0→line at λ={A}, →C² at λ={A+d}"
            info += "  |  " if ray < 3 else ""

        tk.Label(frame, text=info, font=("Consolas", 9), justify='left',
                bg='#f8f8f8', relief='sunken', padx=5, pady=5).pack(fill='x', padx=5, pady=5)

        # Scrollable canvas
        canvas_frame = ttk.Frame(frame)
        canvas_frame.pack(fill='both', expand=True)
        
        canvas = tk.Canvas(canvas_frame, bg='white')
        scroll_y = ttk.Scrollbar(canvas_frame, orient='vertical', command=canvas.yview)
        scroll_x = ttk.Scrollbar(canvas_frame, orient='horizontal', command=canvas.xview)
        canvas.configure(yscrollcommand=scroll_y.set, xscrollcommand=scroll_x.set)
        
        scroll_y.pack(side='right', fill='y')
        scroll_x.pack(side='bottom', fill='x')
        canvas.pack(fill='both', expand=True)

        # Draw 4 cones in 2x2 grid
        positions = [(50, 40), (650, 40), (50, 500), (650, 500)]
        max_y = 0
        for ci in range(4):
            E_int = compute_E_intersection(bundle, ci, padding=4)
            x_off, y_off = positions[ci]
            end_y = draw_bifiltration(canvas, E_int, ci, fan, bd, x_off, y_off)
            max_y = max(max_y, end_y)
        
        canvas.configure(scrollregion=(0, 0, 1300, max_y + 50))
        
        # Mouse wheel scrolling
        def _on_mousewheel(event, c=canvas):
            c.yview_scroll(int(-1 * (event.delta / 120)), "units")
        canvas.bind_all("<MouseWheel>", _on_mousewheel)

    root.mainloop()


if __name__ == "__main__":
    main()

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
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys
import os, time, re, argparse
from math import comb
from fractions import Fraction
from itertools import product as iterproduct
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np

from betti_general import (
    build_fan_from_rays, build_bundle, search_stable,
    compute_ext1, compute_ext1_with_m, compute_dual_basis,
    enumerate_d_configs,
)
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast
# el calculo vive en loci_compute (sin tkinter); se re-exporta aqui para los
# imports viejos y para los pickles de _loci_cache
from loci_compute import PRESETS, precompute_all_loci, BettiResult  # noqa: F401

# tkinter se importa solo al abrir la ventana (GeneralModuliViewer)
tk = None
ttk = None


def _load_tk():
    global tk, ttk
    if tk is None:
        import tkinter as _tk
        from tkinter import ttk as _ttk
        tk, ttk = _tk, _ttk


class GeneralModuliViewer:
    """Tkinter viewer for fixed loci on any toric surface."""

    def __init__(self, rays, H, c1, c2, layers, betti, exp_dim, total_loci,
                 stop=None):
        _load_tk()
        self.rays = rays
        self.H = H
        self.c1 = c1
        self.c2 = c2
        self.layers = layers
        self.betti = betti
        self.exp_dim = exp_dim
        self.total_loci = total_loci
        self.stop = stop            # por que se detuvo la busqueda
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
        if self.stop is not None:
            from effective_bound import stop_line
            betti_text += "\n" + stop_line(self.stop, "en")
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


def _compute_with_splash(rays, H, c1, c2, max_delta, mode="fixed", md_max=14):
    """Calcula los loci ensenando una ventanita de "calculando...".

    Sin ella, con superficies grandes (dP5: ~30 s) no aparecia NADA en
    pantalla hasta terminar el calculo, y parecia que el visor no habia
    arrancado.  El calculo va en un hilo aparte y la ventanita solo lo
    sondea, asi que tkinter se toca unicamente desde el hilo principal.
    Si el calculo falla, su excepcion se relanza aqui, igual que antes.
    Si no se puede abrir ninguna ventana, se calcula directamente.
    """
    import threading
    box = {}

    def work():
        try:
            from loci_cache import get_loci_mode
            d = get_loci_mode(rays, H, c1, c2, mode, max_delta, md_max)
            box["res"] = (d["layers"], d["betti"], d["exp_dim"], d["total"],
                          d["stop"])
        except BaseException as e:              # se relanza abajo
            box["err"] = e

    _load_tk()
    try:
        splash = tk.Tk()
    except tk.TclError:                         # sin pantalla
        work()
    else:
        splash.title("Visor de moduli — calculando…")
        splash.resizable(False, False)
        frm = ttk.Frame(splash, padding=18)
        frm.pack()
        ttk.Label(frm, justify="left",
                  text=(f"Calculando los loci fijos de M(2, c₁={c1}, "
                        f"c₂={c2})\nsobre una superficie de {len(rays)} "
                        f"rayos.")).pack(anchor="w")
        ttk.Label(frm, foreground="gray",
                  text="La ventana del visor se abrirá sola al terminar."
                  ).pack(anchor="w", pady=(6, 10))
        bar = ttk.Progressbar(frm, mode="indeterminate", length=340)
        bar.pack(fill="x")
        bar.start(12)
        clock = ttk.Label(frm, text="0 s")
        clock.pack(anchor="e", pady=(6, 0))
        t0 = time.time()
        cancelled = []

        def on_close():
            cancelled.append(True)
            splash.destroy()

        def poll():
            if th.is_alive():
                clock.config(text=f"{time.time() - t0:.0f} s")
                splash.after(200, poll)
            else:
                bar.stop()
                splash.destroy()

        splash.protocol("WM_DELETE_WINDOW", on_close)
        th = threading.Thread(target=work, daemon=True)
        th.start()
        splash.after(200, poll)
        splash.mainloop()
        if cancelled:
            print("Cancelado: se cerró la ventana antes de terminar el cálculo.")
            sys.exit(0)
        th.join()
    if "err" in box:
        raise box["err"]
    return box["res"]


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
    from effective_bound import add_mode_args, resolve_mode, stop_line
    add_mode_args(parser)
    args = parser.parse_args(fixed_argv)
    mode, md = resolve_mode(args)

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
    print(f"  modo de búsqueda: {mode}")
    print()

    t0 = time.time()
    print("Calculando los loci (con superficies grandes puede tardar)...")
    layers, betti, exp_dim, total_loci, stop = _compute_with_splash(
        rays, H, c1, c2, md, mode, args.md_max)
    print(f"\nTotal: {total_loci} loci in {time.time()-t0:.1f}s")
    print(f"Betti: {betti}")
    print(stop_line(stop))
    print()

    viewer = GeneralModuliViewer(rays, H, c1, c2, layers, betti, exp_dim, total_loci,
                                 stop=stop)
    viewer.run()


if __name__ == "__main__":
    main()

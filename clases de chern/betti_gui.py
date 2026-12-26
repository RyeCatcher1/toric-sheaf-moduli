"""
betti_gui.py — Tkinter GUI for computing Betti numbers on any smooth toric surface.

Wraps betti_general.py with:
- Preset surfaces (P², F₀, F₁, dP₇, dP₆, dP₅)
- Custom ray input
- Ample H and c₁ input in Pic basis
- Displays results (Poincaré polynomial, chi, palindrome check)
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import tkinter as tk
from tkinter import ttk, messagebox
import threading
import sys
import os
import io
import re
import time

from mode_selector import ModeSelector

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# --- Surface presets ---
# Each: (name, rays, H in Pic basis, default c1 in Pic basis, description)
# Pic basis = {D3, ..., De} for e rays

PRESETS = {
    "P²": {
        "rays": [(1, 0), (0, 1), (-1, -1)],
        "H": [1],
        "c1": [1],
        "desc": "3 rays, Pic=Z·H, H²=1",
    },
    "F₀ = P¹×P¹": {
        "rays": [(1, 0), (0, 1), (-1, 0), (0, -1)],
        "H": [1, 1],
        "c1": [1, 0],
        "desc": "4 rays, Pic=Z²(E,F), H=E+F",
    },
    "F₁ (dP₈)": {
        "rays": [(1, 0), (0, 1), (-1, 1), (0, -1)],
        "H": [1, 2],
        "c1": [0, 1],
        "desc": "4 rays, Pic=Z²(D3,D4), -K=2D3+3D4",
    },
    "dP₇ (5 rays)": {
        "rays": [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
        "H": [2, 3, 2],
        "c1": [0, 1, 0],
        "desc": "5 rays, Pic=Z³(D3,D4,D5), H=-K=2D3+3D4+2D5",
    },
    "dP₆ (6 rays)": {
        "rays": [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
        "H": [1, 2, 2, 1],
        "c1": [0, 1, 0, 0],
        "desc": "6 rays, Pic=Z⁴, H=-K=[1,2,2,1], H²=6",
    },
    "dP₅ (7 rays)": {
        "rays": [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)],
        "H": [2, 3, 5, 3, 2],
        "c1": [0, 0, 1, 0, 0],
        "desc": "7 rays, Pic=Z⁵, -K=[1,2,3,2,1], H=[2,3,5,3,2] ample, H²=15",
    },
}


class BettiGUI:
    def __init__(self):
        self.root = tk.Tk()
        self.root.title("Betti Numbers — Toric Moduli M(r=2)")
        self.root.geometry("950x700")
        self._running = False
        self._build_ui()

    def _build_ui(self):
        # --- Top: preset selector ---
        top_frame = ttk.Frame(self.root, padding=5)
        top_frame.pack(fill='x', padx=10, pady=(5, 0))

        ttk.Label(top_frame, text="Surface:").pack(side='left')
        self.preset_var = tk.StringVar(value="dP₅ (7 rays)")
        preset_combo = ttk.Combobox(top_frame, textvariable=self.preset_var,
                                    values=list(PRESETS.keys()), state='readonly', width=20)
        preset_combo.pack(side='left', padx=5)
        preset_combo.bind("<<ComboboxSelected>>", self._on_preset)
        ttk.Button(top_frame, text="Load Preset", command=self._on_preset).pack(side='left', padx=5)

        self.desc_var = tk.StringVar()
        ttk.Label(top_frame, textvariable=self.desc_var, foreground="gray").pack(side='left', padx=10)

        # --- Input frame ---
        input_frame = ttk.LabelFrame(self.root, text="Parameters", padding=10)
        input_frame.pack(fill='x', padx=10, pady=5)

        row = 0
        ttk.Label(input_frame, text="Rays (counterclockwise):").grid(row=row, column=0, sticky='e', padx=5)
        self.rays_var = tk.StringVar()
        ttk.Entry(input_frame, textvariable=self.rays_var, width=60).grid(
            row=row, column=1, columnspan=5, sticky='w')
        row += 1

        ttk.Label(input_frame, text="H (Pic basis D3,...,De):").grid(row=row, column=0, sticky='e', padx=5)
        self.H_var = tk.StringVar()
        ttk.Entry(input_frame, textvariable=self.H_var, width=30).grid(row=row, column=1, sticky='w')

        ttk.Label(input_frame, text="c₁ (Pic basis):").grid(row=row, column=2, sticky='e', padx=(20, 5))
        self.c1_var = tk.StringVar()
        ttk.Entry(input_frame, textvariable=self.c1_var, width=30).grid(row=row, column=3, sticky='w')
        row += 1

        ttk.Label(input_frame, text="c₂:").grid(row=row, column=0, sticky='e', padx=5)
        self.c2_var = tk.StringVar(value="1")
        ttk.Entry(input_frame, textvariable=self.c2_var, width=5).grid(row=row, column=1, sticky='w')

        ttk.Label(input_frame, text="Stop search at:").grid(row=row, column=2, sticky='e', padx=(20, 5))
        self.mode_sel = ModeSelector(input_frame, lang="en")
        self.mode_sel.grid(row=row, column=3, columnspan=3, sticky='w')
        row += 1

        # Info line
        self.info_var = tk.StringVar()
        ttk.Label(input_frame, textvariable=self.info_var, font=("Consolas", 9),
                  foreground="blue").grid(row=row, column=0, columnspan=6, sticky='w', pady=5)
        row += 1

        # Buttons
        btn_frame = ttk.Frame(input_frame)
        btn_frame.grid(row=row, column=0, columnspan=6, pady=5)
        ttk.Button(btn_frame, text="Check", command=self._check).pack(side='left', padx=5)
        self.run_btn = ttk.Button(btn_frame, text="Compute Betti", command=self._run)
        self.run_btn.pack(side='left', padx=5)
        ttk.Button(btn_frame, text="Clear", command=self._clear).pack(side='left', padx=5)

        # --- Results ---
        results_frame = ttk.LabelFrame(self.root, text="Output", padding=5)
        results_frame.pack(fill='both', expand=True, padx=10, pady=5)

        self.results_text = tk.Text(results_frame, font=("Consolas", 10),
                                    state='disabled', wrap='none')
        sy = ttk.Scrollbar(results_frame, orient='vertical', command=self.results_text.yview)
        sx = ttk.Scrollbar(results_frame, orient='horizontal', command=self.results_text.xview)
        self.results_text.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        sy.pack(side='right', fill='y')
        sx.pack(side='bottom', fill='x')
        self.results_text.pack(fill='both', expand=True)

        # Load default preset
        self._on_preset()

    def _on_preset(self, event=None):
        name = self.preset_var.get()
        if name not in PRESETS:
            return
        p = PRESETS[name]
        rays_str = ",".join(f"({x},{y})" for x, y in p["rays"])
        self.rays_var.set(rays_str)
        self.H_var.set(",".join(str(x) for x in p["H"]))
        self.c1_var.set(",".join(str(x) for x in p["c1"]))
        self.desc_var.set(p["desc"])
        self._check()

    def _parse_rays(self):
        text = self.rays_var.get()
        return [(int(x), int(y)) for x, y in re.findall(r'\((-?\d+),\s*(-?\d+)\)', text)]

    def _parse_vec(self, var):
        return [int(x.strip()) for x in var.get().split(',')]

    def _check(self):
        try:
            rays = self._parse_rays()
            H = self._parse_vec(self.H_var)
            c1 = self._parse_vec(self.c1_var)
            c2 = int(self.c2_var.get())
        except (ValueError, IndexError) as e:
            self.info_var.set(f"Parse error: {e}")
            return

        e = len(rays)
        k = e - 2  # Pic rank
        if len(H) != k or len(c1) != k:
            self.info_var.set(f"H and c1 must have {k} entries (Pic rank = {k})")
            return

        # Check smoothness
        for i in range(e):
            j = (i + 1) % e
            det = rays[i][0] * rays[j][1] - rays[i][1] * rays[j][0]
            if abs(det) != 1:
                self.info_var.set(f"NOT smooth at cone ({i},{j}): det={det}")
                return

        # Compute intersection matrix and basic invariants
        from betti_general import build_fan_from_rays
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)

        def iv(d1, d2):
            t = 0
            for a in range(k):
                for b in range(k):
                    t += d1[a] * d2[b] * int_matrix[a][b]
            return t

        c1H = iv(c1, H)
        c1sq = iv(c1, c1)
        Hsq = iv(H, H)
        h_weights = [iv(H, D_in_basis[i]) for i in range(e)]
        exp_dim = 4 * c2 - c1sq - 3

        ample = all(h > 0 for h in h_weights)
        self.info_var.set(
            f"e={e}, k={k} | H²={Hsq} | c₁·H={c1H} | c₁²={c1sq} | "
            f"exp dim={exp_dim} | H·Dᵢ={h_weights} | "
            f"Ample: {'YES' if ample else 'NO'}"
        )
        if not ample:
            messagebox.showwarning("Warning", f"H is NOT ample! H·Dᵢ = {h_weights}")

    def _clear(self):
        self.results_text.config(state='normal')
        self.results_text.delete('1.0', 'end')
        self.results_text.config(state='disabled')

    def _append(self, text):
        self.results_text.config(state='normal')
        self.results_text.insert('end', text)
        self.results_text.see('end')
        self.results_text.config(state='disabled')

    def _run(self):
        if self._running:
            messagebox.showinfo("Info", "Computation already running.")
            return

        try:
            rays = self._parse_rays()
            H = self._parse_vec(self.H_var)
            c1 = self._parse_vec(self.c1_var)
            c2 = int(self.c2_var.get())
            mode, max_delta = self.mode_sel.get()
        except (ValueError, IndexError) as e:
            messagebox.showerror("Error", f"Invalid input: {e}")
            return

        e = len(rays)
        k = e - 2
        if len(H) != k or len(c1) != k:
            messagebox.showerror("Error", f"H and c1 must have {k} entries")
            return

        self._clear()
        self._running = True
        self.run_btn.config(state='disabled')
        self._append(f"Computing Betti numbers...\n")
        self._append(f"  Surface: {e} rays, Pic rank {k}\n")
        self._append(f"  Rays: {rays}\n")
        self._append(f"  H = {H}, c₁ = {c1}, c₂ = {c2}, search mode: {mode}\n\n")

        def do_compute():
            # Redirect stdout to capture betti_general output
            old_stdout = sys.stdout
            sys.stdout = captured = io.StringIO()

            try:
                from betti_general import compute_betti
                t0 = time.time()
                betti = compute_betti(rays, H, c1, c2, max_delta,
                                      mode=mode, lang="en")
                elapsed = time.time() - t0

                output = captured.getvalue()
                self.root.after(0, lambda: self._append(output))
                self.root.after(0, lambda: self._append(f"\n  Time: {elapsed:.1f}s\n"))
            except Exception as ex:
                output = captured.getvalue()
                self.root.after(0, lambda: self._append(output))
                self.root.after(0, lambda: self._append(f"\nERROR: {ex}\n"))
                import traceback
                tb = traceback.format_exc()
                self.root.after(0, lambda: self._append(tb))
            finally:
                sys.stdout = old_stdout
                self._running = False
                self.root.after(0, lambda: self.run_btn.config(state='normal'))

        thread = threading.Thread(target=do_compute, daemon=True)
        thread.start()

    def run(self):
        self.root.mainloop()


if __name__ == "__main__":
    app = BettiGUI()
    app.run()

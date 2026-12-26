"""
search_gui.py — Tkinter GUI for searching stable rank-2 toric vector bundles
on Hirzebruch surfaces F_a using Kool's notation.

Features:
- Select variety F_a (choose a ≥ 0)
- Input ample divisor H = αE + βF (validates ampleness)
- Input first Chern class c1 = f3·D3 + f4·D4
- Shows H·c1 and c1²
- Set max c2 and max Δ for the search
- Runs the search and displays results table with columns:
  c2 | total | 4act all_dist | 4act one_pair | 3act all_dist | max_Δ | euler char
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mode_selector import ModeSelector


class SearchGUI:
    def __init__(self):
        self.root = tk.Tk()
        self.root.title("Stable Toric Bundles — Kool Search (Rank 2)")
        self.root.geometry("900x650")
        self._build_ui()

    def _build_ui(self):
        # --- Input frame (top) ---
        input_frame = ttk.LabelFrame(self.root, text="Parameters", padding=10)
        input_frame.pack(fill='x', padx=10, pady=5)

        row = 0

        # Variety F_a
        ttk.Label(input_frame, text="a (F_a):").grid(row=row, column=0, sticky='e', padx=5)
        self.a_var = tk.StringVar(value="0")
        ttk.Entry(input_frame, textvariable=self.a_var, width=5).grid(row=row, column=1, sticky='w')

        # H = alpha*E + beta*F
        ttk.Label(input_frame, text="H = αE + βF:  α=").grid(row=row, column=2, sticky='e', padx=(20, 0))
        self.alpha_var = tk.StringVar(value="1")
        ttk.Entry(input_frame, textvariable=self.alpha_var, width=5).grid(row=row, column=3, sticky='w')
        ttk.Label(input_frame, text="β=").grid(row=row, column=4, sticky='e')
        self.beta_var = tk.StringVar(value="1")
        ttk.Entry(input_frame, textvariable=self.beta_var, width=5).grid(row=row, column=5, sticky='w')
        row += 1

        # c1 = f3*D3 + f4*D4
        ttk.Label(input_frame, text="c1 = f3·D3 + f4·D4:  f3=").grid(row=row, column=0, columnspan=3, sticky='e', padx=5)
        self.f3_var = tk.StringVar(value="1")
        ttk.Entry(input_frame, textvariable=self.f3_var, width=5).grid(row=row, column=3, sticky='w')
        ttk.Label(input_frame, text="f4=").grid(row=row, column=4, sticky='e')
        self.f4_var = tk.StringVar(value="0")
        ttk.Entry(input_frame, textvariable=self.f4_var, width=5).grid(row=row, column=5, sticky='w')
        row += 1

        # max c2, max delta
        ttk.Label(input_frame, text="max c2:").grid(row=row, column=0, sticky='e', padx=5)
        self.max_c2_var = tk.StringVar(value="10")
        ttk.Entry(input_frame, textvariable=self.max_c2_var, width=5).grid(row=row, column=1, sticky='w')

        ttk.Label(input_frame, text="Stop search at:").grid(row=row, column=2, sticky='e', padx=(20, 0))
        self.mode_sel = ModeSelector(input_frame, lang="en")
        self.mode_sel.grid(row=row, column=3, columnspan=3, sticky='w')
        row += 1

        # Info display
        self.info_var = tk.StringVar(value="")
        ttk.Label(input_frame, textvariable=self.info_var, font=("Consolas", 9),
                  foreground="blue").grid(row=row, column=0, columnspan=6, sticky='w', pady=5)
        row += 1

        # Buttons
        btn_frame = ttk.Frame(input_frame)
        btn_frame.grid(row=row, column=0, columnspan=6, pady=5)
        ttk.Button(btn_frame, text="Check", command=self._check).pack(side='left', padx=5)
        ttk.Button(btn_frame, text="Run Search", command=self._run_search).pack(side='left', padx=5)

        # --- Results frame (bottom) ---
        results_frame = ttk.LabelFrame(self.root, text="Results", padding=5)
        results_frame.pack(fill='both', expand=True, padx=10, pady=5)

        self.results_text = tk.Text(results_frame, font=("Consolas", 10),
                                    state='disabled', wrap='none')
        scrollbar_y = ttk.Scrollbar(results_frame, orient='vertical',
                                    command=self.results_text.yview)
        scrollbar_x = ttk.Scrollbar(results_frame, orient='horizontal',
                                    command=self.results_text.xview)
        self.results_text.configure(yscrollcommand=scrollbar_y.set,
                                    xscrollcommand=scrollbar_x.set)
        scrollbar_y.pack(side='right', fill='y')
        scrollbar_x.pack(side='bottom', fill='x')
        self.results_text.pack(fill='both', expand=True)

    def _get_params(self):
        a = int(self.a_var.get())
        alpha = int(self.alpha_var.get())
        beta = int(self.beta_var.get())
        f3 = int(self.f3_var.get())
        f4 = int(self.f4_var.get())
        return a, alpha, beta, f3, f4

    def _check(self):
        """Validate parameters and show info."""
        try:
            a, alpha, beta, f3, f4 = self._get_params()
        except ValueError:
            self.info_var.set("ERROR: all inputs must be integers")
            return

        # On F_a: E²=0, EF=1, F²=-a
        # D3=E, D4=aE+F
        # c1 = f3*D3 + f4*D4 = f3*E + f4*(aE+F) = (f3+a*f4)*E + f4*F
        c1_E = f3 + a * f4
        c1_F = f4

        # H = alpha*E + beta*F
        # Ample iff beta > 0 and alpha - a*beta > 0
        alpha_prime = alpha - a * beta
        ample = beta > 0 and alpha_prime > 0

        # H·c1 = (αE+βF)·(c1_E·E + c1_F·F) = α·c1_F + β·c1_E - a·β·c1_F
        # = α·c1_F + β·c1_E - a·β·c1_F  ... let me use the pairing directly
        # (αE+βF)·(cE·E + cF·F) = α·cF·(EF) + β·cE·(EF) + β·cF·(F²) 
        # wait: (aE+bF)·(cE+dF) = ac·E² + (ad+bc)·EF + bd·F² = 0 + (ad+bc) + bd·(-a)
        #                        = ad + bc - abd
        H_dot_c1 = alpha * c1_F + beta * c1_E - a * beta * c1_F

        # c1² = (c1_E·E + c1_F·F)² = 2·c1_E·c1_F - a·c1_F²... 
        # = c1_E²·E² + 2·c1_E·c1_F·EF + c1_F²·F² = 0 + 2·c1_E·c1_F - a·c1_F²
        c1_sq = 2 * c1_E * c1_F - a * c1_F * c1_F

        # H·D_i
        # D1=E: H·E = beta
        # D2=F: H·F = alpha - a*beta
        # D3=E: H·E = beta
        # D4=aE+F: H·(aE+F) = alpha
        h_weights = [beta, alpha_prime, beta, alpha]

        info = (f"c1 = {c1_E}E + {c1_F}F | "
                f"H·c1 = {H_dot_c1} ({'odd' if H_dot_c1 % 2 == 1 else 'even'}) | "
                f"c1² = {c1_sq} | "
                f"Ample: {'YES' if ample else 'NO'} (α\'={alpha_prime}, β={beta}) | "
                f"H·D_i = {h_weights}")
        self.info_var.set(info)

        if not ample:
            messagebox.showwarning("Warning", "H is NOT ample!")

    def _run_search(self):
        """Run the search in a background thread."""
        self._check()

        try:
            a, alpha, beta, f3, f4 = self._get_params()
            max_c2 = int(self.max_c2_var.get())
            mode, max_delta = self.mode_sel.get()
        except ValueError:
            return

        c1_E = f3 + a * f4
        c1_F = f4
        alpha_prime = alpha - a * beta

        if beta <= 0 or alpha_prime <= 0:
            messagebox.showerror("Error", "H is not ample!")
            return

        # Clear results
        self.results_text.config(state='normal')
        self.results_text.delete('1.0', 'end')
        self.results_text.insert('end', "Running search...\n")
        self.results_text.config(state='disabled')

        def do_search():
            nonlocal max_delta
            import time
            from search_kool_Fa import search_stable_Fa

            t0 = time.time()

            # Show progress by updating text periodically
            def update_progress(msg):
                self.root.after(0, lambda m=msg: self._append_result(m))

            results = []
            by_c2 = {}

            # Todos los c2 <= max_c2 a la vez: la cota se toma en c2 = max_c2,
            # que tiene el discriminante mayor.  H = alpha E + beta F con
            # E = D3, F = D4 - a D3.
            from effective_bound import ray_bounds, stop_info, stop_line
            fan_rays = [(1, 0), (0, 1), (-1, a), (0, -1)]
            H_pic, c1_pic = [alpha - a * beta, beta], [f3, f4]
            box = ray_bounds(fan_rays, H_pic, c1_pic, max_c2)
            N_bound = max(box)
            md_top = 14                         # tope del modo convergencia
            if mode == "bound":
                max_delta = N_bound
            elif mode == "converge":
                md_top = max(max_delta, min(md_top, N_bound))

            # Run search with progress callbacks
            from search_kool_Fa import (compute_c1_c2_kool_Fa, is_stable_kool,
                                        generate_patterns_4rays, get_effective_patterns,
                                        fan_Fa)

            fan = fan_Fa(a)
            h_weights = [beta, alpha_prime, beta, alpha]
            patterns = generate_patterns_4rays()

            total_checked = 0

            def sweep(lo, hi):
                """Añade los fibrados con lo < max(Delta) <= hi; devuelve
                cuántos nuevos tienen c2 <= max_c2."""
                nonlocal total_checked
                before = len(results)
                for d1 in range(0, min(hi, box[0]) + 1):
                    t_d1 = time.time()
                    found_this = 0
                    for d2 in range(0, min(hi, box[1]) + 1):
                        for d3 in range(0, min(hi, box[2]) + 1):
                            for d4 in range(0, min(hi, box[3]) + 1):
                                if max(d1, d2, d3, d4) <= lo:
                                    continue
                                num_A4 = -(c1_F + d2 + d4)
                                if num_A4 % 2 != 0:
                                    continue
                                A4 = num_A4 // 2
                                num_A3 = -c1_E - d1 - d3 + a * (c1_F + d2)
                                if num_A3 % 2 != 0:
                                    continue
                                A3 = num_A3 // 2

                                deltas_tuple = (d1, d2, d3, d4)
                                A_tuple = (0, 0, A3, A4)
                                active = [i for i in range(4) if deltas_tuple[i] > 0]
                                eff_pats = get_effective_patterns(active, patterns)

                                for pat in eff_pats:
                                    total_checked += 1
                                    if not is_stable_kool(deltas_tuple, pat, h_weights):
                                        continue
                                    ce, cf, c2v = compute_c1_c2_kool_Fa(
                                        a, A_tuple, deltas_tuple, pat)
                                    if int(ce) != c1_E or int(cf) != c1_F:
                                        continue
                                    c2_int = int(c2v)
                                    r = {'A': A_tuple, 'deltas': deltas_tuple,
                                         'pattern': str(pat), 'c2': c2_int}
                                    results.append(r)
                                    by_c2.setdefault(c2_int, []).append(r)
                                    found_this += 1

                    elapsed = time.time() - t0
                    msg = (f"  d1={d1:2d}/{hi} | {elapsed:5.1f}s | "
                           f"checked={total_checked:,} | found={len(results)} | "
                           f"+{found_this}\n")
                    update_progress(msg)
                return sum(1 for r in results[before:] if r['c2'] <= max_c2)

            sweep(0, max_delta)
            converged = None
            if mode == "converge":
                converged = False
                while max_delta < md_top:
                    if sweep(max_delta, max_delta + 1) == 0:
                        converged = True
                        break
                    max_delta += 1
            stop = stop_info(fan_rays, H_pic, c1_pic, max_c2, max_delta, mode,
                             converged)

            # Classify
            def classify(r):
                deltas = r['deltas']
                pat = r['pattern']
                active = [i for i in range(4) if deltas[i] > 0]
                n_active = len(active)
                if n_active == 4 and pat == 'all_distinct':
                    return 'A'
                elif n_active == 3 and pat == 'all_distinct':
                    return 'C'
                elif n_active == 4 and pat not in ('all_distinct', 'all_equal'):
                    return 'B'
                else:
                    return 'X'

            # Build table
            lines = []
            lines.append("")
            lines.append(f"{'='*75}")
            lines.append(f"F_{a}, rank 2, c1 = {c1_E}E + {c1_F}F, H = {alpha}E + {beta}F")
            lines.append(f"max_delta = {max_delta}, total found = {len(results)}, "
                         f"time = {time.time()-t0:.1f}s")
            lines.append(f"{stop_line(stop, 'en')}   (all rows c2 <= {max_c2})")
            lines.append(f"{'='*75}")
            lines.append("")
            lines.append(f"  c2 | total | 4act_dist | 4act_pair | 3act_dist | max_Δ | euler char")
            lines.append(f"  ---|-------|-----------|-----------|-----------|-------|----------")

            euler_chars = {}  # c2 -> euler char
            for c2 in range(1, max_c2 + 1):
                bundles = by_c2.get(c2, [])
                if not bundles:
                    euler_chars[c2] = 0
                    continue
                nA = sum(1 for b in bundles if classify(b) == 'A')
                nB = sum(1 for b in bundles if classify(b) == 'B')
                nC = sum(1 for b in bundles if classify(b) == 'C')
                total = len(bundles)
                max_d = max(max(b['deltas']) for b in bundles)
                euler = total - 2 * nA
                euler_chars[c2] = euler
                lines.append(f"  {c2:2d} | {total:5d} | {nA:9d} | {nB:9d} | {nC:9d} | {max_d:5d} | {euler}")

            # Compute generating function product
            lines.append("")
            lines.append(f"{'='*75}")
            lines.append("Generating function: [sum e(c2)*q^c2] / prod_{k=1}^inf (1-q^k)^8")
            lines.append(f"{'='*75}")

            try:
                # Compute 1/prod(1-q^k)^8 = prod(1/(1-q^k))^8 as power series
                # 1/(1-q^k) = 1 + q^k + q^{2k} + ...
                # Build the inverse eta product truncated at q^max_c2
                inv_eta = {0: 1}
                for k in range(1, max_c2 + 1):
                    # Multiply by 1/(1-q^k)^8 = (1+q^k+q^{2k}+...)^8
                    for _ in range(8):
                        new_inv = {}
                        for exp, coeff in inv_eta.items():
                            # Multiply by 1/(1-q^k) = sum_{m>=0} q^{mk}
                            m = 0
                            while exp + m * k <= max_c2:
                                new_exp = exp + m * k
                                new_inv[new_exp] = new_inv.get(new_exp, 0) + coeff
                                m += 1
                        inv_eta = new_inv

                # Multiply inv_eta * euler_series
                product = {}
                for c2_val, e_val in euler_chars.items():
                    if e_val == 0 or c2_val < 1:
                        continue
                    for exp, coeff in inv_eta.items():
                        new_exp = exp + c2_val
                        if new_exp <= max_c2:
                            product[new_exp] = product.get(new_exp, 0) + coeff * e_val

                lines.append("")
                lines.append("  q^k coefficient of [sum e(c2)*q^c2] / [prod (1-q^k)^8]:")
                lines.append("")
                for k in sorted(product.keys()):
                    if 1 <= k <= max_c2 and product[k] != 0:
                        lines.append(f"    q^{k}: {product[k]}")

            except Exception as e:
                lines.append(f"  Error computing generating function: {e}")

            output = "\n".join(lines)
            self.root.after(0, lambda: self._append_result(output))

        thread = threading.Thread(target=do_search, daemon=True)
        thread.start()

    def _show_results(self, text):
        self.results_text.config(state='normal')
        self.results_text.delete('1.0', 'end')
        self.results_text.insert('end', text)
        self.results_text.config(state='disabled')

    def _append_result(self, text):
        self.results_text.config(state='normal')
        self.results_text.insert('end', text)
        self.results_text.see('end')
        self.results_text.config(state='disabled')

    def run(self):
        self.root.mainloop()


if __name__ == "__main__":
    app = SearchGUI()
    app.run()

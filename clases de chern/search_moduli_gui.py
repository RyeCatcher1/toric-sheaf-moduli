"""
search_moduli_gui.py — GUI para buscar espacios de moduli con propiedades deseadas.

Permite especificar criterios como:
  - Dimensión del moduli
  - Rango de cámaras no vacías
  - Betti numbers deseados en alguna cámara
  - Superficie base (por nombre o por # rayos)
  - Si dim=2: tipo del moduli (por # rayos del abanico)

Produce: JSON + plot detallado tipo dP7_D3pD5_detail.png
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import tkinter as tk
from tkinter import ttk, messagebox, scrolledtext
import subprocess
import sys
import os
import io
import json
import threading
from math import gcd
from fractions import Fraction
from itertools import product as iterproduct, combinations
from effective_bound import stop_line
from mode_selector import ModeSelector


class SearchModuliGUI:
    def __init__(self):
        self.root = tk.Tk()
        self.root.title("Búsqueda de Moduli — Criterios")
        self.root.geometry("820x700")
        self._build_ui()

    def _build_ui(self):
        # --- Top: Criteria ---
        crit_frame = ttk.LabelFrame(self.root, text="Criterios de búsqueda")
        crit_frame.pack(fill="x", padx=10, pady=5)

        row = 0
        # Dimension
        tk.Label(crit_frame, text="Dimensión del moduli:").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.dim_var = tk.StringVar(value="3")
        tk.Entry(crit_frame, textvariable=self.dim_var, width=8).grid(row=row, column=1, sticky="w", padx=5)
        row += 1

        # Min chambers
        tk.Label(crit_frame, text="Mín. cámaras no vacías:").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.min_chambers_var = tk.StringVar(value="3")
        tk.Entry(crit_frame, textvariable=self.min_chambers_var, width=8).grid(row=row, column=1, sticky="w", padx=5)
        row += 1

        # Min fixed points in some chamber
        tk.Label(crit_frame, text="Mín. puntos fijos (en alguna cámara):").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.min_pts_var = tk.StringVar(value="")
        tk.Entry(crit_frame, textvariable=self.min_pts_var, width=8).grid(row=row, column=1, sticky="w", padx=5)
        tk.Label(crit_frame, text="(vacío = sin restricción)").grid(row=row, column=2, sticky="w", padx=5)
        row += 1

        # Betti constraint
        tk.Label(crit_frame, text="P_t deseado (en alguna cámara):").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.betti_var = tk.StringVar(value="")
        tk.Entry(crit_frame, textvariable=self.betti_var, width=30).grid(row=row, column=1, columnspan=2, sticky="w", padx=5)
        tk.Label(crit_frame, text='(e.g. "1 + 3t^2 + 3t^4 + t^6" o vacío)').grid(row=row, column=3, sticky="w", padx=5)
        row += 1

        # Todas las cámaras / informe GKM
        self.all_chambers_var = tk.BooleanVar(value=False)
        tk.Checkbutton(crit_frame,
                       text="Analizar TODAS las cámaras (ignora el mínimo y "
                            "conserva las vacías)",
                       variable=self.all_chambers_var).grid(
            row=row, column=0, columnspan=4, sticky="w", padx=5, pady=(6, 0))
        row += 1

        self.gkm_report_var = tk.BooleanVar(value=False)
        tk.Checkbutton(crit_frame,
                       text="Generar además el informe completo cámaras + GKM "
                            "(Fano / índice / volumen + puntos fijos)",
                       variable=self.gkm_report_var).grid(
            row=row, column=0, columnspan=4, sticky="w", padx=5)
        row += 1

        # Surface base
        tk.Label(crit_frame, text="Superficie base:").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.surface_var = tk.StringVar(value="todas")
        combo = ttk.Combobox(crit_frame, textvariable=self.surface_var, width=20,
                             values=["todas", "dP7", "dP5", "S5a", "S5b", "S5c", "F_0", "F_1", "F_2", "custom"])
        combo.grid(row=row, column=1, sticky="w", padx=5)
        row += 1

        # Custom rays (if surface = custom)
        tk.Label(crit_frame, text="Rayos custom (si aplica):").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.custom_rays_var = tk.StringVar(value="1,0;0,1;-1,0;-1,-1;0,-1")
        tk.Entry(crit_frame, textvariable=self.custom_rays_var, width=40).grid(row=row, column=1, columnspan=2, sticky="w", padx=5)
        row += 1

        # max_delta
        tk.Label(crit_frame, text="Parar la búsqueda en:").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.mode_sel = ModeSelector(crit_frame, max_delta=3)
        self.mode_sel.grid(row=row, column=1, columnspan=3, sticky="w", padx=5)
        row += 1

        # c2 range
        tk.Label(crit_frame, text="Rango c₂:").grid(row=row, column=0, sticky="w", padx=5, pady=3)
        self.c2_min_var = tk.StringVar(value="1")
        self.c2_max_var = tk.StringVar(value="3")
        f = tk.Frame(crit_frame)
        f.grid(row=row, column=1, columnspan=2, sticky="w", padx=5)
        tk.Entry(f, textvariable=self.c2_min_var, width=5).pack(side="left")
        tk.Label(f, text=" a ").pack(side="left")
        tk.Entry(f, textvariable=self.c2_max_var, width=5).pack(side="left")
        row += 1

        # Buttons
        btn_frame = tk.Frame(self.root)
        btn_frame.pack(fill="x", padx=10, pady=8)

        tk.Button(btn_frame, text="🔍 Buscar", command=self._run_search,
                  bg="#4a90d9", fg="white", font=("Helvetica", 11, "bold"),
                  padx=20, pady=5).pack(side="left", padx=5)
        tk.Button(btn_frame, text="🛑 Parar", command=self._stop,
                  bg="#d94a4a", fg="white", font=("Helvetica", 10),
                  padx=12, pady=5).pack(side="left", padx=5)
        tk.Button(btn_frame, text="Limpiar", command=self._clear,
                  padx=12, pady=5).pack(side="left", padx=5)
        tk.Button(btn_frame, text="📷 Ver Resultados", command=self._open_viewer,
                  bg="#49a34a", fg="white", font=("Helvetica", 10, "bold"),
                  padx=12, pady=5).pack(side="left", padx=5)

        # Results
        res_frame = ttk.LabelFrame(self.root, text="Resultados")
        res_frame.pack(fill="both", expand=True, padx=10, pady=5)

        self.results_text = scrolledtext.ScrolledText(res_frame, font=("Consolas", 9), wrap="none")
        self.results_text.pack(fill="both", expand=True, padx=5, pady=5)

        # Status
        self.status = tk.Label(self.root, text="Listo", anchor="w",
                               bg="#e0e0e0", relief="sunken", padx=5)
        self.status.pack(fill="x", side="bottom")

        self._running = False
        self._result_images = []

    def _clear(self):
        self.results_text.delete("1.0", "end")

    def _stop(self):
        self._running = False
        self.status.config(text="Detenido por el usuario")

    def _append(self, text):
        self.results_text.insert("end", text + "\n")
        self.results_text.see("end")
        self.root.update_idletasks()

    def _get_surfaces(self):
        """Return list of (name, rays) to search."""
        SURFACES = {
            'dP7': [(1,0),(0,1),(-1,0),(-1,-1),(0,-1)],
            'dP5': [(1,0),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1)],
            'S5a': [(1,0),(0,1),(-1,1),(-1,0),(-1,-1)],
            'S5b': [(1,0),(0,1),(-1,1),(-1,0),(0,-1)],
            'S5c': [(1,0),(0,1),(-1,2),(-1,1),(0,-1)],
            'F_0': [(1,0),(0,1),(-1,0),(0,-1)],
            'F_1': [(1,0),(0,1),(-1,1),(0,-1)],
            'F_2': [(1,0),(0,1),(-1,2),(0,-1)],
        }
        choice = self.surface_var.get()
        if choice == "todas":
            return list(SURFACES.items())
        elif choice == "custom":
            try:
                rays = [tuple(map(int, r.strip().split(',')))
                        for r in self.custom_rays_var.get().split(';') if r.strip()]
                if len(rays) < 3:
                    self._append("Error: necesitas al menos 3 rayos")
                    return []
                return [("custom", rays)]
            except Exception as e:
                self._append(f"Error parseando rayos: {e}")
                return []
        elif choice in SURFACES:
            return [(choice, SURFACES[choice])]
        return []

    def _run_search(self):
        self._running = True
        self._result_images = []
        self._clear()
        # Run in thread to keep GUI responsive
        t = threading.Thread(target=self._search_worker, daemon=True)
        t.start()

    def _search_worker(self):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

        from toric_cert import surface_data, run_case, prim, sign_vec, find_H_odd

        target_dim = int(self.dim_var.get())
        min_chambers = int(self.min_chambers_var.get())
        all_chambers = bool(self.all_chambers_var.get())
        want_gkm = bool(self.gkm_report_var.get())
        if all_chambers:
            min_chambers = 1
        min_pts_str = self.min_pts_var.get().strip()
        min_pts = int(min_pts_str) if min_pts_str else 0
        target_betti = self.betti_var.get().strip()
        mode, maxd = self.mode_sel.get()
        mode_args = self.mode_sel.cli_args()
        c2_min = int(self.c2_min_var.get())
        c2_max = int(self.c2_max_var.get())

        surfaces = self._get_surfaces()
        self._append(f"Buscando: dim={target_dim}, min_cámaras={min_chambers}, "
                     f"min_pts={min_pts or 'any'}, P_t={target_betti or 'any'}")
        self._append(f"Superficies: {[s[0] for s in surfaces]}, modo={mode}, c₂∈[{c2_min},{c2_max}]")
        self._append("=" * 70)
        self._append("")

        found = []

        for surf_name, rays in surfaces:
            if not self._running:
                break
            sd = surface_data(rays)
            k, iv, D, e = sd['k'], sd['iv'], sd['D'], sd['e']
            M = sd['M']

            self.root.after(0, lambda s=surf_name: self.status.config(text=f"Buscando en {s}..."))

            # Generate c1 values
            c1_range = range(-3, 4)
            for c1t in iterproduct(c1_range, repeat=k):
                if not self._running:
                    break
                if all(v == 0 for v in c1t):
                    continue
                c1 = list(c1t)
                c1sq = iv(c1, c1)

                # dim = 4c2 - c1^2 - 3 = target_dim => c2 = (target_dim + 3 + c1^2) / 4
                num = target_dim + 3 + c1sq
                if num % 4 != 0:
                    continue
                c2 = num // 4
                if c2 < c2_min or c2 > c2_max:
                    continue

                # Check c1 not 2-divisible
                if all(iv(c1, [1 if j == i else 0 for j in range(k)]) % 2 == 0 for i in range(k)):
                    continue

                # Paredes numericas EXHAUSTIVAS (numerical_walls_v2), no el
                # viejo "donde se desestabiliza un fibrado".
                from chambers_general import numerical_walls, sample_chambers
                if k not in (2, 3):
                    continue
                if k == 3:
                    from chambers_general import cone_section_rank3
                    verts, _, _ = cone_section_rank3(sd)
                    if not verts:
                        continue
                try:
                    relevant = numerical_walls(sd, c1, c2)
                except Exception:
                    continue

                if len(relevant) < min_chambers - 1:
                    continue  # can't have enough chambers

                # Sample chambers
                facets = [tuple(sum(M[j][l]*D[i][l] for l in range(k)) for j in range(k))
                          for i in range(e)]
                chambers = sample_chambers(sd, c1, relevant, facets)

                # For each chamber, run full computation
                nonempty, every = [], []
                for sv, H in chambers.items():
                    if not self._running:
                        break
                    res = run_case(rays, H, c1, c2, maxd, 14, mode)
                    if res:
                        every.append({'H': H, 'res': res})
                    if res and res['n_loci'] > 0:
                        nonempty.append({'H': H, 'res': res})
                if all_chambers:
                    self._append(f"  {len(every)} cámaras en total, "
                                 f"{len(nonempty)} no vacías")
                    for c in every:
                        self._append(f"     H={c['H']}  "
                                     f"{c['res']['n_loci']} pts  "
                                     f"P_t = {c['res']['P_t'] or 'vacío'}")
                        self._append(f"        {stop_line(c['res']['stop'])}")

                if len(nonempty) < min_chambers:
                    continue

                # Check min_pts
                max_loci = max(r['res']['n_loci'] for r in nonempty)
                if max_loci < min_pts:
                    continue

                # Check betti constraint
                if target_betti:
                    if not any(r['res']['P_t'] == target_betti for r in nonempty):
                        continue

                # FOUND!
                self._append(f"*** ENCONTRADO: {surf_name}, c₁={c1}, c₂={c2} ***")
                self._append(f"    dim={target_dim}, {len(nonempty)} cámaras no vacías, "
                             f"{len(relevant)} paredes")
                for r in nonempty:
                    self._append(f"  Cámara H={r['H']}: P_t={r['res']['P_t']}, "
                                 f"χ={r['res']['chi']}, #pts={r['res']['n_loci']}")
                    self._append(f"    {stop_line(r['res']['stop'])}")
                    # Show bundle detail
                    for bi, b in enumerate(r['res']['loci']):
                        import re
                        pat_raw = b['pattern']
                        if 'frozenset' in pat_raw:
                            groups = re.findall(r'frozenset\(\{([^}]*)\}\)', pat_raw)
                            pat_nice = "|".join(g.replace(' ', '') for g in groups)
                        else:
                            pat_nice = pat_raw
                        pesos_str = ", ".join(f"({w[0]},{w[1]})" for w in b['pesos'])
                        self._append(f"    #{bi+1}: A={b['A']} Δ={b['deltas']} "
                                     f"pat={pat_nice}")
                        self._append(f"        Ext¹: {pesos_str}  n₊={b['n_i']} n₀={b['n_zero']}")
                self._append("")

                found.append({
                    'surface': surf_name, 'rays': [list(r) for r in rays],
                    'c1': c1, 'c2': c2, 'n_nonempty': len(nonempty),
                    'chambers': [{'H': r['H'], 'P_t': r['res']['P_t'],
                                  'chi': r['res']['chi'], 'n_loci': r['res']['n_loci'],
                                  'stop': r['res']['stop']}
                                 for r in nonempty]
                })

                # Generate detailed output
                self._generate_detail(surf_name, rays, c1, c2, mode_args, want_gkm)

        self._append("")
        self._append("=" * 70)
        self._append(f"Búsqueda completa. {len(found)} casos encontrados.")
        self.root.after(0, lambda: self.status.config(text=f"Listo — {len(found)} resultados"))

        # Abrir automáticamente SOLO las imágenes de esta corrida al terminar
        paths = list(dict.fromkeys(p for p in self._result_images if os.path.exists(p)))
        if paths:
            self._append(f"Abriendo {len(paths)} imagen(es) de esta búsqueda...")
            self.root.after(0, lambda: ResultViewer(self.root, paths))

    def _generate_detail(self, surf_name, rays, c1, c2, mode_args,
                         want_gkm=False):
        """Run chambers_general.py and plot_chambers_detail.py for a result."""
        here = os.path.dirname(os.path.abspath(__file__))
        rays_str = ",".join(f"({r[0]},{r[1]})" for r in rays)
        c1_str = ",".join(map(str, c1))
        name = f"search_{surf_name}_{'_'.join(map(str, c1))}_c2{c2}"
        json_path = os.path.join(here, "plots", f"{name}.json")
        cone_png = os.path.join(here, "plots", f"{name}.png")
        detail_png = os.path.join(here, "plots", f"{name}_detail.png")

        self._append(f"    Generando detalle: {name}...")
        try:
            # --key=value : inmune a c1 con primer valor negativo
            result = subprocess.run(
                [sys.executable, "chambers_general.py",
                 f"--rays={rays_str}", f"--c1={c1_str}", "--c2", str(c2),
                 *mode_args, f"--name={name}"],
                capture_output=True, text=True, timeout=300, cwd=here)

            if os.path.exists(json_path):
                subprocess.run([sys.executable, "plot_chambers_detail.py", json_path],
                               capture_output=True, text=True, timeout=30, cwd=here)
                self._append(f"    → {json_path}")
                for p in (cone_png, detail_png):
                    if os.path.exists(p):
                        self._append(f"    → {p}")
                        self._result_images.append(p)
            else:
                self._append(f"    (chambers_general.py no generó JSON)")
                err = (result.stderr or result.stdout or "").strip().splitlines()
                for ln in err[-12:]:
                    self._append(f"      | {ln}")
            if want_gkm:
                self._append(f"    Informe cámaras + GKM ...")
                rep_png = os.path.join(here, "plots", f"{name}_gkm.png")
                rep_json = os.path.join(here, "plots", f"{name}_gkm.json")
                r2 = subprocess.run(
                    [sys.executable, "chamber_gkm_report.py",
                     f"--rays={rays_str}", f"--c1={c1_str}", "--c2", str(c2),
                     *mode_args,
                     "--png", rep_png, "--json", rep_json],
                    capture_output=True, text=True, timeout=900, cwd=here)
                if os.path.exists(rep_png):
                    self._append(f"    → {rep_png}")
                    self._result_images.append(rep_png)
                else:
                    for ln in (r2.stderr or "").strip().splitlines()[-6:]:
                        self._append(f"      | {ln}")
        except subprocess.TimeoutExpired:
            self._append(f"    (timeout)")
        except Exception as e:
            self._append(f"    Error: {e}")

    def _open_viewer(self):
        """Browse the images from THIS run; if none, offer everything in plots/."""
        seen = list(dict.fromkeys(p for p in self._result_images if os.path.exists(p)))
        if seen:
            ResultViewer(self.root, seen)
            return
        plots_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "plots")
        images = sorted(f for f in os.listdir(plots_dir) if f.endswith("_detail.png"))
        if not images:
            messagebox.showinfo("Sin resultados",
                                "Esta búsqueda no generó imágenes y no hay "
                                "_detail.png previos en plots/.")
            return
        if not messagebox.askyesno(
                "Sin resultados de esta corrida",
                "La búsqueda actual no generó imágenes.\n"
                f"¿Mostrar los {len(images)} _detail.png antiguos de plots/?"):
            return
        ResultViewer(self.root, [os.path.join(plots_dir, f) for f in images])

    def run(self):
        self.root.mainloop()


class ResultViewer:
    """Window to browse result detail images with arrow keys."""

    def __init__(self, parent, image_paths):
        self.paths = image_paths
        self.index = 0

        self.win = tk.Toplevel(parent)
        self.win.title("Resultados — Navegador")
        self.win.geometry("1100x750")

        # Navigation bar
        nav = tk.Frame(self.win)
        nav.pack(fill="x", padx=5, pady=5)

        tk.Button(nav, text="◀ Anterior", command=self._prev,
                  font=("Helvetica", 10), padx=10).pack(side="left", padx=5)
        tk.Button(nav, text="Siguiente ▶", command=self._next,
                  font=("Helvetica", 10), padx=10).pack(side="left", padx=5)

        self.label = tk.Label(nav, text="", font=("Helvetica", 10))
        self.label.pack(side="left", padx=20)

        # Image canvas
        self.canvas = tk.Canvas(self.win, bg="white")
        self.canvas.pack(fill="both", expand=True)

        # Bind keys
        self.win.bind("<Left>", lambda e: self._prev())
        self.win.bind("<Right>", lambda e: self._next())
        self.win.bind("<Escape>", lambda e: self.win.destroy())

        self._show()

    def _prev(self):
        if self.index > 0:
            self.index -= 1
            self._show()

    def _next(self):
        if self.index < len(self.paths) - 1:
            self.index += 1
            self._show()

    def _show(self):
        path = self.paths[self.index]
        self.label.config(text=f"[{self.index+1}/{len(self.paths)}] {os.path.basename(path)}")

        try:
            from PIL import Image, ImageTk
            img = Image.open(path)
            # Fit to canvas
            cw = self.canvas.winfo_width() or 1080
            ch = self.canvas.winfo_height() or 680
            img.thumbnail((cw, ch), Image.LANCZOS)
            self._photo = ImageTk.PhotoImage(img)
            self.canvas.delete("all")
            self.canvas.create_image(cw//2, ch//2, image=self._photo, anchor="center")
        except ImportError:
            # No PIL, fallback: show path
            self.canvas.delete("all")
            self.canvas.create_text(200, 50, text=f"(Instala Pillow para ver imágenes)\n{path}",
                                    anchor="nw", font=("Consolas", 10))
        except Exception as e:
            self.canvas.delete("all")
            self.canvas.create_text(200, 50, text=f"Error: {e}\n{path}",
                                    anchor="nw", font=("Consolas", 10))


if __name__ == "__main__":
    app = SearchModuliGUI()
    app.run()

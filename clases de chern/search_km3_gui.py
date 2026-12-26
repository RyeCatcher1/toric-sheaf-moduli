"""
search_km3_gui.py -- lanzador con GUI para search_km3_ample.py.

Permite:
  * elegir sobre qué superficies base corre la búsqueda (checkboxes),
  * pegar superficies EXTRA (un set de rayos por línea, '(a,b),(c,d),...' CCW),
  * fijar un presupuesto de tiempo POR superficie (en minutos),
  * los parámetros globales (max rayos, max superficies, c2 máx, max Delta,
    tiempo total, nombre de salida).
Arma la línea de comandos y lanza search_km3_ample.py en una terminal nueva.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import os
import subprocess
import sys
import tkinter as tk
from tkinter import ttk, messagebox

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from search_km3_ample import BASES, FANO_BASES
from mode_selector import ModeSelector

HERE = os.path.dirname(os.path.abspath(__file__))


class SearchKm3GUI:
    def __init__(self):
        self.root = tk.Tk()
        self.root.title("Búsqueda masiva dim 3 & -K_M amplio")
        self.root.geometry("640x680")
        self._build()

    def _build(self):
        pad = dict(padx=8, pady=3)

        # --- superficies base ---
        lf = ttk.LabelFrame(self.root, text="Superficies base", padding=6)
        lf.pack(fill="x", **pad)
        self.base_vars = {}

        fano = [nm for nm in BASES if nm in FANO_BASES]
        other = [nm for nm in BASES if nm not in FANO_BASES]

        ttk.Label(lf, text="del Pezzo tóricas  (–K amplio) — todas:",
                  font=("Segoe UI", 9, "bold")).pack(anchor="w")
        rf = ttk.Frame(lf); rf.pack(fill="x", pady=(0, 4))
        for i, nm in enumerate(fano):
            v = tk.BooleanVar(value=True)
            self.base_vars[nm] = v
            ttk.Checkbutton(rf, text=nm, variable=v).grid(
                row=0, column=i, sticky="w", padx=4)

        ttk.Label(lf, text="otras superficies tóricas  (–K no amplio):",
                  foreground="#a33").pack(anchor="w")
        ro = ttk.Frame(lf); ro.pack(fill="x", pady=(0, 4))
        for i, nm in enumerate(other):
            v = tk.BooleanVar(value=False)
            self.base_vars[nm] = v
            ttk.Checkbutton(ro, text=nm, variable=v).grid(
                row=0, column=i, sticky="w", padx=4)

        btns = ttk.Frame(lf); btns.pack(fill="x", pady=(4, 0))
        ttk.Button(btns, text="solo del Pezzo",
                   command=lambda: [self.base_vars[nm].set(nm in FANO_BASES)
                                    for nm in self.base_vars]).pack(side="left")
        ttk.Button(btns, text="todas",
                   command=lambda: [v.set(True) for v in self.base_vars.values()]
                   ).pack(side="left", padx=4)
        ttk.Button(btns, text="ninguna",
                   command=lambda: [v.set(False) for v in self.base_vars.values()]
                   ).pack(side="left")

        # --- superficies extra ---
        lf2 = ttk.LabelFrame(
            self.root, text="Superficies extra (una por línea: (a,b),(c,d),... CCW)",
            padding=6)
        lf2.pack(fill="both", expand=True, **pad)
        self.extra_txt = tk.Text(lf2, height=5, font=("Consolas", 9))
        self.extra_txt.pack(fill="both", expand=True)
        self.extra_txt.insert("1.0", "# ej: (1,0),(0,1),(-1,2),(0,-1)\n")

        # --- presupuestos por superficie ---
        lf3 = ttk.LabelFrame(
            self.root, text="Minutos por superficie (una por línea: nombre=min; "
                            "el resto usa el tiempo total)", padding=6)
        lf3.pack(fill="both", expand=True, **pad)
        self.tper_txt = tk.Text(lf3, height=4, font=("Consolas", 9))
        self.tper_txt.pack(fill="both", expand=True)
        self.tper_txt.insert("1.0", "# ej:\n# dP7=5\n# dP6=10\n")

        # --- parámetros globales ---
        lf4 = ttk.LabelFrame(self.root, text="Parámetros", padding=6)
        lf4.pack(fill="x", **pad)
        self.p = {}
        specs = [("max_rays", "max rayos", "6"), ("max_surfaces", "max superficies", "24"),
                 ("blowups", "niveles blow-up", "0"), ("c1_box", "caja c1  (1={0,1})", "1"),
                 ("c2_max", "c2 máx", "3"),
                 ("time_min", "tiempo TOTAL (min)", "20"),
                 ("out", "salida (sin ext.)", "km3_ample")]
        for i, (kk, lab, dv) in enumerate(specs):
            ttk.Label(lf4, text=lab + ":").grid(row=i // 3, column=(i % 3) * 2,
                                                sticky="e", padx=4, pady=2)
            var = tk.StringVar(value=dv)
            self.p[kk] = var
            ttk.Entry(lf4, textvariable=var, width=14).grid(
                row=i // 3, column=(i % 3) * 2 + 1, sticky="w", padx=4, pady=2)
        self.quiet_var = tk.BooleanVar(value=False)
        r = (len(specs) + 2) // 3
        ttk.Label(lf4, text="parar la búsqueda en:").grid(
            row=r, column=0, sticky="e", padx=4, pady=2)
        self.mode_sel = ModeSelector(lf4)
        self.mode_sel.grid(row=r, column=1, columnspan=5, sticky="w", padx=4)
        r += 1
        ttk.Checkbutton(lf4, text="solo HITs limpios y ALARMAS  (si no: también "
                                  "NEF / INDETERMINADO, sin ruido)",
                        variable=self.quiet_var).grid(row=r, column=0, columnspan=6,
                                                      sticky="w", padx=4, pady=2)
        ttk.Label(lf4, text="blow-up 0 = solo las superficies elegidas",
                  foreground="gray").grid(row=r + 1, column=0, columnspan=6,
                                          sticky="w", padx=4)

        # --- lanzar ---
        run = ttk.Frame(self.root, padding=8); run.pack(fill="x")
        ttk.Button(run, text="Correr búsqueda", command=self._run).pack(side="left")
        self.cmd_var = tk.StringVar()
        ttk.Label(self.root, textvariable=self.cmd_var, foreground="gray",
                  wraplength=600, font=("Consolas", 8)).pack(fill="x", padx=8)

    def _extra_rays_arg(self):
        sets = []
        for ln in self.extra_txt.get("1.0", "end").splitlines():
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            sets.append(ln)
        return ";".join(sets)

    def _time_per_arg(self):
        parts = []
        for ln in self.tper_txt.get("1.0", "end").splitlines():
            ln = ln.strip()
            if not ln or ln.startswith("#") or "=" not in ln:
                continue
            nm, mins = ln.split("=", 1)
            try:
                parts.append(f"{nm.strip()}={float(mins) * 60:.0f}")
            except ValueError:
                pass
        return ",".join(parts)

    def _run(self):
        chosen = [nm for nm, v in self.base_vars.items() if v.get()]
        extra = self._extra_rays_arg()
        if not chosen and not extra:
            messagebox.showerror("Error", "Elegí al menos una superficie base o extra.")
            return
        try:
            total_s = float(self.p["time_min"].get()) * 60
        except ValueError:
            messagebox.showerror("Error", "tiempo total inválido"); return

        cmd = [sys.executable, "search_km3_ample.py",
               "--max-rays", self.p["max_rays"].get(),
               "--max-surfaces", self.p["max_surfaces"].get(),
               "--blowups", self.p["blowups"].get(),
               "--c1-box", self.p["c1_box"].get(),
               "--c2-max", self.p["c2_max"].get(),
               *self.mode_sel.cli_args(),
               "--time", f"{total_s:.0f}",
               "--out", self.p["out"].get()]
        if self.quiet_var.get():
            cmd.append("--quiet")
        if chosen:
            cmd += ["--surfaces", ",".join(chosen)]
        if extra:
            cmd += [f"--extra-rays={extra}"]
        tper = self._time_per_arg()
        if tper:
            cmd += [f"--time-per={tper}"]

        self.cmd_var.set(" ".join(cmd))
        try:
            if sys.platform == "win32":
                subprocess.Popen(["start", "cmd", "/k"] + cmd, shell=True, cwd=HERE)
            else:
                subprocess.Popen(cmd, cwd=HERE)
        except Exception as e:
            messagebox.showerror("Error", str(e))

    def run(self):
        self.root.mainloop()


if __name__ == "__main__":
    SearchKm3GUI().run()

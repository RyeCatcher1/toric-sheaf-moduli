"""
gkm_kx_gui.py -- standalone GUI for the GKM edge / K_M . curve analysis.

Two input modes:

  * "P^n linear action"  -- a torus  (C^*)^r  acting on  P^n  through given
    characters on the homogeneous coordinates.  Reference preset:
        (t1,t2).[x0:x1:x2:x3] = [t1 x0 : t2 x1 : t1 t2 x2 : x3]   on P^3.

  * "Moduli M(r=2, c1, c2)"  -- the moduli space of stable rank-2 sheaves on
    a smooth toric surface, with its residual  (C^*)^2  action;  fixed points
    and tangent spaces  Ext^1(E,E)  come from moduli_viewer_general.

For the chosen fixed-point data the GUI runs, and flags:
  (1) tangent weights pairwise linearly independent at every fixed point;
  (2) only finitely many fixed points (no zero tangent weight);
  (2b) global invariants from Bialynicki-Birula / Atiyah-Bott localisation:
       the Poincare polynomial P_t(M), whether it is palindromic (Poincare
       duality -- the Ext^1 consistency check), rank Pic(M) = b_2(M), and
       (-K_M)^{dim M} = sum_i (sum_l chi_l)^{dim M} / prod_l chi_l ;
  (3) if (1) & (2): whether the GKM edges  chi <-> -chi  + complementary
      multiset match are forced (unique);
  (4) if unique: the table of  K_M . C  for every invariant curve  C ~= P^1,
      plus  "-K_M ample"  (all < 0)  /  "-K_M nef"  (all <= 0).

The "very general weight" xi used throughout is documented in
gkm_kx.default_general_weight.

Run:  python gkm_kx_gui.py
"""

import os
import sys
import io
import re
import threading
import traceback

import tkinter as tk
from tkinter import ttk, messagebox

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import gkm_kx
from effective_bound import stop_line
from mode_selector import ModeSelector
from gkm_kx import (
    FixedPoint, analyze, fixed_points_from_Pn, fixed_points_from_moduli,
    default_general_weight,
)


PN_PRESETS = {
    "P^3  [t1 x0 : t2 x1 : t1 t2 x2 : x3]": {
        "r": 2, "weights": "(1,0),(0,1),(1,1),(0,0)",
    },
    "P^2  [t1 x0 : t2 x1 : x2]  (T P^2)": {
        "r": 2, "weights": "(1,0),(0,1),(0,0)",
    },
    "P^3  skew  [t1 : t2 : t1^2 t2 : 1]": {
        "r": 2, "weights": "(1,0),(0,1),(2,1),(0,0)",
    },
    "P^1  [t1 x0 : x1]": {
        "r": 2, "weights": "(1,0),(0,0)",
    },
    "P^4  [t1:t2:t3:t4:1]  (rank 4)": {
        "r": 4, "weights": "(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(0,0,0,0)",
    },
}

SURFACE_PRESETS = {
    "P^2":          {"rays": "(1,0),(0,1),(-1,-1)",                 "H": "1",     "c1": "1",     "c2": "1"},
    "F0 = P1xP1":   {"rays": "(1,0),(0,1),(-1,0),(0,-1)",           "H": "1,1",   "c1": "1,0",   "c2": "1"},
    "F1 (dP8)":     {"rays": "(1,0),(0,1),(-1,1),(0,-1)",           "H": "1,2",   "c1": "0,1",   "c2": "1"},
    "dP7  c1=D3":   {"rays": "(1,0),(0,1),(-1,0),(-1,-1),(0,-1)",   "H": "2,3,2", "c1": "0,1,0", "c2": "1"},
    "dP7  c1=-D5  (-> F1, (-K)^2=8)":
                    {"rays": "(1,0),(0,1),(-1,0),(-1,-1),(0,-1)",   "H": "2,3,2", "c1": "0,0,-1", "c2": "1"},
    "dP7  c1=D3+D5, H=2D3+4D4+3D5":
                    {"rays": "(1,0),(0,1),(-1,0),(-1,-1),(0,-1)",   "H": "2,4,3", "c1": "1,0,1",  "c2": "1"},
    "dP6":          {"rays": "(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)", "H": "1,2,2,1", "c1": "0,1,0,0", "c2": "1"},
}


class GkmKxGUI:
    def __init__(self):
        self.root = tk.Tk()
        self.root.title("GKM edges  &  K_M . C   from tangent weights")
        self.root.geometry("1200x820")
        self._running = False
        self._last_result = None
        self._build()

    # ------------------------------------------------------------------ UI
    def _build(self):
        top = ttk.Frame(self.root, padding=8)
        top.pack(fill="x")

        ttk.Label(top, text="Mode:").pack(side="left")
        self.mode_var = tk.StringVar(value="P^n linear action")
        mode = ttk.Combobox(top, textvariable=self.mode_var, state="readonly",
                            width=24,
                            values=["P^n linear action", "Moduli M(r=2, c1, c2)"])
        mode.pack(side="left", padx=6)
        mode.bind("<<ComboboxSelected>>", lambda e: self._swap_mode())

        ttk.Label(top, text="very general weight xi:").pack(side="left", padx=(20, 3))
        self.xi_var = tk.StringVar(value="auto")
        ttk.Entry(top, textvariable=self.xi_var, width=18).pack(side="left")
        ttk.Label(top, text="(comma sep, or 'auto')", foreground="gray").pack(side="left", padx=4)

        # ---- swap-able parameter area
        self.param_holder = ttk.Frame(self.root, padding=(8, 0))
        self.param_holder.pack(fill="x")
        self._build_pn_panel()
        self._build_surface_panel()

        # ---- buttons
        btns = ttk.Frame(self.root, padding=8)
        btns.pack(fill="x")
        self.run_btn = ttk.Button(btns, text="Run analysis", command=self._run)
        self.run_btn.pack(side="left")
        ttk.Button(btns, text="Clear", command=self._clear).pack(side="left", padx=6)
        self.status_var = tk.StringVar(value="")
        ttk.Label(btns, textvariable=self.status_var, foreground="blue").pack(side="left", padx=10)

        # ---- flag strip
        flag = ttk.LabelFrame(self.root, text="Flags", padding=6)
        flag.pack(fill="x", padx=8)
        self.flag_vars = {}
        for key, text in [
            ("stop", "fixed pts complete?"),
            ("c1", "pairwise lin. indep."),
            ("c2", "finitely many fixed pts"),
            ("pal", "Betti palindromic"),
            ("pic", "rank Pic(M) = b_2"),
            ("kmt", "(-K_M)^dim M"),
            ("c3", "edges unique"),
            ("nk", "-K_M ample / nef"),
        ]:
            f = ttk.Frame(flag)
            f.pack(side="left", padx=7)
            v = tk.StringVar(value="-")
            self.flag_vars[key] = v
            ttk.Label(f, text=text, font=("Segoe UI", 9)).pack()
            ttk.Label(f, textvariable=v, font=("Consolas", 11, "bold")).pack()

        # ---- results: curve table + text log
        pan = ttk.Panedwindow(self.root, orient="vertical")
        pan.pack(fill="both", expand=True, padx=8, pady=6)

        tbl_frame = ttk.LabelFrame(pan, text="Invariant curves  C = closure(p_i p_j)  ~=  P^1", padding=4)
        cols = ("pi", "pj", "chi1", "degN", "KC", "xicheck")
        self.tree = ttk.Treeview(tbl_frame, columns=cols, show="headings", height=8)
        for c, w, txt in [
            ("pi", 150, "p_i"), ("pj", 150, "p_j"), ("chi1", 130, "chi_1"),
            ("degN", 90, "deg N_{C/M}"), ("KC", 90, "K_M . C"),
            ("xicheck", 220, "(1/chi_1) sum(chi'-chi)"),
        ]:
            self.tree.heading(c, text=txt)
            self.tree.column(c, width=w, anchor="center")
        vs = ttk.Scrollbar(tbl_frame, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=vs.set)
        vs.pack(side="right", fill="y")
        self.tree.pack(fill="both", expand=True)
        pan.add(tbl_frame, weight=1)

        log_frame = ttk.LabelFrame(pan, text="Report", padding=4)
        self.log = tk.Text(log_frame, font=("Consolas", 10), wrap="none", state="disabled")
        ly = ttk.Scrollbar(log_frame, orient="vertical", command=self.log.yview)
        lx = ttk.Scrollbar(log_frame, orient="horizontal", command=self.log.xview)
        self.log.configure(yscrollcommand=ly.set, xscrollcommand=lx.set)
        ly.pack(side="right", fill="y")
        lx.pack(side="bottom", fill="x")
        self.log.pack(fill="both", expand=True)
        pan.add(log_frame, weight=2)

        self._swap_mode()

    def _build_pn_panel(self):
        self.pn_panel = ttk.LabelFrame(self.param_holder, text="P^n linear action", padding=8)
        r = 0
        ttk.Label(self.pn_panel, text="Preset:").grid(row=r, column=0, sticky="e")
        self.pn_preset = tk.StringVar(value=list(PN_PRESETS)[0])
        cb = ttk.Combobox(self.pn_panel, textvariable=self.pn_preset, state="readonly",
                          width=42, values=list(PN_PRESETS))
        cb.grid(row=r, column=1, sticky="w", padx=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self._load_pn_preset())
        r += 1
        ttk.Label(self.pn_panel, text="torus rank r:").grid(row=r, column=0, sticky="e")
        self.pn_r = tk.StringVar(value="2")
        ttk.Entry(self.pn_panel, textvariable=self.pn_r, width=6).grid(row=r, column=1, sticky="w", padx=4)
        r += 1
        ttk.Label(self.pn_panel, text="characters on x_0..x_n:").grid(row=r, column=0, sticky="e")
        self.pn_weights = tk.StringVar()
        ttk.Entry(self.pn_panel, textvariable=self.pn_weights, width=70).grid(row=r, column=1, sticky="w", padx=4)
        r += 1
        ttk.Label(self.pn_panel,
                  text="format:  (a,b),(c,d),...   one r-tuple per homogeneous coordinate",
                  foreground="gray").grid(row=r, column=1, sticky="w", padx=4)
        self._load_pn_preset()

    def _build_surface_panel(self):
        self.surf_panel = ttk.LabelFrame(self.param_holder, text="Moduli M(r=2, c1, c2) on a smooth toric surface", padding=8)
        r = 0
        ttk.Label(self.surf_panel, text="Preset:").grid(row=r, column=0, sticky="e")
        self.surf_preset = tk.StringVar(value="dP7  c1=D3+D5, H=2D3+4D4+3D5")
        cb = ttk.Combobox(self.surf_panel, textvariable=self.surf_preset, state="readonly",
                          width=20, values=list(SURFACE_PRESETS))
        cb.grid(row=r, column=1, columnspan=3, sticky="w", padx=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self._load_surf_preset())
        r += 1
        ttk.Label(self.surf_panel, text="rays (ccw):").grid(row=r, column=0, sticky="e")
        self.surf_rays = tk.StringVar()
        ttk.Entry(self.surf_panel, textvariable=self.surf_rays, width=70).grid(row=r, column=1, columnspan=4, sticky="w", padx=4)
        r += 1
        ttk.Label(self.surf_panel, text="H (Pic basis D3..De):").grid(row=r, column=0, sticky="e")
        self.surf_H = tk.StringVar()
        ttk.Entry(self.surf_panel, textvariable=self.surf_H, width=18).grid(row=r, column=1, sticky="w", padx=4)
        ttk.Label(self.surf_panel, text="c1 (Pic basis):").grid(row=r, column=2, sticky="e")
        self.surf_c1 = tk.StringVar()
        ttk.Entry(self.surf_panel, textvariable=self.surf_c1, width=18).grid(row=r, column=3, sticky="w", padx=4)
        r += 1
        ttk.Label(self.surf_panel, text="c2:").grid(row=r, column=0, sticky="e")
        self.surf_c2 = tk.StringVar(value="1")
        ttk.Entry(self.surf_panel, textvariable=self.surf_c2, width=6).grid(row=r, column=1, sticky="w", padx=4)
        ttk.Label(self.surf_panel, text="stop search at:").grid(row=r, column=2, sticky="e")
        self.surf_mode = ModeSelector(self.surf_panel, lang="en")
        self.surf_mode.grid(row=r, column=3, columnspan=2, sticky="w", padx=4)
        r += 1
        ttk.Label(self.surf_panel,
                  text="fixed points = stable equivariant sheaves;  T_p M = Ext^1(E,E).  "
                       "Heavier c2 / more rays can take minutes.",
                  foreground="gray").grid(row=r, column=1, columnspan=4, sticky="w", padx=4)
        self._load_surf_preset()

    def _load_pn_preset(self):
        p = PN_PRESETS[self.pn_preset.get()]
        self.pn_r.set(str(p["r"]))
        self.pn_weights.set(p["weights"])

    def _load_surf_preset(self):
        p = SURFACE_PRESETS[self.surf_preset.get()]
        self.surf_rays.set(p["rays"])
        self.surf_H.set(p["H"])
        self.surf_c1.set(p["c1"])
        self.surf_c2.set(p["c2"])

    def _swap_mode(self):
        for w in self.param_holder.winfo_children():
            w.pack_forget()
        if self.mode_var.get().startswith("P^n"):
            self.pn_panel.pack(fill="x")
        else:
            self.surf_panel.pack(fill="x")

    # ------------------------------------------------------------- helpers
    def _append(self, text):
        self.log.config(state="normal")
        self.log.insert("end", text)
        self.log.see("end")
        self.log.config(state="disabled")

    def _clear(self):
        self.log.config(state="normal")
        self.log.delete("1.0", "end")
        self.log.config(state="disabled")
        for it in self.tree.get_children():
            self.tree.delete(it)
        for v in self.flag_vars.values():
            v.set("-")
        self.status_var.set("")

    def _parse_tuples(self, text):
        out = []
        for m in re.findall(r"\(([-0-9,\s]+)\)", text):
            out.append(tuple(int(x) for x in m.split(",")))
        return out

    def _get_xi(self, r):
        s = self.xi_var.get().strip()
        if not s or s == "auto":
            return default_general_weight(r)
        xi = tuple(int(x) for x in s.split(","))
        if len(xi) != r:
            raise ValueError(f"xi must have {r} components")
        return xi

    # --------------------------------------------------------------- run
    def _run(self):
        if self._running:
            return
        try:
            if self.mode_var.get().startswith("P^n"):
                job = self._prep_pn()
            else:
                job = self._prep_surface()
        except Exception as ex:
            messagebox.showerror("Input error", str(ex))
            return

        self._clear()
        self._running = True
        self.run_btn.config(state="disabled")
        self.status_var.set("running...")
        threading.Thread(target=self._work, args=(job,), daemon=True).start()

    def _prep_pn(self):
        r = int(self.pn_r.get())
        cols = self._parse_tuples(self.pn_weights.get())
        if not cols:
            raise ValueError("no characters given")
        for c in cols:
            if len(c) != r:
                raise ValueError(f"character {c} does not have r={r} components")
        xi = self._get_xi(r)
        return ("pn", dict(cols=cols, xi=xi))

    def _prep_surface(self):
        rays = self._parse_tuples(self.surf_rays.get())
        H = [int(x) for x in self.surf_H.get().split(",")]
        c1 = [int(x) for x in self.surf_c1.get().split(",")]
        c2 = int(self.surf_c2.get())
        mode, md = self.surf_mode.get()
        k = len(rays) - 2
        if len(H) != k or len(c1) != k:
            raise ValueError(f"H and c1 must have Pic rank = {k} entries")
        xi = self._get_xi(2)
        return ("surface", dict(rays=rays, H=H, c1=c1, c2=c2, md=md, mode=mode, xi=xi))

    def _work(self, job):
        kind, p = job
        buf = io.StringIO()
        ref_betti = None

        def log(*a):
            buf.write(" ".join(str(x) for x in a) + "\n")
            self.root.after(0, self._append, " ".join(str(x) for x in a) + "\n")

        try:
            if kind == "pn":
                fps = fixed_points_from_Pn(p["cols"])
                log(f"P^{len(p['cols'])-1}  with {len(p['cols'])} coordinate "
                    f"fixed points, torus rank {len(p['xi'])}")
            else:
                self.root.after(0, self.status_var.set, "enumerating stable sheaves...")

                def prog(msg):
                    self.root.after(0, self._append, "  " + msg + "\n")

                fps, extra = fixed_points_from_moduli(
                    p["rays"], p["H"], p["c1"], p["c2"],
                    max_delta=p["md"], progress_cb=prog, mode=p["mode"])
                log(f"betti = {extra['betti']}   expected dim = {extra['exp_dim']}"
                    f"   #loci = {extra['total_loci']}")
                ref_betti = extra["betti"]
                stop = extra["stop"]
                log(stop_line(stop, "en"))
                self.root.after(0, self.flag_vars["stop"].set, {
                    "bound": "PROVEN", "converged": "converged",
                    "not_converged": "TRUNCATED?", "fixed": "not checked",
                }[stop["reason"]])
                if not fps:
                    self.root.after(0, self.status_var.set, "done: M is empty"
                                    if stop["proven"] else
                                    "done: no fixed points found")
                    return
                self.root.after(0, self.status_var.set, "analysing...")

            res = analyze(fps, xi=p["xi"], log=log, ref_betti=ref_betti)
            if kind == "surface":
                log("\n" + stop_line(stop, "en"))
                if not stop["even"]:
                    from betti_bb import check_line
                    log(check_line(p["rays"], p["H"], p["c1"], p["c2"],
                                   ref_betti, "en"))
            self._last_result = res
            self.root.after(0, self._fill_flags_and_table, res)
            self.root.after(0, self.status_var.set, "done")
        except Exception as ex:
            self.root.after(0, self._append, "\nERROR: " + str(ex) + "\n" + traceback.format_exc())
            self.root.after(0, self.status_var.set, "error")
        finally:
            self._running = False
            self.root.after(0, lambda: self.run_btn.config(state="normal"))

    def _fill_flags_and_table(self, res):
        def yn(b):
            return "YES" if b else "NO"

        self.flag_vars["c1"].set(yn(res["check1"]))
        self.flag_vars["c2"].set(yn(res["check2"]))
        self.flag_vars["pal"].set(
            "-" if res.get("palindromic") is None else yn(res["palindromic"]))
        self.flag_vars["pic"].set(
            "-" if res.get("pic_rank") is None else str(res["pic_rank"]))
        self.flag_vars["kmt"].set(
            "-" if res.get("km_top") is None else str(res["km_top"]))
        if res["unique"] is None:
            self.flag_vars["c3"].set("n/a")
            self.flag_vars["nk"].set("n/a")
        else:
            self.flag_vars["c3"].set(yn(res["unique"]))
            mk = res["minusK"]
            self.flag_vars["nk"].set({
                "ample": "AMPLE", "nef": "NEF (not ample)",
                "not-nef": "NOT nef", "no-curves": "no curves",
            }.get(mk, str(mk)))

        for it in self.tree.get_children():
            self.tree.delete(it)
        for e in (res["edges"] or []):
            ni, nj = e["names"]
            self.tree.insert("", "end", values=(
                ni, nj,
                "(" + ",".join(map(str, e["chi"])) + ")",
                str(e["degN"]),
                str(e["KC"]),
                str(e["xi_val"]) if e["xi_val"] is not None else "?",
            ))

    def run(self):
        self.root.mainloop()


if __name__ == "__main__":
    GkmKxGUI().run()

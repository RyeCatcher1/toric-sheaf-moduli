"""
launcher_gui.py -- ventana principal: abre todas las herramientas del proyecto.

    python launcher_gui.py

La pestaña "Empezar aquí" tiene solo lo esencial (marcado con ★): comprobar
la instalación, el ejemplo guiado y las tres herramientas que cubren el flujo
completo  superficie -> cámaras -> puntos fijos -> Betti -> GKM / Fano.
El resto son herramientas auxiliares y versiones anteriores, agrupadas por tema.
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
import threading
import tkinter as tk
from tkinter import ttk, messagebox

from codeversion import tool_stamp, project_stamp
from mode_selector import LABELS, mode_from_label
from presets import PRESETS, DEFAULT_PRESET, parse_rays, format_rays

HERE = os.path.dirname(os.path.abspath(__file__))
M2_DIR = os.path.join(HERE, "m2")

# --- aspecto -----------------------------------------------------------------
if sys.platform == "win32":
    FONT = "Segoe UI"
elif sys.platform == "darwin":
    FONT = "Helvetica Neue"
else:
    FONT = "DejaVu Sans"
MONO = "Consolas" if sys.platform == "win32" else "Courier"

BG = "#f4f5f7"
CARD = "#ffffff"
BORDER = "#dfe3e8"
TEXT = "#1f2933"
MUTED = "#52606d"
FAINT = "#9aa5b1"
ACCENT = "#2f6fdf"
ACCENT_DARK = "#2457b3"

# importancia de cada herramienta: (franja lateral, etiqueta, color etiqueta)
LEVELS = {
    "core":   ("#2f6fdf", "★ PRINCIPAL",       "#2f6fdf"),
    "tool":   ("#9aa5b1", "auxiliar",          "#7b8794"),
    "legacy": ("#e4e7eb", "versión anterior",  "#9aa5b1"),
}
KINDS = {"gui": "ventana", "term": "terminal", "dialog": "con parámetros",
         "m2": "Macaulay2"}

PIPELINE = ["superficie X", "paredes y\ncámaras", "puntos fijos\n(Klyachko–Kool)",
            "Betti\n(Białynicki-Birula)", "grafo GKM\nFano · (−K)ⁿ"]

# campos comunes a los diálogos que enumeran puntos fijos (effective_bound.py)
MODE_FIELDS = [
    ("mode", "Parar la búsqueda en", LABELS["es"]["bound"],
     list(LABELS["es"].values())),
    ("md", "max Δ  (la cota lo ignora)", "4")]
MODE_NOTE = ("«cota demostrada» recorre hasta el máximo teórico de los Δᵢ: el "
             "resultado es completo.  «esperar convergencia» sube max Δ desde "
             "el valor dado hasta que el resultado no cambia (heurístico).  "
             "Cada resultado impreso dice cuál de los dos fue el caso.")


def mode_args(v):
    mode = mode_from_label(v["mode"])
    return ["--mode", mode] + ([] if mode == "bound"
                               else ["--max-delta", v["md"]])


class LauncherGUI:
    def __init__(self):
        self.root = tk.Tk()
        self.root.title("Moduli de haces tóricos — Launcher")
        self.root.geometry("860x740")
        self.root.minsize(700, 520)
        self.root.configure(bg=BG)
        self._scroll_canvases = []
        self._m2 = None                    # se busca al primer uso (WSL tarda)
        self._style()
        self._build_ui()

    # ------------------------------------------------------------------ layout
    def _style(self):
        st = ttk.Style(self.root)
        try:
            st.theme_use("clam")
        except tk.TclError:
            pass
        st.configure("TNotebook", background=BG, borderwidth=0)
        st.configure("TNotebook.Tab", font=(FONT, 10), padding=(11, 5),
                     background="#e4e7eb", foreground=MUTED)
        st.map("TNotebook.Tab",
               background=[("selected", CARD)],
               foreground=[("selected", TEXT)])
        st.configure("TFrame", background=BG)

    def _build_ui(self):
        head = tk.Frame(self.root, bg=BG)
        head.pack(fill="x", padx=22, pady=(16, 6))
        tk.Label(head, text="Moduli de haces de rango 2 sobre superficies tóricas",
                 font=(FONT, 16, "bold"), bg=BG, fg=TEXT, anchor="w").pack(fill="x")
        tk.Label(head, text="M_H(2, c₁, c₂) sobre una superficie tórica lisa "
                            "y proyectiva X, con c₁·H impar.",
                 font=(FONT, 10), bg=BG, fg=MUTED, anchor="w").pack(fill="x")

        nb = ttk.Notebook(self.root)
        nb.pack(fill="both", expand=True, padx=16, pady=(6, 4))
        self.root.bind_all("<MouseWheel>", self._on_mousewheel)
        self.root.bind_all("<Button-4>", self._on_mousewheel)
        self.root.bind_all("<Button-5>", self._on_mousewheel)

        self._tab_start(nb)
        self._tab_bundles(nb)
        self._tab_chambers(nb)
        self._tab_search(nb)
        self._tab_viz(nb)
        self._tab_m2(nb)

        _st, _n = project_stamp()
        tk.Label(self.root, text=f"código del proyecto: último cambio {_st}"
                                 f"   ({_n} scripts)",
                 anchor="e", bg=BG, fg=FAINT, font=(FONT, 8)
                 ).pack(fill="x", padx=20)
        self.status = tk.Label(self.root, text="Listo", anchor="w", bg="#e4e7eb",
                               fg=MUTED, font=(FONT, 9), padx=8, pady=3)
        self.status.pack(fill="x", side="bottom")

    # -------------------------------------------------------------- pestañas
    def _tab_start(self, nb):
        tab = self._scrollable_tab(nb, "★ Empezar aquí")

        box = tk.Frame(tab, bg="#eaf1fd", highlightbackground="#c5d7f7",
                       highlightthickness=1)
        box.pack(fill="x", padx=10, pady=(10, 4))
        tk.Label(box, text="El flujo de cálculo", font=(FONT, 10, "bold"),
                 bg="#eaf1fd", fg=ACCENT_DARK, anchor="w"
                 ).pack(fill="x", padx=12, pady=(8, 4))
        chain = tk.Frame(box, bg="#eaf1fd")
        chain.pack(fill="x", padx=12)
        for i, stage in enumerate(PIPELINE):
            if i:
                tk.Label(chain, text="→", font=(FONT, 11), bg="#eaf1fd",
                         fg=ACCENT_DARK).grid(row=0, column=2 * i - 1, padx=2)
            chain.columnconfigure(2 * i, weight=1, uniform="stage")
            tk.Label(chain, text=stage, font=(FONT, 8), bg=CARD, fg=TEXT,
                     justify="center", highlightbackground="#c5d7f7",
                     highlightthickness=1, padx=4, pady=4
                     ).grid(row=0, column=2 * i, sticky="nsew")
        tk.Label(box, text="Las herramientas ★ cubren el flujo entero. Las demás "
                           "pestañas son herramientas auxiliares, búsquedas y "
                           "versiones anteriores.",
                 font=(FONT, 9), bg="#eaf1fd", fg=MUTED, anchor="w",
                 justify="left", wraplength=760).pack(fill="x", padx=12, pady=(6, 9))

        self._section(tab, "1 · Comprobar que todo funciona")
        self._add_tool(tab, "Verificar la instalación",
            "Corre todas las autocomprobaciones (Python y, si está instalado, "
            "Macaulay2) y muestra una tabla PASS / FAIL.  Alrededor de un minuto; "
            "la primera vez algo más, porque llena la caché de puntos fijos.",
            lambda: self._terminal([sys.executable, "selftest_all.py"],
                                   "selftest_all.py"),
            script="selftest_all.py", level="core", kind="term")

        self._section(tab, "2 · Un ejemplo de principio a fin")
        self._add_tool(tab, "Ejemplo guiado: M es V₇ = Bl_pt P³  (Python)",
            "Seis pasos sobre Bl₂P², c₁ = (1,1,0), c₂ = 2, H = (1,3,1): superficie, "
            "dim M, cámaras exactas, puntos fijos y pesos de Ext¹, Betti, grafo GKM. "
            "Sale una 3-fold de Fano con ρ = 2, índice 2 y (−K)³ = 56.",
            lambda: self._terminal([sys.executable, "quickstart.py"], "quickstart.py"),
            script="quickstart.py", level="core", kind="term")
        self._add_tool(tab, "El mismo ejemplo en Macaulay2",
            "m2/quickstart.m2: los mismos seis pasos con el paquete "
            "ToricSheafModuli.  Necesita Macaulay2 (en Windows, dentro de WSL).",
            lambda: self._m2_script("quickstart.m2"),
            script="m2/quickstart.m2", level="core", kind="m2")

        self._section(tab, "3 · Las herramientas principales")
        self._add_tool(tab, "Informe completo: cámaras + GKM + puntos fijos",
            "Para entender un moduli de principio a fin.  Recorre TODAS las cámaras "
            "del cono amplio (paredes numéricas exhaustivas) y en cada una da P_t, "
            "Fano / índice / volumen por GKM y el detalle de cada punto fijo "
            "(A, Δ, patrón de rectas, pesos de Ext¹, n₊ / n₀).  PNG + JSON.",
            self._dlg_report, script="chamber_gkm_report.py", level="core",
            kind="dialog")
        self._add_tool(tab, "Números de Betti de M",
            "Superficie (preset o rayos), c₁, c₂ y la polarización H → polinomio "
            "de Poincaré por el ensamblaje de Białynicki-Birula, χ y control de "
            "palindromía.",
            lambda: self._gui("betti_gui.py"), script="betti_gui.py",
            level="core", kind="gui")
        self._add_tool(tab, "Grafo GKM y amplitud de −K_M",
            "Pesos tangentes en los puntos fijos → independencia 2 a 2, aristas "
            "χ ↔ −χ, K_M·C por curva invariante, −K_M amplio / nef, índice de "
            "Fano, (−K_M)^dim por Atiyah-Bott, ρ = b₂.  Modo Pⁿ y modo moduli.",
            lambda: self._gui("gkm_kx_gui.py"), script="gkm_kx_gui.py",
            level="core", kind="gui")

    def _tab_bundles(self, nb):
        tab = self._scrollable_tab(nb, "Haces")
        self._section(tab, "Un fibrado tórico concreto (filtraciones de Klyachko)")
        self._add_tool(tab, "Calculadora de haces tóricos",
            "Rayos + filtraciones de Klyachko + un divisor D → clases de Chern, "
            "estabilidad (estable / semiestable y el subespacio desestabilizante), "
            "H⁰/H¹/H² y χ(O(D)), y dibujo del abanico y del politopo P_D.",
            lambda: self._gui("toric_app.py"), script="toric_app.py",
            level="tool", kind="gui")
        self._add_tool(tab, "Explorador de fibrados en terminal",
            "Menú de texto para construir filtraciones de Klyachko, calcular "
            "Chern y estabilidad.  Guarda el historial de sesiones.",
            lambda: self._terminal([sys.executable, "toric_gui.py"], "toric_gui.py"),
            script="toric_gui.py", level="legacy", kind="term")
        self._add_tool(tab, "Búsqueda de fibrados estables sobre F_a",
            "Fibrados tóricos estables de rango 2 sobre Hirzebruch F_a con "
            "invariantes dados (parámetros de Kool).",
            lambda: self._gui("search_gui.py"), script="search_gui.py",
            level="legacy", kind="gui")

    def _tab_chambers(self, nb):
        tab = self._scrollable_tab(nb, "Cámaras")
        self._add_tool(tab, "Paredes numéricas exhaustivas",
            "Enumeración EXHAUSTIVA de las paredes de tipo (r, c₁, c₂) con la cota "
            "de Hodge (Fincke-Pohst): cono nef, Δ_Bog, condiciones (W1)(W2)(W3), "
            "ξ², aristas cruzadas.  Incluye --selftest (rápido contra fuerza bruta).",
            self._dlg_numwalls, script="numerical_walls_v2.py", level="tool",
            kind="dialog")
        self._add_tool(tab, "Cámaras con detalle de fibrados (gráfica)",
            "Paredes y cámaras del cono amplio con un dibujo (ρ = 2 o 3) y los "
            "fibrados de cada cámara; usa las paredes exhaustivas.  JSON + PNG.",
            self._dlg_chambers, script="chambers_general.py", level="tool",
            kind="dialog")
        self._add_tool(tab, "Plot detallado a partir de un JSON",
            "Lee un JSON de cámaras (de la herramienta anterior) y dibuja el cono "
            "con el detalle de los fibrados de cada cámara.",
            self._dlg_plot_detail, script="plot_chambers_detail.py",
            level="tool", kind="dialog")
        self._add_tool(tab, "Rejilla de cámaras (dim 2, ρ = 3)",
            "Imagen 10×10 de conos amplios identificando el moduli en cada región.",
            lambda: self._terminal([sys.executable, "grid_chambers.py"],
                                   "grid_chambers.py"),
            script="grid_chambers.py", level="legacy", kind="term")

    def _tab_search(self, nb):
        tab = self._scrollable_tab(nb, "Búsquedas")
        self._add_tool(tab, "Búsqueda por criterios",
            "Moduli con propiedades pedidas: dimensión, número de cámaras, "
            "números de Betti, superficie base…  Genera el plot detallado.",
            lambda: self._gui("search_moduli_gui.py"), script="search_moduli_gui.py",
            level="tool", kind="gui")
        self._add_tool(tab, "Búsqueda masiva: dim 3 y −K_M amplio",
            "Superficies base + extras y minutos por superficie: c₂ = (c₁² + 6)/4, "
            "un H por cámara con c₁·H impar; registra nef / amplitud, (−K_M)³, "
            "ρ e índice en km3_ample.csv / json.",
            lambda: self._gui("search_km3_gui.py"), script="search_km3_gui.py",
            level="tool", kind="gui")
        self._add_tool(tab, "dim 3 con muchas cámaras (superficies generales)",
            "Moduli de dimensión 3 con ≥ 3 cámaras no vacías.",
            lambda: self._terminal([sys.executable, "search_dim3_general.py"],
                                   "search_dim3_general.py"),
            script="search_dim3_general.py", level="legacy", kind="term")
        self._add_tool(tab, "dim 3 con muchas cámaras sobre F_a",
            "Lo mismo, restringido a superficies de Hirzebruch.",
            lambda: self._terminal([sys.executable, "search_dim3_Fa.py"],
                                   "search_dim3_Fa.py"),
            script="search_dim3_Fa.py", level="legacy", kind="term")

    def _tab_viz(self, nb):
        tab = self._scrollable_tab(nb, "Visualización")
        self._add_tool(tab, "Visor de puntos fijos del moduli",
            "Recorre los puntos fijos de M(2, c₁, c₂) en cualquier superficie: "
            "tablas de intersección por cono, singularidades, datos de Ext¹ y "
            "contribución a Betti.  ← → cambia de haz, ↑ ↓ de capa d.",
            self._dlg_moduli_viewer, script="moduli_viewer_general.py",
            level="tool", kind="dialog")
        self._add_tool(tab, "Visor de singularidades sobre P²",
            "Configuraciones de singularidades y tablas de E-intersección "
            "sobre P² (la primera versión del proyecto).",
            self._dlg_viewer_p2, script="calculo_numeros_de_betti/viewer_gui.py",
            level="legacy", kind="dialog")

    def _tab_m2(self, nb):
        tab = self._scrollable_tab(nb, "Macaulay2")
        tk.Label(tab, text="El paquete ToricSheafModuli (m2/) porta a Macaulay2 la "
                           "superficie, las cámaras exactas, el ensamblaje BB, GKM y "
                           "la localización; la enumeración de puntos fijos se lee "
                           "del lado Python.  En Windows se usa Macaulay2 dentro de WSL.",
                 font=(FONT, 9), bg=BG, fg=MUTED, anchor="w", justify="left",
                 wraplength=760).pack(fill="x", padx=14, pady=(10, 2))
        self._add_tool(tab, "Ejemplo guiado (V₇)",
            "m2/quickstart.m2: los seis pasos de quickstart.py en notación M2.",
            lambda: self._m2_script("quickstart.m2"),
            script="m2/quickstart.m2", level="core", kind="m2")
        self._add_tool(tab, "Recorrido de las cinco capas",
            "m2/demo.m2: superficie, cámaras, polígonos y ensamblaje BB, GKM con "
            "un caso ambiguo, y componentes fijas de dimensión positiva.",
            lambda: self._m2_script("demo.m2"),
            script="m2/demo.m2", level="tool", kind="m2")
        self._add_tool(tab, "Tests del paquete",
            "m2/run_tests.m2: 5 bloques TEST y 192 comprobaciones contra valores "
            "calculados por el Python (m2_fixtures.m2).",
            lambda: self._m2_script("run_tests.m2"),
            script="m2/run_tests.m2", level="tool", kind="m2")

    # ------------------------------------------------------------- piezas UI
    def _scrollable_tab(self, nb, text):
        """Pestaña cuyo contenido se desplaza con la rueda del ratón."""
        outer = ttk.Frame(nb)
        nb.add(outer, text=f" {text} ")
        canvas = tk.Canvas(outer, bg=BG, highlightthickness=0)
        vsb = ttk.Scrollbar(outer, orient="vertical", command=canvas.yview)
        canvas.configure(yscrollcommand=vsb.set)
        vsb.pack(side="right", fill="y")
        canvas.pack(side="left", fill="both", expand=True)
        inner = tk.Frame(canvas, bg=BG)
        win = canvas.create_window((0, 0), window=inner, anchor="nw")
        inner.bind("<Configure>",
                   lambda e: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.bind("<Configure>",
                    lambda e: canvas.itemconfigure(win, width=e.width))
        self._scroll_canvases.append(canvas)
        return inner

    def _on_mousewheel(self, event):
        """Desplaza la pestaña sobre la que está el puntero."""
        if getattr(event, "num", None) == 4:
            step = -1
        elif getattr(event, "num", None) == 5:
            step = 1
        else:
            step = int(-event.delta / 120) or (-1 if event.delta > 0 else 1)
        w = self.root.winfo_containing(event.x_root, event.y_root)
        while w is not None:
            if w in self._scroll_canvases:
                w.yview_scroll(step, "units")
                return
            w = getattr(w, "master", None)

    def _section(self, parent, text):
        tk.Label(parent, text=text.upper(), font=(FONT, 8, "bold"), bg=BG,
                 fg=FAINT, anchor="w").pack(fill="x", padx=14, pady=(12, 0))

    def _add_tool(self, parent, title, description, command, script=None,
                  level="tool", kind="gui"):
        """Una tarjeta.  La franja de la izquierda y la etiqueta dicen cuán
        central es la herramienta; el pie, qué script abre y la fecha de su
        última modificación (para ver si se está usando lo último)."""
        stripe, tag, tag_fg = LEVELS[level]
        card = tk.Frame(parent, bg=CARD, highlightbackground=BORDER,
                        highlightthickness=1)
        card.pack(fill="x", padx=10, pady=5)
        tk.Frame(card, bg=stripe, width=5).pack(side="left", fill="y")

        btn = tk.Button(card, text="Abrir", command=command, cursor="hand2",
                        font=(FONT, 9, "bold"), relief="flat", padx=16, pady=5,
                        bd=0)
        if level == "core":
            btn.configure(bg=ACCENT, fg="white", activebackground=ACCENT_DARK,
                          activeforeground="white")
        else:
            btn.configure(bg="#e4e7eb", fg=TEXT, activebackground="#cbd2d9")
        btn.pack(side="right", padx=12)

        body = tk.Frame(card, bg=CARD)
        body.pack(side="left", fill="both", expand=True, padx=(12, 6), pady=9)
        row = tk.Frame(body, bg=CARD)
        row.pack(fill="x")
        tk.Label(row, text=title, font=(FONT, 11, "bold"), bg=CARD, fg=TEXT,
                 anchor="w").pack(side="left")
        tk.Label(row, text=tag, font=(FONT, 8, "bold"), bg=CARD, fg=tag_fg
                 ).pack(side="left", padx=(10, 0))
        tk.Label(row, text=KINDS[kind], font=(FONT, 8), bg=CARD, fg=FAINT
                 ).pack(side="left", padx=(8, 0))
        desc = tk.Label(body, text=description, font=(FONT, 9), bg=CARD,
                        fg=MUTED, anchor="w", justify="left", wraplength=600)
        desc.pack(fill="x", pady=(2, 0))
        body.bind("<Configure>",
                  lambda e, d=desc: d.configure(wraplength=max(e.width - 10, 200)))
        if script:
            stamp = tool_stamp(script) if script.endswith(".py") else ""
            foot = f"{script}" + (f"   ·   código: {stamp}" if stamp else "")
            tk.Label(body, text=foot, font=(MONO, 8), bg=CARD, fg=FAINT,
                     anchor="w").pack(fill="x", pady=(4, 0))

    # ------------------------------------------------------------ lanzadores
    def _say(self, text):
        self.status.config(text=text)
        self.root.update_idletasks()

    def _gui(self, script_or_cmd, label=None):
        """Abre una herramienta con ventana propia (sin terminal).

        Vigila al proceso hijo: si muere con error -- al arrancar o mas
        tarde -- ensena las ultimas lineas de su error y ofrece reabrirlo en
        una terminal.  Antes se anunciaba "abierto" en cuanto el proceso
        ARRANCABA, aunque muriera al importar una decima de segundo despues,
        y el error no se veia en ningun sitio.  La salida de error del hijo
        se sigue copiando a la consola del lanzador, si la tiene.
        """
        cmd = ([sys.executable, script_or_cmd] if isinstance(script_or_cmd, str)
               else script_or_cmd)
        label = label or os.path.basename(cmd[1])
        try:
            proc = subprocess.Popen(cmd, cwd=HERE, stderr=subprocess.PIPE)
        except Exception as e:                              # noqa: BLE001
            messagebox.showerror("Error", f"No se pudo abrir {label}:\n{e}")
            self._say("Error")
            return
        tail = []

        def _drain():
            # vaciar la tuberia SIN PARAR (si se llena, el hijo se bloquea)
            # y copiarla a la consola del lanzador si la hay
            for raw in proc.stderr:
                line = raw.decode("utf-8", "replace")
                tail.append(line)
                del tail[:-200]
                if sys.stderr is not None:
                    try:
                        sys.stderr.write(line)
                        sys.stderr.flush()
                    except Exception:                       # noqa: BLE001
                        pass

        th = threading.Thread(target=_drain, daemon=True)
        th.start()
        self._say(f"abriendo {label}...")
        self._watch_child(proc, th, tail, label, cmd, 0, False)

    def _watch_child(self, proc, th, tail, label, cmd, waited_ms, announced):
        """Sondea al hijo sin bloquear la ventana del lanzador."""
        rc = proc.poll()
        if rc is None:
            if not announced and waited_ms >= 2500:
                self._say(f"{label} abierto")       # una sola vez
                announced = True
            step = 250 if waited_ms < 2500 else 1000
            self.root.after(step, lambda: self._watch_child(
                proc, th, tail, label, cmd, waited_ms + step, announced))
            return
        th.join(timeout=1.0)                        # recoger lo ultimo
        if rc == 0:
            if not announced:
                self._say(f"{label} terminó")
            return
        self._say(f"{label} falló (código {rc})")
        msg = "".join(tail[-25:]).strip() or "(no escribió ningún error)"
        if messagebox.askyesno(
                f"{label} se cerró con un error",
                f"{msg}\n\n¿Abrirlo en una terminal para ver la salida "
                "completa?"):
            self._terminal(cmd, label)

    def _terminal(self, cmd, label, cwd=HERE):
        """Corre `cmd` en una terminal nueva que queda abierta al terminar."""
        try:
            if sys.platform == "win32":
                # cmd /k "<línea>": cmd quita solo las comillas exteriores, así
                # que los argumentos con espacios o comillas llegan intactos.
                line = subprocess.list2cmdline(cmd)
                subprocess.Popen(f'cmd /k "{line}"', cwd=cwd,
                                 creationflags=subprocess.CREATE_NEW_CONSOLE)
            elif sys.platform == "darwin":
                import shlex
                line = f"cd {shlex.quote(cwd)} && {shlex.join(cmd)}"
                script = line.replace("\\", "\\\\").replace('"', '\\"')
                subprocess.Popen(["osascript", "-e",
                                  f'tell application "Terminal" to do script "{script}"'])
            else:
                import shlex
                import shutil
                line = f"{shlex.join(cmd)}; exec bash"
                for term in ("x-terminal-emulator", "gnome-terminal", "konsole", "xterm"):
                    if shutil.which(term):
                        args = ([term, "--", "bash", "-c", line] if term == "gnome-terminal"
                                else [term, "-e", "bash", "-c", line])
                        subprocess.Popen(args, cwd=cwd)
                        break
                else:                      # sin emulador: salida a esta terminal
                    subprocess.Popen(cmd, cwd=cwd)
            self._say(f"{label} lanzado en una terminal")
        except Exception as e:                              # noqa: BLE001
            messagebox.showerror("Error", f"No se pudo lanzar {label}:\n{e}")
            self._say("Error")

    def _m2_script(self, script):
        """Corre m2/<script> con Macaulay2 (nativo, o dentro de WSL)."""
        if self._m2 is None:
            self._say("Buscando Macaulay2…")
            from selftest_all import m2_command
            self._m2 = m2_command() or False
        if not self._m2:
            messagebox.showinfo(
                "Macaulay2 no encontrado",
                "No se encontró el ejecutable M2"
                + (" ni en Windows ni dentro de WSL" if sys.platform == "win32" else "")
                + ".\n\nInstalación: ver la sección «Macaulay2» del README.\n"
                  "En Windows (WSL / Ubuntu):\n"
                  "    sudo apt-get install macaulay2")
            self._say("Macaulay2 no encontrado")
            return
        exe, cwd = self._m2
        self._terminal(exe + ["--script", script], f"m2/{script}", cwd=cwd)

    # --------------------------------------------------------------- diálogos
    def _dialog(self, title, fields, build_cmd, checks=(), note=None,
                presets=True, run_label="Correr", extra=None):
        """Formulario común a todas las herramientas con parámetros.

        fields : [(clave, etiqueta, valor inicial[, lista de opciones])]
        checks : [(clave, etiqueta, valor inicial)]
        build_cmd(valores) -> se llama al pulsar `run_label`.
        Con presets=True, el combo rellena rays / c1 / c2 / H desde presets.py.
        """
        win = tk.Toplevel(self.root)
        win.title(title)
        win.configure(bg=BG, padx=16, pady=12)
        win.transient(self.root)
        win.resizable(True, False)
        frm = tk.Frame(win, bg=BG)
        frm.pack(fill="x")
        frm.columnconfigure(1, weight=1)
        vars_ = {}
        r = 0
        if presets:
            pre = tk.StringVar(value=DEFAULT_PRESET)
            note_var = tk.StringVar(value=PRESETS[DEFAULT_PRESET]["note"])
            tk.Label(frm, text="Superficie (preset)", bg=BG, fg=TEXT,
                     font=(FONT, 9, "bold"), anchor="w").grid(row=r, column=0,
                                                             sticky="w", pady=3)
            cb = ttk.Combobox(frm, textvariable=pre, state="readonly",
                              values=list(PRESETS), width=30)
            cb.grid(row=r, column=1, sticky="we", pady=3)
            r += 1
            tk.Label(frm, textvariable=note_var, bg=BG, fg=MUTED, font=(FONT, 8),
                     anchor="w", justify="left", wraplength=420
                     ).grid(row=r, column=1, sticky="we", pady=(0, 6))
            r += 1
        for spec in fields:
            key, label, default = spec[:3]
            v = tk.StringVar(value=default)
            vars_[key] = v
            tk.Label(frm, text=label, bg=BG, fg=TEXT, font=(FONT, 9), anchor="w"
                     ).grid(row=r, column=0, sticky="w", padx=(0, 10), pady=3)
            if len(spec) > 3:
                w = ttk.Combobox(frm, textvariable=v, values=spec[3],
                                 state="readonly", width=22)
                w.grid(row=r, column=1, sticky="w", pady=3)
            else:
                w = tk.Entry(frm, textvariable=v, font=(MONO, 9), relief="solid",
                             bd=1, width=46)
                w.grid(row=r, column=1, sticky="we", pady=3)
            r += 1
        if presets:
            def on_preset(*_):
                p = PRESETS[pre.get()]
                for k in ("rays", "c1", "c2", "H"):
                    if k in vars_:
                        vars_[k].set(p[k])
                note_var.set(p["note"])
            cb.bind("<<ComboboxSelected>>", on_preset)
            on_preset()
        cvars = {}
        if checks:
            cf = tk.Frame(win, bg=BG)
            cf.pack(fill="x", pady=(6, 0))
            for key, label, default in checks:
                cvars[key] = tk.BooleanVar(value=default)
                tk.Checkbutton(cf, text=label, variable=cvars[key], bg=BG,
                               activebackground=BG, font=(FONT, 9)
                               ).pack(side="left", padx=(0, 12))
        if note:
            tk.Label(win, text=note, bg=BG, fg=MUTED, font=(FONT, 8), anchor="w",
                     justify="left", wraplength=480).pack(fill="x", pady=(8, 0))

        def go():
            vals = {k: v.get().strip() for k, v in vars_.items()}
            vals.update({k: v.get() for k, v in cvars.items()})
            win.destroy()
            build_cmd(vals)

        bf = tk.Frame(win, bg=BG)
        bf.pack(fill="x", pady=(12, 0))
        tk.Button(bf, text=run_label, command=go, bg=ACCENT, fg="white",
                  activebackground=ACCENT_DARK, activeforeground="white",
                  font=(FONT, 10, "bold"), relief="flat", padx=18, pady=5,
                  cursor="hand2").pack(side="right")
        if extra:
            label, fn = extra
            tk.Button(bf, text=label, command=lambda: (win.destroy(), fn()),
                      bg="#e4e7eb", fg=TEXT, relief="flat", font=(FONT, 9),
                      padx=12, pady=5).pack(side="right", padx=8)
        return win

    def _dlg_report(self):
        def run(v):
            cmd = [sys.executable, "chamber_gkm_report.py", "--rays", v["rays"],
                   "--c1", v["c1"], "--c2", v["c2"], *mode_args(v)]
            if v["show"]:
                cmd.append("--show")
            self._terminal(cmd, "chamber_gkm_report.py")
        self._dialog("Informe completo — parámetros",
                     [("rays", "Rayos  (1,0),(0,1),…", ""),
                      ("c1", "c₁  (base de Pic {D3..De})", ""),
                      ("c2", "c₂", ""), *MODE_FIELDS],
                     run, checks=[("show", "Abrir la imagen al terminar", True)],
                     note="Las cámaras salen EXACTAS de las paredes numéricas (cota "
                          "de Hodge) + un LP racional por cámara: sin caja ni "
                          "rejilla.  Recorre todas, así que puede tardar.\n"
                          + MODE_NOTE)

    def _dlg_chambers(self):
        def run(v):
            cmd = [sys.executable, "chambers_general.py", "--rays", v["rays"],
                   "--c1", v["c1"], "--c2", v["c2"], *mode_args(v),
                   "--name", v["name"], "--walls", "v2"]
            if v["open"]:
                cmd.append("--open")
            self._terminal(cmd, "chambers_general.py")
        self._dialog("Cámaras con detalle de fibrados — parámetros",
                     [("rays", "Rayos  (1,0),(0,1),…", ""),
                      ("c1", "c₁  (base de Pic)", ""),
                      ("c2", "c₂", ""),
                      *MODE_FIELDS,
                      ("name", "Nombre (para los archivos)", "caso1")],
                     run, checks=[("open", "Abrir las imágenes al terminar", True)],
                     note=MODE_NOTE)

    def _dlg_numwalls(self):
        def run(v):
            cmd = [sys.executable, "numerical_walls_v2.py", "--rays", v["rays"],
                   "--c1", v["c1"], "--c2", v["c2"], "--method", v["method"]]
            if v["costa"]:
                cmd.append("--costa")
            if v["plot"]:
                cmd += ["--plot", "numerical_walls_v2.png"]
                if v["show"]:
                    cmd.append("--show")
            self._terminal(cmd, "numerical_walls_v2.py")
        self._dialog("Paredes numéricas exhaustivas — parámetros",
                     [("rays", "Rayos  (1,0),(0,1),…", ""),
                      ("c1", "c₁  (base de Pic)", ""),
                      ("c2", "c₂", ""),
                      ("method", "Método", "both", ["fast", "brute", "both"])],
                     run,
                     checks=[("costa", "--costa", False), ("plot", "dibujar", True),
                             ("show", "abrir imagen", True)],
                     extra=("--selftest", lambda: self._terminal(
                         [sys.executable, "numerical_walls_v2.py", "--selftest"],
                         "numerical_walls_v2.py --selftest")))

    def _dlg_moduli_viewer(self):
        def run(v):
            rays = format_rays(parse_rays(v["rays"]))
            cmd = [sys.executable, "moduli_viewer_general.py", f"--rays={rays}",
                   f"--c1={v['c1']}", "--c2", v["c2"], f"--H={v['H']}",
                   *mode_args(v)]
            self._terminal(cmd, "moduli_viewer_general.py")
        self._dialog("Visor de puntos fijos — parámetros",
                     [("rays", "Rayos  (1,0),(0,1),…", ""),
                      ("c1", "c₁  (base de Pic)", ""),
                      ("c2", "c₂", ""),
                      ("H", "H  (base de Pic)", ""),
                      *MODE_FIELDS],
                     run, run_label="Calcular y mostrar", note=MODE_NOTE)

    def _dlg_viewer_p2(self):
        def run(v):
            cmd = [sys.executable, "calculo_numeros_de_betti/viewer_gui.py",
                   "--bundle", v["bundle"], "--d", v["d"]]
            if v["D"]:
                cmd += ["--D", v["D"]]
            self._gui(cmd, "viewer_gui.py")
        self._dialog("Visor de singularidades sobre P² — parámetros",
                     [("bundle", "Fibrado  (M3, M7_221, M11_332, …)", "M3"),
                      ("d", "Profundidad de la singularidad d", "1"),
                      ("D", "Discriminante objetivo D (opcional)", "")],
                     run, presets=False, run_label="Abrir visor")

    def _dlg_plot_detail(self):
        from tkinter import filedialog
        path = filedialog.askopenfilename(
            title="Elegir un JSON de cámaras", filetypes=[("JSON", "*.json")],
            initialdir=os.path.join(HERE, "plots"))
        if not path:
            return
        self._say(f"Generando plot de {os.path.basename(path)}…")
        try:
            result = subprocess.run([sys.executable, "plot_chambers_detail.py", path],
                                    capture_output=True, text=True, timeout=60,
                                    cwd=HERE)
            if result.returncode == 0:
                self._say(result.stdout.strip().splitlines()[-1]
                          if result.stdout.strip() else "Listo")
                messagebox.showinfo("Listo", result.stdout.strip() or "Listo")
            else:
                messagebox.showerror("Error", result.stderr)
                self._say("Error")
        except Exception as e:                              # noqa: BLE001
            messagebox.showerror("Error", str(e))

    def run(self):
        self.root.mainloop()


if __name__ == "__main__":
    LauncherGUI().run()

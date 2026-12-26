"""
mode_selector.py -- el selector "cuándo parar la búsqueda" que comparten las
ventanas: cota demostrada / esperar convergencia / max Δ fijo.
Ver effective_bound.py para lo que significa cada modo.
"""
import tkinter as tk
from tkinter import ttk

from effective_bound import MODES

LABELS = {
    "es": {"bound": "cota demostrada", "converge": "esperar convergencia",
           "fixed": "max Δ fijo"},
    "en": {"bound": "proven bound", "converge": "wait for convergence",
           "fixed": "fixed max Δ"},
}
MD_LABEL = {
    "es": {"bound": "(max Δ lo pone la cota)", "converge": "max Δ inicial:",
           "fixed": "max Δ:"},
    "en": {"bound": "(max Δ set by the bound)", "converge": "starting max Δ:",
           "fixed": "max Δ:"},
}


def mode_from_label(label, lang="es"):
    return next(m for m in MODES if LABELS[lang][m] == label)


class ModeSelector(ttk.Frame):
    """Desplegable de modo + casilla de max Δ (apagada en modo cota).

    get() -> (mode, max_delta)."""

    def __init__(self, parent, lang="es", mode="bound", max_delta=4, **kw):
        super().__init__(parent, **kw)
        self.lang = lang
        self.mode_var = tk.StringVar(value=LABELS[lang][mode])
        self.md_var = tk.StringVar(value=str(max_delta))
        cb = ttk.Combobox(self, textvariable=self.mode_var, state="readonly",
                          width=21, values=[LABELS[lang][m] for m in MODES])
        cb.pack(side="left")
        cb.bind("<<ComboboxSelected>>", self._sync)
        self.md_label = ttk.Label(self)
        self.md_label.pack(side="left", padx=(10, 3))
        self.md_entry = ttk.Entry(self, textvariable=self.md_var, width=5)
        self.md_entry.pack(side="left")
        self._sync()

    def _sync(self, *_):
        mode = mode_from_label(self.mode_var.get(), self.lang)
        self.md_label.config(text=MD_LABEL[self.lang][mode])
        self.md_entry.config(state="disabled" if mode == "bound" else "normal")

    def set(self, mode):
        self.mode_var.set(LABELS[self.lang][mode])
        self._sync()

    def get(self):
        mode = mode_from_label(self.mode_var.get(), self.lang)
        return mode, (4 if mode == "bound" else int(self.md_var.get()))

    def cli_args(self):
        mode, md = self.get()
        return ["--mode", mode] + ([] if mode == "bound"
                                   else ["--max-delta", str(md)])

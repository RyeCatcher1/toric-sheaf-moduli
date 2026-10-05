"""
progress_eta.py -- tiny progress / ETA printer for the long loops.

    p = Progress(total, "Ext^1")
    for item in items:
        ...
        p.step()
    p.finish()

Prints at most every `every` seconds (and always at the start and the end):

    [Ext^1] 1234/3458 ( 35.7%)  elapsed 2m41s  ETA 4m50s  (7.66/s)

The ETA is the plain average rate so far, so it is only an estimate: items
are not all equally expensive (bigger torsion configs cost more).

    with stage("T5 boundary matching"):
        ...

prints the stage name when it starts and how long it took when it ends, so a
phase that prints nothing on its own is still visibly alive.
"""
import sys
import time
from contextlib import contextmanager


def fmt_dt(s):
    s = int(round(max(s, 0)))
    if s < 60:
        return f"{s}s"
    m, s = divmod(s, 60)
    if m < 60:
        return f"{m}m{s:02d}s"
    h, m = divmod(m, 60)
    return f"{h}h{m:02d}m"


class Progress:
    def __init__(self, total, label="", every=10.0, cb=None, stream=None):
        self.total = max(int(total), 0)
        self.label = label
        self.every = every
        self.cb = cb
        self.stream = stream or sys.stdout
        self.done = 0
        self.t0 = time.time()
        self.last = 0.0
        self._emit()

    def step(self, n=1, note=""):
        self.done += n
        if time.time() - self.last >= self.every:
            self._emit(note)

    def finish(self, note="done"):
        self._emit(note)

    def _emit(self, note=""):
        now = time.time()
        self.last = now
        el = now - self.t0
        if self.total:
            pct = 100.0 * self.done / self.total
            if self.done:
                rate = self.done / el if el > 0 else 0.0
                eta = fmt_dt(el / self.done * (self.total - self.done))
            else:
                rate, eta = 0.0, "?"
            msg = (f"[{self.label}] {self.done}/{self.total} ({pct:5.1f}%)  "
                   f"elapsed {fmt_dt(el)}  ETA {eta}  ({rate:.2f}/s)")
        else:
            msg = f"[{self.label}] {self.done} done  elapsed {fmt_dt(el)}"
        if note:
            msg += f"  {note}"
        print("  " + msg, file=self.stream, flush=True)
        if self.cb:
            try:
                self.cb(msg)
            except Exception:                     # noqa: BLE001
                pass


@contextmanager
def stage(name, stream=None):
    stream = stream or sys.stdout
    t0 = time.time()
    print(f"  >> {name} ...", file=stream, flush=True)
    try:
        yield
    finally:
        print(f"  << {name}  ({fmt_dt(time.time() - t0)})", file=stream,
              flush=True)

"""
codeversion.py -- de qué versión del código estamos hablando.

Cada herramienta del launcher muestra la fecha de última modificación de SU
script (y de sus dependencias directas), para saber de un vistazo si está
usando lo último que se implementó o una versión vieja.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import os
from datetime import datetime

HERE = os.path.dirname(os.path.abspath(__file__))

# dependencias que importan para saber si una herramienta está "al día"
CORE = ["betti_general.py", "moduli_viewer_general.py", "betti_bb.py",
        "gkm_kx.py", "numerical_walls_v2.py", "polygon_space.py",
        "loci_cache.py", "presets.py"]


def _mtime(path):
    try:
        return os.path.getmtime(path if os.path.isabs(path)
                                else os.path.join(HERE, path))
    except OSError:
        return 0.0


def last_modified(paths):
    ts = max([_mtime(p) for p in paths] or [0.0])
    return datetime.fromtimestamp(ts) if ts else None


def stamp(paths, fmt="%Y-%m-%d %H:%M"):
    d = last_modified(paths)
    return d.strftime(fmt) if d else "?"


def tool_stamp(script, extra=()):
    """Fecha del script y de las dependencias core que realmente usa."""
    return stamp([script] + list(extra) + CORE)


def project_stamp():
    """Fecha del archivo .py más reciente de todo el proyecto, y cuántos hay."""
    files = [os.path.join(HERE, f) for f in os.listdir(HERE) if f.endswith(".py")]
    return stamp(files), len(files)


def is_from_today(script, extra=()):
    d = last_modified([script] + list(extra) + CORE)
    return bool(d) and d.date() == datetime.now().date()


if __name__ == "__main__":
    s, n = project_stamp()
    print(f"proyecto: {n} scripts, último cambio {s}")
    for f in sorted(os.listdir(HERE)):
        if f.endswith(".py"):
            print(f"   {f:38s} {stamp([f])}")

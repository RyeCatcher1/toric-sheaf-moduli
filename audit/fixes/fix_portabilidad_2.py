"""
fix_portabilidad_2.py -- segunda tanda de arreglos para que el codigo corra.

Corre SIEMPRE en seco salvo que se pase --apply.  En seco imprime el diff
unificado de cada fichero que tocaria, y no escribe nada.

    python audit/fixes/fix_portabilidad_2.py            # en seco: diffs
    python audit/fixes/fix_portabilidad_2.py --apply    # escribe

QUE ARREGLA

 (3) launcher_gui.py -- el lanzador anunciaba "abierto" en cuanto el proceso
     hijo ARRANCABA, aunque muriera al importar una decima de segundo despues,
     y su error no se veia en ningun sitio.  Ahora vigila al hijo: si muere
     con error (al arrancar o mas tarde) ensena las ultimas lineas de su error
     y ofrece reabrirlo en una terminal.  Su salida de error se sigue copiando
     a la consola del lanzador, si la tiene, asi que nada se pierde.

 (4a) test_toric_stability.py -- importaba check_destabilizing, que vive en
     una subcarpeta, sin anadirla a sys.path: pytest no podia ni recoger el
     fichero y caia la suite entera.

 (4b) scripts que imprimen no-ASCII sin un reconfigure(encoding=...) REAL.
     La tanda anterior solo miro ficheros con __main__ y se salto los que
     contenian la palabra "reconfigure" aunque fuese solo
     reconfigure(line_buffering=True).  Medido: 8 con __main__ y ese
     reconfigure, 29 scripts planos con el, 30 scripts planos sin nada.
     Todos revientan con UnicodeEncodeError cuando la salida va redirigida.
     Se les inserta el mismo guardia de UTF-8 que ya llevan los demas.

 (4c) check_portability.py -- daba por protegido cualquier fichero que
     contuviera la PALABRA "reconfigure" (aunque fuese solo
     reconfigure(line_buffering=True), que no toca la codificacion) y solo
     miraba ficheros con __main__.  Por eso decia TODO OK sin estarlo.  Ahora
     exige un reconfigure(... encoding=...) real y considera script a todo
     fichero con codigo ejecutable en su nivel superior.

Todo cambio es por sustitucion EXACTA: si el texto ancla no aparece
exactamente una vez, el script aborta sin escribir nada.
"""
import argparse
import ast
import difflib
import io
import os
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2] / "clases de chern"

GUARD = [
    "# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---",
    "try:",
    "    import sys as _sys",
    '    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")',
    '    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")',
    "except Exception:",
    "    pass",
    "",
]


# --------------------------------------------------------------- utilidades
def read(p):
    with io.open(p, encoding="utf-8", newline="") as f:
        return f.read()


def nl_of(text):
    return "\r\n" if text.count("\r\n") > text.count("\n") // 2 else "\n"


def replace_once(text, old, new, where):
    n = text.count(old)
    if n != 1:
        raise SystemExit("ABORTO: en %s el ancla aparece %d veces (se "
                         "esperaba 1):\n%s" % (where, n, old[:200]))
    return text.replace(old, new)


def is_main_guard(n):
    return (isinstance(n, ast.If) and isinstance(n.test, ast.Compare)
            and "__name__" in ast.dump(n.test))


def _runs(stmts, local):
    """Codigo de nivel superior que IMPRIME o EJECUTA el programa: un bucle,
    o una llamada suelta a print/write o a una funcion del propio modulo
    (main() sin guardia).  NO cuentan las llamadas de configuracion como
    sys.path.insert(...), que hacen las librerias."""
    for s in stmts:
        if isinstance(s, (ast.FunctionDef, ast.AsyncFunctionDef,
                          ast.ClassDef)):
            continue
        if is_main_guard(s):
            return True
        if isinstance(s, (ast.For, ast.While, ast.AsyncFor)):
            return True
        if isinstance(s, ast.Expr) and isinstance(s.value, ast.Call):
            f = s.value.func
            if isinstance(f, ast.Name) and (f.id in ("print", "pprint")
                                            or f.id in local):
                return True
            if isinstance(f, ast.Attribute) and f.attr in ("write", "pprint"):
                return True
        if isinstance(s, (ast.If, ast.With, ast.Try)):
            sub = list(getattr(s, "body", [])) + list(getattr(s, "orelse", []))
            sub += list(getattr(s, "finalbody", []))
            for h in getattr(s, "handlers", []):
                sub += h.body
            if _runs(sub, local):
                return True
    return False


def is_script(tree):
    """Se ejecuta directamente y escribe: tiene __main__, o _runs()."""
    local = {s.name for s in tree.body
             if isinstance(s, (ast.FunctionDef, ast.AsyncFunctionDef))}
    return _runs(tree.body, local)


def has_utf8_guard(tree):
    """Hay un reconfigure(... encoding=...) de verdad, no solo la palabra."""
    for n in ast.walk(tree):
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                and n.func.attr == "reconfigure"
                and any(k.arg == "encoding" for k in n.keywords)):
            return True
    return False


def insert_guard(text):
    tree = ast.parse(text)
    body, i, line = tree.body, 0, 0
    if (body and isinstance(body[0], ast.Expr)
            and isinstance(body[0].value, ast.Constant)
            and isinstance(body[0].value.value, str)):
        line, i = body[0].end_lineno, 1
    while (i < len(body) and isinstance(body[i], ast.ImportFrom)
           and body[i].module == "__future__"):
        line, i = body[i].end_lineno, i + 1
    nl = nl_of(text)
    lines = text.split(nl)
    out = nl.join(lines[:line] + GUARD + lines[line:])
    # el docstring debe seguir siendo el docstring, y debe compilar
    if ast.get_docstring(ast.parse(out)) != ast.get_docstring(tree):
        raise SystemExit("ABORTO: el guardia desplazaria el docstring")
    compile(out, "<patched>", "exec")
    return out


# ------------------------------------------------------------ (3) lanzador
LAUNCHER_OLD_IMPORT = "import subprocess\nimport sys\n"
LAUNCHER_NEW_IMPORT = "import subprocess\nimport sys\nimport threading\n"

LAUNCHER_OLD = '''    def _gui(self, script_or_cmd, label=None):
        """Abre una herramienta con ventana propia (sin terminal)."""
        cmd = ([sys.executable, script_or_cmd] if isinstance(script_or_cmd, str)
               else script_or_cmd)
        label = label or os.path.basename(cmd[1])
        try:
            subprocess.Popen(cmd, cwd=HERE)
            self._say(f"{label} abierto")
        except Exception as e:                              # noqa: BLE001
            messagebox.showerror("Error", f"No se pudo abrir {label}:\\n{e}")
            self._say("Error")
'''

LAUNCHER_NEW = '''    def _gui(self, script_or_cmd, label=None):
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
            messagebox.showerror("Error", f"No se pudo abrir {label}:\\n{e}")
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
                f"{msg}\\n\\n¿Abrirlo en una terminal para ver la salida "
                "completa?"):
            self._terminal(cmd, label)
'''


def fix_launcher(text):
    nl = nl_of(text)
    t = text.replace("\r\n", "\n")
    t = replace_once(t, LAUNCHER_OLD_IMPORT, LAUNCHER_NEW_IMPORT,
                     "launcher_gui.py (imports)")
    t = replace_once(t, LAUNCHER_OLD, LAUNCHER_NEW, "launcher_gui.py (_gui)")
    compile(t, "launcher_gui.py", "exec")
    return t.replace("\n", nl) if nl != "\n" else t


# ---------------------------------------------- (4a) test_toric_stability
TEST_OLD = ("from toric_stability import bundle_from_check_destabilizing_params\n"
            "from check_destabilizing import has_destabilizing_subbundle, "
            "compute_chern\n")
TEST_NEW = ("from toric_stability import bundle_from_check_destabilizing_params\n"
            "\n"
            "# check_destabilizing.py vive en una SUBCARPETA: sin anadirla a\n"
            "# sys.path esta importacion fallaba y pytest no podia ni recoger\n"
            "# el fichero, con lo que caia la suite entera.\n"
            "import os as _os  # noqa: E402\n"
            "import sys as _sys  # noqa: E402\n"
            "_sys.path.insert(0, _os.path.join(\n"
            "    _os.path.dirname(_os.path.abspath(__file__)),\n"
            "    \"primera iteracion de busqueda fv toricos estables\"))\n"
            "from check_destabilizing import has_destabilizing_subbundle, "
            "compute_chern  # noqa: E402\n")


def fix_test(text):
    nl = nl_of(text)
    t = replace_once(text.replace("\r\n", "\n"), TEST_OLD, TEST_NEW,
                     "test_toric_stability.py")
    compile(t, "test_toric_stability.py", "exec")
    return t.replace("\n", nl) if nl != "\n" else t


# ------------------------------------------------ (4c) check_portability
CHK_OLD_GUARD = '''# proteccion que se espera en los entry points (cualquiera de las dos formas)
GUARD = ("reconfigure",)
'''
CHK_NEW_GUARD = '''def _is_main_guard(n):
    return (isinstance(n, ast.If) and isinstance(n.test, ast.Compare)
            and "__name__" in ast.dump(n.test))


def _runs(stmts, local):
    """Codigo de nivel superior que IMPRIME o EJECUTA el programa: un bucle,
    o una llamada suelta a print/write o a una funcion del propio modulo
    (main() sin guardia).  NO cuentan las llamadas de configuracion como
    sys.path.insert(...), que hacen las librerias."""
    for s in stmts:
        if isinstance(s, (ast.FunctionDef, ast.AsyncFunctionDef,
                          ast.ClassDef)):
            continue
        if _is_main_guard(s):
            return True
        if isinstance(s, (ast.For, ast.While, ast.AsyncFor)):
            return True
        if isinstance(s, ast.Expr) and isinstance(s.value, ast.Call):
            f = s.value.func
            if isinstance(f, ast.Name) and (f.id in ("print", "pprint")
                                            or f.id in local):
                return True
            if isinstance(f, ast.Attribute) and f.attr in ("write", "pprint"):
                return True
        if isinstance(s, (ast.If, ast.With, ast.Try)):
            sub = list(getattr(s, "body", [])) + list(getattr(s, "orelse", []))
            sub += list(getattr(s, "finalbody", []))
            for h in getattr(s, "handlers", []):
                sub += h.body
            if _runs(sub, local):
                return True
    return False


def is_script(src):
    """Se EJECUTA directamente y escribe: tiene __main__, o un bucle, o una
    llamada suelta a print/write o a una funcion propia en su nivel
    superior.  Antes solo contaban los que tenian __main__, y los scripts
    "planos" se escapaban.  Las llamadas de configuracion de las librerias
    (sys.path.insert...) NO los convierten en script."""
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return False
    local = {s.name for s in tree.body
             if isinstance(s, (ast.FunctionDef, ast.AsyncFunctionDef))}
    return _runs(tree.body, local)


def has_utf8_guard(src):
    """Hay un reconfigure(... encoding=...) DE VERDAD.  Antes bastaba la
    palabra "reconfigure", y reconfigure(line_buffering=True) -- que no toca
    la codificacion -- pasaba por proteccion."""
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return False
    for n in ast.walk(tree):
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                and n.func.attr == "reconfigure"
                and any(k.arg == "encoding" for k in n.keywords)):
            return True
    return False
'''
CHK_OLD_RULE = '''        if (non_ascii and "__main__" in src
                and not any(g in src for g in GUARD)):
            unprotected.append((p, "".join(non_ascii[:8])))
'''
CHK_NEW_RULE = '''        if non_ascii and is_script(src) and not has_utf8_guard(src):
            unprotected.append((p, "".join(non_ascii[:8])))
'''
CHK_OLD_IMPORT = "import argparse\nimport io\n"
CHK_NEW_IMPORT = "import argparse\nimport ast\nimport io\n"
CHK_OLD_DOC = '''  (b) que todo entry point (tiene __main__) con caracteres no-ASCII lleve el
      guardia de UTF-8
'''
CHK_NEW_DOC = '''  (b) que todo SCRIPT (tiene __main__ o codigo ejecutable en su nivel
      superior) con caracteres no-ASCII lleve el guardia de UTF-8, o sea un
      reconfigure(... encoding=...) real -- reconfigure(line_buffering=True)
      NO cuenta, porque no toca la codificacion
'''


def fix_checker(text):
    nl = nl_of(text)
    t = text.replace("\r\n", "\n")
    t = replace_once(t, CHK_OLD_IMPORT, CHK_NEW_IMPORT, "check_portability (import)")
    t = replace_once(t, CHK_OLD_GUARD, CHK_NEW_GUARD, "check_portability (GUARD)")
    t = replace_once(t, CHK_OLD_RULE, CHK_NEW_RULE, "check_portability (regla)")
    t = replace_once(t, CHK_OLD_DOC, CHK_NEW_DOC, "check_portability (doc)")
    compile(t, "check_portability.py", "exec")
    return t.replace("\n", nl) if nl != "\n" else t


# ------------------------------------------------------------------- main
def main():
    global ROOT
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--root", default=None,
                    help="carpeta 'clases de chern' (por defecto, la del repo)")
    a = ap.parse_args()
    if a.root:
        ROOT = pathlib.Path(a.root).resolve()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    plan = {}                                       # ruta -> texto nuevo
    plan[ROOT / "launcher_gui.py"] = fix_launcher(read(ROOT / "launcher_gui.py"))
    plan[ROOT / "test_toric_stability.py"] = fix_test(
        read(ROOT / "test_toric_stability.py"))
    plan[ROOT / "check_portability.py"] = fix_checker(
        read(ROOT / "check_portability.py"))

    guarded = []
    for p in sorted(ROOT.rglob("*.py")):
        if p in plan:
            continue
        src = read(p)
        if not any(ord(c) > 126 for c in src):
            continue
        try:
            tree = ast.parse(src)
        except SyntaxError:
            continue
        if is_script(tree) and not has_utf8_guard(tree):
            plan[p] = insert_guard(src)
            guarded.append(p)

    total_add = total_del = 0
    for p, new in plan.items():
        old = read(p)
        d = list(difflib.unified_diff(
            old.replace("\r\n", "\n").splitlines(keepends=True),
            new.replace("\r\n", "\n").splitlines(keepends=True),
            fromfile="a/" + p.relative_to(ROOT.parent).as_posix(),
            tofile="b/" + p.relative_to(ROOT.parent).as_posix()))
        total_add += sum(1 for l in d if l.startswith("+")
                         and not l.startswith("+++"))
        total_del += sum(1 for l in d if l.startswith("-")
                         and not l.startswith("---"))
        if not a.apply:
            sys.stdout.writelines(d)
            print("")
    print("=" * 74)
    print("%s: %d ficheros  (+%d -%d lineas)"
          % ("APLICADO" if a.apply else "EN SECO, nada escrito",
             len(plan), total_add, total_del))
    print("   launcher_gui.py, test_toric_stability.py, check_portability.py")
    print("   + guardia UTF-8 en %d scripts sin un reconfigure(encoding=...) "
          "real:" % len(guarded))
    for p in guarded:
        print("       %s" % p.relative_to(ROOT).as_posix())
    if a.apply:
        for p, new in plan.items():
            with io.open(p, "w", encoding="utf-8", newline="") as f:
                f.write(new)
    return 0


if __name__ == "__main__":
    sys.exit(main())

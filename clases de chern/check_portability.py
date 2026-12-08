"""
check_portability.py -- que el proyecto corra en CUALQUIERA de los Python
instalados y en una consola Windows cp1252.

Dos fallos reales que motivaron esto, los dos invisibles si solo pruebas con
un interprete y una consola:

1. BACKSLASH EN F-STRING.  Hasta Python 3.11 era ilegal poner una barra
   invertida dentro de la parte de EXPRESION de una f-string (PEP 701 lo
   permitio en 3.12).  El encabezado de tabla  f"{'i\\j':>6}"  compilaba en
   3.13 y reventaba en 3.11 con SyntaxError, asi que el fichero fallaba al
   IMPORTARSE y se llevaba por delante toda la cadena de imports.

2. NO-ASCII EN UNA CONSOLA cp1252.  135 de los 226 ficheros contienen em
   dash, middle dot, superindices, acentos o simbolos como el de interseccion.
   En una consola Windows cp1252, imprimirlos lanza UnicodeEncodeError y mata
   el script a mitad de camino.  La proteccion es poner stdout/stderr en UTF-8
   al arrancar; los entry points la llevan.

QUE COMPRUEBA.
  (a) que los 226 .py COMPILEN con el interprete que ejecuta esto -- correlo
      con el MAS VIEJO que tengas instalado, que es donde salen los fallos:
          py -3.11 check_portability.py
  (b) que todo entry point (tiene __main__) con caracteres no-ASCII lleve el
      guardia de UTF-8
  (c) que ningun fichero use APIs que solo existan en 3.12+, que no se ven al
      compilar y solo revientan en ejecucion

    py -3.11 check_portability.py
    python check_portability.py --list-unprotected
"""
import argparse
import io
import pathlib
import sys

# proteccion que se espera en los entry points (cualquiera de las dos formas)
GUARD = ("reconfigure",)

# APIs que solo existen en 3.12+: compilan en 3.11 y revientan al ejecutarse
API_312 = ("itertools.batched", "typing.override", "@override",
           "TypeAliasType", "sys.monitoring", ".walk(")


SELF = pathlib.Path(__file__).resolve()


def scan(root="."):
    files = sorted(pathlib.Path(root).rglob("*.py"))
    syntax, unprotected, api = [], [], []
    for p in files:
        src = io.open(p, encoding="utf-8", errors="replace").read()
        # este fichero contiene la LISTA de nombres a buscar: se excluye de
        # (c), o se encontraria a si mismo
        mine = p.resolve() == SELF
        try:
            compile(src, str(p), "exec")
        except SyntaxError as e:
            syntax.append((p, e.lineno, e.msg, (e.text or "").strip()))
            continue
        non_ascii = sorted({c for c in src if ord(c) > 126})
        if (non_ascii and "__main__" in src
                and not any(g in src for g in GUARD)):
            unprotected.append((p, "".join(non_ascii[:8])))
        if not mine:
            for name in API_312:
                if name in src:
                    api.append((p, name))
    return files, syntax, unprotected, api


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list-unprotected", action="store_true")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    v = sys.version_info
    print("interprete: Python %d.%d.%d" % (v[0], v[1], v[2]))
    if v[:2] >= (3, 12):
        print("  OJO: 3.12+ ACEPTA backslash en f-strings, asi que este")
        print("  chequeo NO detecta el fallo (1).  Correlo con el mas viejo")
        print("  que tengas:   py -3.11 check_portability.py")
    print("")

    files, syntax, unprotected, api = scan()
    print("%d ficheros .py" % len(files))
    print("")

    print("(a) compilan: %d fallan" % len(syntax))
    for p, ln, msg, txt in syntax:
        print("    %s:%s  %s" % (p, ln, msg))
        if txt:
            print("        %s" % txt)

    print("(b) entry points no-ASCII sin guardia de UTF-8: %d"
          % len(unprotected))
    if a.list_unprotected or len(unprotected) <= 12:
        for p, chars in unprotected:
            print("    %-58s %s" % (str(p)[:58], chars))
    else:
        print("    (--list-unprotected para verlos)")

    print("(c) APIs solo de 3.12+: %d" % len(api))
    for p, name in api:
        print("    %-58s %s" % (str(p)[:58], name))

    bad = len(syntax) + len(unprotected) + len(api)
    print("")
    print("=> %s" % ("TODO OK" if not bad else "%d problemas" % bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())

"""
buscar_en_transcripts.py -- busca texto en los transcripts de las sesiones de
Claude Code de este proyecto, para poder RASTREAR donde se dijo algo.

Los transcripts son .jsonl (un mensaje por linea) en

    %USERPROFILE%\\.claude\\projects\\C--Users-mateo-Desktop-archivos-tesis-codigo-principal-proyecto\\

Imprime, por cada coincidencia, el fichero, el numero de linea, QUIEN lo dijo
(user / assistant) y una ventana de contexto.  El rol importa: mucho de lo que
parece afirmacion mia es en realidad texto tuyo citado, o un resumen de
compactacion (que aparece con role=user).

    python buscar_en_transcripts.py "base de K"
    python buscar_en_transcripts.py --regex "generan? (la )?K" --win 600
    python buscar_en_transcripts.py "fingerprint" --role assistant
    python buscar_en_transcripts.py "e\\+2" --regex --count
"""
import argparse
import glob
import io
import json
import os
import re
import sys

DEFAULT_DIR = os.path.join(
    os.path.expanduser("~"), ".claude", "projects",
    "C--Users-mateo-Desktop-archivos-tesis-codigo-principal-proyecto")


def message_text(j):
    """(rol, texto) de una linea del jsonl, juntando bloques text y thinking."""
    msg = j.get("message") or {}
    role = msg.get("role") or j.get("type") or "?"
    cont = msg.get("content")
    out = []
    if isinstance(cont, str):
        out.append(cont)
    elif isinstance(cont, list):
        for b in cont:
            if not isinstance(b, dict):
                continue
            if b.get("type") == "text":
                out.append(b.get("text", ""))
            elif b.get("type") == "thinking":
                out.append("[PENSAMIENTO] " + b.get("thinking", ""))
            elif b.get("type") == "tool_result":
                c = b.get("content")
                if isinstance(c, str):
                    out.append("[RESULTADO] " + c)
                elif isinstance(c, list):
                    for d in c:
                        if isinstance(d, dict) and d.get("type") == "text":
                            out.append("[RESULTADO] " + d.get("text", ""))
    return role, "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("patron", help="texto literal, o regex con --regex")
    ap.add_argument("--regex", action="store_true")
    ap.add_argument("--dir", default=DEFAULT_DIR)
    ap.add_argument("--role", default=None,
                    choices=["user", "assistant"],
                    help="filtrar por quien lo dijo")
    ap.add_argument("--win", type=int, default=400,
                    help="caracteres de contexto a cada lado")
    ap.add_argument("--count", action="store_true",
                    help="solo contar, sin imprimir contexto")
    ap.add_argument("--max", type=int, default=60)
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    rx = re.compile(a.patron if a.regex else re.escape(a.patron), re.I)
    files = sorted(glob.glob(os.path.join(a.dir, "*.jsonl")))
    if not files:
        print("no hay transcripts en %s" % a.dir)
        return 1
    print("buscando %r en %d transcripts" % (a.patron, len(files)))
    print("")

    total, per_role = 0, {}
    for fn in files:
        base = os.path.basename(fn)
        for ln, line in enumerate(io.open(fn, encoding="utf-8",
                                          errors="replace"), 1):
            if not rx.search(line):
                continue                                  # filtro rapido
            try:
                j = json.loads(line)
            except Exception:                             # noqa: BLE001
                continue
            role, txt = message_text(j)
            if not txt or (a.role and role != a.role):
                continue
            for m in rx.finditer(txt):
                total += 1
                per_role[role] = per_role.get(role, 0) + 1
                if a.count or total > a.max:
                    continue
                lo = max(0, m.start() - a.win)
                hi = min(len(txt), m.end() + a.win)
                print("=" * 76)
                print("%s  linea %d  ROL=%s  coincidencia=%r"
                      % (base[:8], ln, role, m.group(0)))
                print("-" * 76)
                print(txt[lo:hi].replace("\n", " "))
                print("")

    print("=" * 76)
    print("TOTAL %d coincidencias" % total)
    for r, c in sorted(per_role.items(), key=lambda z: -z[1]):
        print("   rol %-10s %d" % (r, c))
    if total > a.max and not a.count:
        print("(solo se imprimieron las primeras %d; usa --max)" % a.max)
    print("")
    print("NOTA: role=user incluye tus mensajes Y los resumenes de")
    print("compactacion, que resumen lo que dijo el asistente.  Para saber si")
    print("algo lo afirme yo de primera mano, mira role=assistant.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

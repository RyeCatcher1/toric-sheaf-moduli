"""
fano_summary.py -- junta TODOS los barridos de Fano guardados en el proyecto y
saca la lista de moduli Fano encontrados, agrupada por invariantes.

Lee los .json de resultados (no recalcula nada) y para cada hit Fano imprime
dim, rho, indice, volumen (-K)^n, Betti y la identificacion de la variedad
cuando los invariantes la determinan.

    python fano_summary.py
    python fano_summary.py --cases        # lista tambien cada (rayos, c1, c2, H)
"""
import argparse
import glob
import io
import json
import os
import sys
from collections import OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))

FILES = ["gkm_fano.json", "gkm_fano_dim3.json", "gkm_fano_dim3_full.json",
         "hunt_volume.json", "search_fano_fp.json", "search_fano_fp_dep.json",
         "chamber_gkm_report.json", "search_gkm_poscomp.json"]

# identificacion por (dim, rho, indice, volumen); todas son toricas o clasicas
KNOWN = {
    (1, 1, 2, 2): "P^1",
    (2, 1, 3, 9): "P^2",
    (2, 2, 2, 8): "P^1 x P^1  =  F_0",
    (2, 2, 1, 8): "P^1 x P^1  =  F_0",
    (3, 1, 4, 64): "P^3",
    (3, 2, 2, 56): "Bl_pt P^3  =  V_7",
    (3, 3, 2, 48): "P^1 x P^1 x P^1",
}


def dim_of(r):
    """Algunos barridos (search_fano_fp) no guardan 'dim'; se deduce del grado
    maximo no nulo de los Betti, que es 2*dim porque M es de tipo Tate."""
    if r.get("dim"):
        return int(r["dim"])
    b = r.get("betti") or {}
    degs = [int(p) for p, v in b.items() if v]
    return max(degs) // 2 if degs else 0


def iter_records():
    for fn in FILES:
        p = os.path.join(HERE, fn)
        if not os.path.exists(p):
            continue
        try:
            d = json.load(io.open(p, encoding="utf-8"))
        except Exception as e:                            # noqa: BLE001
            print("  (no se pudo leer %s: %s)" % (fn, e))
            continue
        recs = d if isinstance(d, list) else d.get("results", d.get("rows", []))
        if not isinstance(recs, list):
            continue
        for r in recs:
            if isinstance(r, dict):
                yield fn, r


def key_of(r):
    try:
        vol = int(str(r.get("volume")))
    except (TypeError, ValueError):
        return None
    return (dim_of(r), int(r.get("rho", 0)), int(r.get("index", 0)), vol)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", action="store_true")
    ap.add_argument("--dim", type=int, default=None)
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    groups = OrderedDict()
    seen_files = OrderedDict()
    n_total = n_fano = 0
    status_count = {}
    for fn, r in iter_records():
        n_total += 1
        seen_files[fn] = seen_files.get(fn, 0) + 1
        st = r.get("status", "?")
        status_count[st] = status_count.get(st, 0) + 1
        if not r.get("fano"):
            continue
        k = key_of(r)
        if k is None:
            continue
        if a.dim is not None and k[0] != a.dim:
            continue
        n_fano += 1
        g = groups.setdefault(k, dict(n=0, betti=set(), edges=set(),
                                      fixed=set(), cases=[], files=set()))
        g["n"] += 1
        g["files"].add(fn)
        if r.get("betti"):
            g["betti"].add(tuple(sorted((int(p), v)
                                        for p, v in r["betti"].items())))
        if r.get("n_edges") is not None:
            g["edges"].add(r["n_edges"])
        if r.get("n_fixed") is not None:
            g["fixed"].add(r["n_fixed"])
        g["cases"].append((r.get("surface"), r.get("rays"), r.get("c1"),
                           r.get("c2"), r.get("H")))

    print("=" * 76)
    print("FICHEROS LEIDOS")
    for fn, c in seen_files.items():
        print("  %-28s %5d registros" % (fn, c))
    print("  TOTAL %d registros,  %d hits Fano" % (n_total, n_fano))
    print("")
    print("  estados:")
    for st, c in sorted(status_count.items(), key=lambda x: -x[1]):
        print("    %-45s %5d" % (st[:45], c))

    print("")
    print("=" * 76)
    print("MODULI FANO ENCONTRADOS")
    print("")
    print("  %-4s %-4s %-6s %-9s %-7s %-6s %-22s %s"
          % ("dim", "rho", "indice", "(-K)^n", "pt fijos", "arist", "betti",
             "variedad"))
    for k in sorted(groups):
        g = groups[k]
        dim, rho, idx, vol = k
        bet = ("/".join(str(v) for _p, v in sorted(list(g["betti"])[0]))
               if len(g["betti"]) == 1 else "varios %d" % len(g["betti"]))
        print("  %-4d %-4d %-6d %-9d %-8s %-6s %-22s %s"
              % (dim, rho, idx, vol,
                 ",".join(str(x) for x in sorted(g["fixed"])) or "-",
                 ",".join(str(x) for x in sorted(g["edges"])) or "-",
                 bet, KNOWN.get(k, "NO IDENTIFICADA")))
        print("       %d casos (%s)" % (g["n"], ", ".join(sorted(g["files"]))))
        if a.cases:
            for s, rays, c1, c2, H in g["cases"]:
                print("         %-8s rayos=%s c1=%s c2=%s H=%s"
                      % (s, rays, c1, c2, H))

    print("")
    print("=" * 76)
    print("VOLUMENES DISTINTOS POR DIMENSION")
    byd = {}
    for (dim, _r, _i, vol) in groups:
        byd.setdefault(dim, set()).add(vol)
    for dim in sorted(byd):
        print("  dim %d : %s" % (dim, sorted(byd[dim])))
    return 0


if __name__ == "__main__":
    sys.exit(main())

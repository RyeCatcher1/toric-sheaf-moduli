"""
empty_chambers_census.py -- busca (X, c1, c2) con M_H(2,c1,c2) VACIO EN TODAS
LAS CAMARAS usando el criterio barato que sale del experimento:

    #camaras vacias  =  #rulings F de X con c1.F IMPAR          (*)

(verificado 52/52 en empty_chambers.py sobre superficies de 3 y 4 rayos).

MECANISMO.  Sea F la fibra de un ruling y H ample cerca de F en el borde del
cono nef.  Para E de rango 2 con c1.F = d:

  * d IMPAR: la restriccion generica es E|_F = O(a) + O(a+1) con d = 2a+1, y el
    subhaz de linea L generado por los sumandos O(a+1) cumple
        L.F = a+1  >  d/2 = a + 1/2 ,
    o sea mu_H(L) > mu_H(E) para H suficientemente cerca de F.  TODO E queda
    desestabilizado => la camara adyacente a F es VACIA.

  * d PAR: la restriccion generica O(a)+O(a) es semiestable en las fibras y no
    hay tal desestabilizador => la camara adyacente a F NO es vacia.

O sea: cada ruling impar mata exactamente una camara (la de su esquina).  Por
tanto

    TODAS las camaras vacias   <=>   #camaras  =  #rulings impares

y en particular hace falta un ruling impar -- lo CONTRARIO de "no hay ruling
con c1.F impar".  El caso optimo es UNA sola camara (ningun muro numerico
corta el cono ample) con un ruling impar.

El censo cuenta camaras (exacto, por LP) y rulings impares sin tocar ningun
locus, y solo verifica con la enumeracion de Klyachko los candidatos.

    python empty_chambers_census.py
    python empty_chambers_census.py --max-rays 7 --verify
"""
import argparse
import io
import json
import os
import sys
from contextlib import redirect_stdout
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from empty_chambers import rulings                        # noqa: E402


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=7)
    ap.add_argument("--expdim-max", type=int, default=12)
    ap.add_argument("--verify", action="store_true",
                    help="comprobar los candidatos con la enumeracion")
    ap.add_argument("--md", type=int, default=6)
    ap.add_argument("--out", default="empty_chambers_census.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from exact_chambers import exact_chambers
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data

    surfs = surfaces(a.min_rays, a.max_rays)
    print("superficies: %d  (%d..%d rayos)"
          % (len(surfs), a.min_rays, a.max_rays))

    rows, cands = [], []
    for name, rays in surfs:
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        rs = rulings(sd)
        for c1 in product((0, 1), repeat=k):
            if all(x == 0 for x in c1):
                continue                                  # c1.H siempre par
            nodd = sum(1 for r in rs if iv(list(c1), r["F"]) % 2)
            c1sq = iv(list(c1), list(c1))
            # ventana: expdim = 4c2 - c1^2 - 3  en [0, expdim_max]
            c2lo = -(-(3 + c1sq) // 4)
            for c2 in range(c2lo, c2lo + (a.expdim_max // 4) + 2):
                expdim = 4 * c2 - c1sq - 3
                if expdim < 0 or expdim > a.expdim_max:
                    continue
                try:
                    _w, ch = quiet(exact_chambers, rays, list(c1), c2)
                except Exception:                         # noqa: BLE001
                    continue
                ncham = len(ch)
                if ncham == 0:
                    continue
                rec = dict(surface=name, rays=[list(r) for r in rays],
                           c1=list(c1), c2=c2, c1sq=c1sq, expdim=expdim,
                           n_chambers=ncham, n_odd_rulings=nodd,
                           n_rulings=len(rs),
                           predicted_all_empty=(nodd >= ncham))
                rows.append(rec)
                if nodd >= ncham:
                    cands.append(rec)
                    print("  CANDIDATO  %-10s c1=%-12s c2=%-3d expdim=%-3d "
                          "camaras=%-3d rulings_impares=%d"
                          % (name, str(list(c1)), c2, expdim, ncham, nodd))

    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)

    print("")
    print("=" * 76)
    print("censo: %d casos  (expdim en [0, %d])" % (len(rows), a.expdim_max))
    print("candidatos a TODAS LAS CAMARAS VACIAS: %d" % len(cands))
    dist = {}
    for r in rows:
        key = (r["n_chambers"], r["n_odd_rulings"])
        dist[key] = dist.get(key, 0) + 1
    print("")
    print("  distribucion (camaras, rulings impares) -> casos")
    for key in sorted(dist):
        mark = "   <= TODAS VACIAS" if key[1] >= key[0] else ""
        print("    %-10s %d%s" % (str(key), dist[key], mark))

    print("")
    print("  minimo de camaras observado por numero de rulings impares:")
    mins = {}
    for r in rows:
        n = r["n_odd_rulings"]
        mins[n] = min(mins.get(n, 10 ** 9), r["n_chambers"])
    for n in sorted(mins):
        print("    rulings impares = %d  ->  minimo de camaras = %d"
              % (n, mins[n]))

    if a.verify and cands:
        print("")
        print("=" * 76)
        print("VERIFICACION de los candidatos con la enumeracion de Klyachko")
        from empty_chambers import chamber_status
        for r in cands:
            st, err = chamber_status([tuple(x) for x in r["rays"]], r["c1"],
                                     r["c2"], a.md, a.md + 2, 600.0)
            if st is None:
                print("  %-10s c1=%s c2=%d  -> %s"
                      % (r["surface"], r["c1"], r["c2"], err))
                continue
            tots = [t for _s, H, t in st if H is not None]
            print("  %-10s c1=%s c2=%d  totales por camara = %s   %s"
                  % (r["surface"], r["c1"], r["c2"], tots,
                     "TODAS VACIAS" if tots and all(t == 0 for t in tots)
                     else "NO todas vacias"))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())

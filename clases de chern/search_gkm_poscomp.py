"""
search_gkm_poscomp.py -- busca moduli GKM con componentes fijas de dimension
POSITIVA: pesos no nulos dos a dos independientes en cada componente conexa
de M^T, y alguna componente con n_0 > 0.

POR QUE HACEN FALTA AL MENOS DOS COMPONENTES POSITIVO-DIMENSIONALES

Sea F una componente con peso normal alpha y S la componente de M^{ker alpha}
que contiene a F.  S es lisa, compacta, dim S >= 2, y C* = T/ker alpha actua
en S no trivialmente; por Bialynicki-Birula tiene fuente y sumidero distintos,
asi que S contiene otra componente T-fija.  Si es un punto aislado p, T_pS
aporta dos pesos multiplos de alpha y p no es GKM.  Luego la otra componente
de cada S_alpha es otra curva (p.ej. S_alpha = P^1 x P^1 con fuente y sumidero
dos P^1 fijas).  Los 26 casos de scan_curve_components.json (1 sola P^1 cada
uno) fallan todos exactamente asi, en un punto aislado.

Por eso se registran aparte los casos con >= 2 componentes de dim > 0, sean o
no GKM: son los unicos candidatos.

    python search_gkm_poscomp.py --dims 3,4,5 --max-rays 7 --budget 3600
"""
import argparse
import io
import json
import os
import sys
import time
from collections import Counter
from contextlib import redirect_stdout
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import normal_degrees as nd
from loci_cache import get_loci_saturated
from betti_general import build_fan_from_rays
from exact_chambers import exact_chambers
from hunt_b5_nfree import surfaces as blow
from search_gkm_fano import SURFACES


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def gkm_failures(comps):
    """[(componente, w1, w2)] con w1, w2 no nulos y paralelos."""
    bad = []
    for c in comps:
        nz = [w for w, r in c.normal for _ in range(r)]
        for i in range(len(nz)):
            for j in range(i + 1, len(nz)):
                u, v = nz[i], nz[j]
                if u[0] * v[1] - u[1] * v[0] == 0:
                    bad.append((c.name, u, v))
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default="all")
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=7)
    ap.add_argument("--max-delta", type=int, default=4)
    ap.add_argument("--dims", default="3,4,5")
    ap.add_argument("--budget", type=float, default=3600,
                    help="segundos por dimension")
    ap.add_argument("--out", default="search_gkm_poscomp.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                   # noqa: BLE001
        pass

    surfs = []
    if a.surfaces in ("all", "presets"):
        surfs += list(SURFACES.items())
    if a.surfaces in ("all", "blowups"):
        surfs += blow(a.min_rays, a.max_rays)
    seen = set()
    surfs = [(n, r) for n, r in surfs
             if not (tuple(map(tuple, r)) in seen
                     or seen.add(tuple(map(tuple, r))))]
    surfs.sort(key=lambda t: len(t[1]))
    dims = [int(x) for x in a.dims.split(",")]
    print(f"{len(surfs)} superficies | dims {dims} | "
          f"busco GKM con componentes de dim > 0", flush=True)

    rows, tally = [], Counter()

    def dump():
        json.dump(dict(tally=dict(tally), rows=rows), open(a.out, "w"),
                  indent=1, default=str)

    for dim in dims:
        t0 = time.time()
        for sname, rays in surfs:
            if time.time() - t0 > a.budget:
                print(f"[dim {dim}: presupuesto agotado]", flush=True)
                break
            rays = [tuple(r) for r in rays]
            fan, D, M = build_fan_from_rays(rays)
            k = len(fan.pic_basis)

            def iv(x, y):
                return sum(x[p] * y[q] * M[p][q]
                           for p in range(k) for q in range(k))

            for c1 in product((0, 1), repeat=k):
                c1 = list(c1)
                s = iv(c1, c1)
                if (s + dim + 3) % 4:
                    continue
                c2 = (s + dim + 3) // 4
                if time.time() - t0 > a.budget:
                    break
                try:
                    _w, ch = quiet(exact_chambers, rays, c1, c2)
                except Exception:                            # noqa: BLE001
                    continue
                for _sg, H in ch:
                    if H is None or time.time() - t0 > a.budget:
                        continue
                    try:
                        sat = quiet(get_loci_saturated, rays, H, c1, c2,
                                    a.max_delta, 14, verbose=False)
                        md = sat["max_delta_used"]
                        comps, d_, sk = quiet(nd.components_of, rays, H, c1,
                                              c2, md)
                    except Exception:                        # noqa: BLE001
                        continue
                    if d_ != dim or not comps:
                        continue
                    pos = [c for c in comps if c.n_zero > 0]
                    tally[f"dim{dim} casos"] += 1
                    if not pos:
                        continue
                    if not sat["saturated"]:
                        tally[f"dim{dim} no satura"] += 1
                        continue
                    tally[f"dim{dim} con {len(pos)} comp. pos-dim"] += 1
                    bad = gkm_failures(comps)
                    gkm = not bad
                    if gkm:
                        tally[f"dim{dim} GKM"] += 1
                    if len(pos) < 2 and not gkm:
                        continue
                    row = dict(
                        surface=sname, rays=[list(r) for r in rays], c1=c1,
                        c2=c2, H=H, dim=dim, gkm=gkm, max_delta=md,
                        n_points=len(comps) - len(pos), n_pos=len(pos),
                        components=[dict(name=c.name, kind=c.kind,
                                         n_zero=c.n_zero,
                                         normal=[[list(w), r] for w, r in c.normal])
                                    for c in pos],
                        first_failure=(None if gkm else
                                       [bad[0][0], list(bad[0][1]),
                                        list(bad[0][2])]))
                    rows.append(row)
                    tag = "*** GKM ***" if gkm else "no GKM"
                    print(f"[dim{dim} {time.time()-t0:6.0f}s] {sname:<10} "
                          f"c1={c1} c2={c2} H={H}  pts={row['n_points']} "
                          f"pos={len(pos)} {[c.kind for c in pos]}  {tag}"
                          + ("" if gkm else f"  falla {row['first_failure']}"),
                          flush=True)
                    dump()
        dump()

    print(f"\n{'=' * 78}")
    for k_, v_ in sorted(tally.items()):
        print(f"  {k_:<34} {v_}")
    hits = [r for r in rows if r["gkm"]]
    print(f"  GKM con componentes de dim > 0: {len(hits)}")
    print(f"  escrito {a.out}")


if __name__ == "__main__":
    main()

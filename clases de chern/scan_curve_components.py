"""
scan_curve_components.py -- barrido de moduli de dim 3 con componentes fijas
de dimension POSITIVA, resolviendo y VALIDANDO cada uno.

Por cada (superficie, c1, c2, camara) con dim M = 3 y alguna componente fija
de dimension 1:

  * se comprueba que la enumeracion SATURA (mismos loci a max_delta y +1);
    si no, el caso se descarta -- con datos truncados el solver ajusta basura;
  * se despejan los d_chi = deg c_1(N_chi) usando SOLO la independencia de xi
    de (-K_M)^3, sin tocar c_1 c_2;
  * se PREDICE int c_1 c_2 y se compara con 24 chi(O_M) = 24.  Esa ecuacion
    no entro en el ajuste, asi que acertarla es confirmacion, no tautologia;
  * se comprueba que los d_chi salen ENTEROS, que tampoco se impone;
  * se tabula deg N_F = sum d_chi  y  deg(-K_M|_F) = 2 + deg N_F, que es el
    criterio de amplitud sobre la componente.

La conjetura que esto contrasta es  deg N_F = 0  (equivalentemente
-K_M . F = 2) para las componentes de tipo poligono b=4.  Si aparece un
contraejemplo, sale impreso en mayusculas.

    python scan_curve_components.py --max-rays 7 --budget 1800
    python scan_curve_components.py --surfaces presets
"""
import argparse
import io
import json
import os
import sys
import time
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import normal_degrees as nd
from betti_general import build_fan_from_rays
from exact_chambers import exact_chambers
from hunt_b5_nfree import surfaces as blow
from search_gkm_fano import SURFACES


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def solve_without_c1c2(comps, n):
    """Despeja los d_chi usando SOLO la independencia de xi de (-K)^n.
    Devuelve (sol, rango, libres, volumen, {predicciones de c_1c_2})."""
    unk = [(c.name, chi) for c in comps if c.n_zero > 0 for chi, _r in c.normal]

    def build(which):
        R, K = [], []
        for xi in nd.DEFAULT_XIS:
            A = Fraction(0)
            B = {u: Fraction(0) for u in unk}
            for c in comps:
                k, co = nd._contrib_affine(c, n, xi, which)
                A += k
                for chi, v in co.items():
                    B[(c.name, chi)] += v
            R.append([B[u] for u in unk])
            K.append(A)
        return R, K

    r1, k1 = build("c1n")
    A = [[r1[i][j] - r1[0][j] for j in range(len(unk))]
         for i in range(1, len(r1))]
    b = [k1[0] - k1[i] for i in range(1, len(r1))]
    sol, rank, free = nd._gauss(A, b, len(unk))
    if sol is None or free:
        return sol, rank, free, None, None, unk
    vol = k1[0] + sum(r1[0][j] * sol[j] for j in range(len(unk)))
    r2, k2 = build("c1c2")
    pred = {k2[i] + sum(r2[i][j] * sol[j] for j in range(len(unk)))
            for i in range(len(nd.DEFAULT_XIS))}
    return sol, rank, free, vol, pred, unk


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default="all")
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=7)
    ap.add_argument("--max-delta", type=int, default=4)
    ap.add_argument("--dim", type=int, default=3)
    ap.add_argument("--budget", type=float, default=1800)
    ap.add_argument("--out", default="scan_curve_components.json")
    a = ap.parse_args()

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
    print(f"{len(surfs)} superficies | dim {a.dim} | "
          f"busco componentes fijas de dimension positiva")

    t0, rows = time.time(), []
    tally = Counter()
    degN = Counter()
    kinds = Counter()
    bad = []

    for si, (sname, rays) in enumerate(surfs, 1):
        if time.time() - t0 > a.budget:
            print(f"\n[presupuesto agotado en la superficie {si}]")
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
            if (s + a.dim + 3) % 4:
                continue
            c2 = (s + a.dim + 3) // 4
            if time.time() - t0 > a.budget:
                break
            try:
                _w, ch = quiet(exact_chambers, rays, c1, c2)
            except Exception:                                # noqa: BLE001
                continue
            for _sg, H in ch:
                if H is None or time.time() - t0 > a.budget:
                    continue
                try:
                    comps, dim, sk = nd.components_of(rays, H, c1, c2,
                                                      a.max_delta)
                except Exception:                            # noqa: BLE001
                    continue
                if dim != a.dim:
                    continue
                crv = [c for c in comps if c.n_zero > 0]
                if not crv:
                    continue
                tally["con curvas"] += 1
                try:                                          # saturacion
                    c5, _d5, s5 = nd.components_of(rays, H, c1, c2,
                                                   a.max_delta + 1)
                except Exception:                            # noqa: BLE001
                    continue
                if len(c5) != len(comps) or s5 != sk:
                    tally["truncado (descartado)"] += 1
                    continue
                if any(c.n_zero > 1 for c in crv):
                    tally["dim F > 1 (no soportado)"] += 1
                    continue
                try:
                    sol, rank, free, vol, pred, unk = solve_without_c1c2(
                        comps, dim)
                except Exception:                            # noqa: BLE001
                    continue
                if sol is None:
                    tally["inconsistente"] += 1
                    continue
                if free:
                    tally[f"subdeterminado sin c1c2"] += 1
                    continue
                integral = all(x.denominator == 1 for x in sol)
                ok24 = (pred == {Fraction(24)})
                tally["resueltos"] += 1
                tally["enteros OK" if integral else "ENTEROS MAL"] += 1
                tally["c1c2=24 OK" if ok24 else "c1c2 MAL"] += 1

                d_by_comp = {}
                for j, (cn, chi) in enumerate(unk):
                    d_by_comp.setdefault(cn, []).append(sol[j])
                for c in crv:
                    kinds[c.kind] += 1
                    dn = sum(d_by_comp[c.name])
                    degN[f"{c.kind} : deg N = {dn}"] += 1
                    if "poligono b=4" in c.kind and dn != 0:
                        print(f"\n*** CONTRAEJEMPLO a deg N_F = 0: "
                              f"{c.kind} con deg N = {dn}")
                        print(f"    {sname} rayos={rays} c1={c1} c2={c2} H={H}")
                        bad.append(dict(surface=sname, c1=c1, c2=c2, H=H,
                                        kind=c.kind, degN=str(dn)))
                rows.append(dict(
                    surface=sname, rays=[list(r) for r in rays], c1=c1, c2=c2,
                    H=H, volume=str(vol), integral=integral, c1c2_ok=ok24,
                    c1c2=sorted(str(x) for x in pred),
                    curves=[dict(name=c.name, kind=c.kind,
                                 normal=[[list(x), r] for x, r in c.normal],
                                 d=[str(v) for v in d_by_comp[c.name]],
                                 degN=str(sum(d_by_comp[c.name])),
                                 degK=str(2 + sum(d_by_comp[c.name])))
                            for c in crv]))
                v = rows[-1]["curves"][0]
                print(f"[{time.time()-t0:6.0f}s] {sname:<12} c1={c1} c2={c2} "
                      f"H={H}  {v['kind']:<14} d={v['d']} degN={v['degN']} "
                      f"deg(-K|F)={v['degK']}  vol={vol}  "
                      f"{'ok' if integral and ok24 else 'REVISAR'}", flush=True)
                if len(rows) % 10 == 0:
                    json.dump(rows, open(a.out, "w"), indent=1, default=str)

    json.dump(rows, open(a.out, "w"), indent=1, default=str)
    print(f"\n{'=' * 78}")
    print(f"  casos con componentes fijas de dim 1: {tally['con curvas']}")
    for k_, v_ in sorted(tally.items()):
        print(f"     {k_:<28} {v_}")
    print(f"  tipos de componente: {dict(kinds)}")
    print(f"  grados del normal:")
    for k_, v_ in sorted(degN.items()):
        print(f"     {k_:<34} x{v_}")
    if bad:
        print(f"  CONTRAEJEMPLOS a deg N_F = 0: {len(bad)}")
    else:
        print("  ningun contraejemplo a deg N_F = 0 en poligonos b=4")
    print(f"  escrito {a.out}")


if __name__ == "__main__":
    main()

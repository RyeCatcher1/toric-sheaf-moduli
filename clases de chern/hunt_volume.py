"""
hunt_volume.py -- buscar un moduli de dim 3 con (-K_M)^3 distinto de 64, 56 y 48.

Los tres conocidos:
    64  rho 1, indice 4  ->  P^3
    56  rho 2, indice 2  ->  V_7 = Bl_pt P^3
    48  rho 3, indice 2  ->  (P^1)^3   (y sus flops, no Fano)

DONDE BUSCAR
------------
(-K_M)^3 se calcula por localizacion de Atiyah-Bott y para eso SOLO hacen falta
PUNTOS FIJOS AISLADOS:

    (-K)^dim = sum_p ( sum_l chi_l(p) )^dim / prod_l chi_l(p)

No hace falta que el grafo GKM exista.  En particular los casos con PESOS
DEPENDIENTES (que las busquedas anteriores descartaban antes de calcular nada)
si tienen volumen: son 21 de 48 en el barrido de dim 3, terreno sin explorar.

Lo que NO se puede: si algun locus fijo es positivo-dimensional (n_0 > 0), la
formula necesita e^T(N_F), o sea las clases de Chern de las piezas isotipicas
de N_F sobre F -- los pesos solo dan el termino principal.  Esos casos se
cuentan aparte y se dicen.

Las camaras salen EXACTAS de exact_chambers (paredes de Hodge + LP racional).

    python hunt_volume.py --max-rays 6 --budget 900
    python hunt_volume.py --known 64,56,48 --surfaces blowups
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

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

import gkm_kx
from betti_general import build_fan_from_rays
from hunt_b5_nfree import surfaces as blowup_surfaces
from search_gkm_fano import SURFACES


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def volume_of(rays, H, c1, c2, dim, max_delta):
    """(-K)^dim por Atiyah-Bott, o (None, motivo) si no se puede."""
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    fps, n_pos = [], 0
    for L in d["layers"]:
        for e in L["entries"]:
            if e["n_zero"] > 0:
                n_pos += 1
            w = []
            for kk, m in (e.get("ext1_weights") or {}).items():
                if m > 0:
                    w.extend([tuple(int(x) for x in kk)] * m)
            fps.append(gkm_kx.FixedPoint(f"p{len(fps)}", w))
    if not fps:
        return None, "vacío", 0, None, None
    if n_pos:
        # Los pesos no nulos en F son los caracteres de N_F, pero falta
        # deg c_1(N_chi) por cada peso.  normal_degrees los despeja pidiendo
        # que la localización no dependa de xi y que int c_1c_2 = 24.
        import normal_degrees
        cps, dim_, _sk = normal_degrees.components_of(rays, H, c1, c2,
                                                      max_delta)
        try:
            r = normal_degrees.solve_degrees(cps, dim_)
        except NotImplementedError:
            return None, f"{n_pos} loci con dim F>1", len(fps), None, None
        if r.get("volume") is None:
            return None, f"n_0>0: {r['status']}", len(fps), None, None
        return r["volume"], f"n_0>0 resuelto ({r['status']})", len(fps), \
            None, None
    xi, xi2 = gkm_kx.default_general_weight(2), gkm_kx.alt_general_weight(2)
    vol, vals = gkm_kx.km_top_via_localization(fps, dim, [xi, xi2])
    if vol is None:
        return None, "los dos xi no coinciden", len(fps), None, None
    poin = gkm_kx.bb_poincare(fps, xi)
    indep = gkm_kx.check_pairwise_independent(fps)[0]
    return vol, ("GKM" if indep else "pesos dependientes"), len(fps), \
        poin.get(2, 0), poin


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default="all",
                    help="'all' (presets + blowups), 'presets', 'blowups'")
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--known", default="64,56,48")
    ap.add_argument("--dim", type=int, default=3)
    ap.add_argument("--budget", type=float, default=900)
    ap.add_argument("--out", default="hunt_volume.json")
    a = ap.parse_args()

    known = {Fraction(x) for x in a.known.split(",")}
    surfs = []
    if a.surfaces in ("all", "presets"):
        surfs += list(SURFACES.items())
    if a.surfaces in ("all", "blowups"):
        surfs += blowup_surfaces(a.min_rays, a.max_rays)
    seen_fan = set()
    surfs = [(n, r) for n, r in surfs
             if not (tuple(map(tuple, r)) in seen_fan
                     or seen_fan.add(tuple(map(tuple, r))))]
    surfs.sort(key=lambda t: len(t[1]))
    print(f"{len(surfs)} superficies | dim objetivo {a.dim} | "
          f"volúmenes conocidos {sorted(known)}")

    t0, rows, vols = time.time(), [], Counter()
    skipped = Counter()
    n_ch = [0]

    def over():
        return time.time() - t0 > a.budget

    for si, (sname, rays) in enumerate(surfs, 1):
        el = time.time() - t0
        print(f"[{el:7.0f}s] {si:>4}/{len(surfs)}  {sname:<14} "
              f"rayos={len(rays)}  cámaras vistas={n_ch[0]}  "
              f"vol={dict(vols)}", flush=True)
        if over():
            break
        rays = [tuple(r) for r in rays]
        fan, D, M = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(x, y):
            return sum(x[p] * y[q] * M[p][q] for p in range(k) for q in range(k))

        for c1 in product((0, 1), repeat=k):
            c1 = list(c1)
            c1sq = iv(c1, c1)
            if (c1sq + a.dim + 3) % 4:
                continue                      # c2 no entero para esta dim
            c2 = (c1sq + a.dim + 3) // 4
            if over():
                break
            try:
                from exact_chambers import exact_chambers
                _walls, ch = quiet(exact_chambers, rays, c1, c2)
            except Exception as exc:                       # noqa: BLE001
                continue
            for sigma, H in ch:
                if H is None:
                    continue
                if over():           # el bucle de cámaras también debe cortar
                    break
                n_ch[0] += 1
                try:
                    vol, why, nf, rho, poin = volume_of(rays, H, c1, c2,
                                                        a.dim, a.max_delta)
                except Exception as exc:                   # noqa: BLE001
                    continue
                if vol is None:
                    skipped[why.split("(")[0].strip()] += 1
                    continue
                vols[str(vol)] += 1
                row = dict(surface=sname, rays=[list(r) for r in rays],
                           c1=c1, c2=c2, H=H, dim=a.dim, volume=str(vol),
                           n_fixed=nf, rho=rho, kind=why,
                           betti=({str(x): y for x, y in sorted(poin.items())}
                                  if poin else None))
                rows.append(row)
                if len(rows) % 20 == 0:        # resultado parcial en disco
                    json.dump(rows, open(a.out, "w"), indent=1, default=str)
                if vol not in known:
                    print(f"\n*** VOLUMEN NUEVO  (-K)^{a.dim} = {vol}")
                    print(f"    {sname} rayos={rays}")
                    print(f"    c1={c1} c2={c2} H={H}  rho={rho} "
                          f"#fijos={nf}  [{why}]")
                    print(f"    Betti={row['betti']}", flush=True)

    json.dump(rows, open(a.out, "w"), indent=1, default=str)
    _summary(rows, vols, skipped, known, a.out)


def _summary(rows, vols, skipped, known, out):
    print(f"\n{'=' * 84}")
    print(f"  {len(rows)} (cámara, moduli) con volumen calculado")
    print(f"  volúmenes encontrados: {dict(sorted(vols.items(), key=lambda t: -t[1]))}")
    new = [r for r in rows if Fraction(r["volume"]) not in known]
    print(f"  con volumen NUEVO: {len(new)}")
    for r in new[:15]:
        print(f"     (-K)^3 = {r['volume']:>6s}  rho={r['rho']}  "
              f"{r['surface']} c1={r['c1']} c2={r['c2']} H={r['H']}  [{r['kind']}]")
    if skipped:
        print(f"  no calculables: {dict(skipped)}")
        print("     (n_0>0 necesita e^T(N_F): las clases de Chern de las "
              "piezas isotípicas de N_F sobre F)")
    print(f"  escrito {out}")


if __name__ == "__main__":
    main()

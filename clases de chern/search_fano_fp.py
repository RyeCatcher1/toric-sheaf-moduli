"""
search_fano_fp.py -- busqueda de Fano threefolds usando el grafo de
FINGERPRINTS (criterio A de fingerprints.py) en lugar del grafo GKM.

Solo el caso GKM: TODOS los puntos fijos aislados y pesos tangentes dos a dos
independientes.  search_gkm_fano_dim3.py dejaba fuera los GKM cuyo grafo no
queda forzado (ambiguos); el grafo A lo resuelve, y cuando el GKM es unico se
comprueba que coinciden.  El grafo se usa para:

  * -K.C de cada arista p --alpha-- q:  con alpha en T_p y -alpha en T_q,
        deg N_C = ( sum T_p \\ alpha  -  sum T_q \\ -alpha ) / alpha
        -K.C    = 2 + deg N_C
    (misma convencion que gkm_kx._edge_from_slot).  Si el numerador no es
    paralelo a alpha la arista no es una P^1 honesta y se marca.
  * Fano  <=>  -K.C > 0 en todas las aristas (en GKM las curvas invariantes
    son finitas y generan el cono de curvas).
  * indice = mcd de los -K.C,  b_2 por el ensamblaje BB,  (-K)^3 por
    Atiyah-Bott (solo necesita los pesos en los puntos fijos).

Los casos no GKM solo se cuentan.  Como los puntos son aislados, b_3 = 0.

    python search_fano_fp.py --max-rays 7 --budget 3600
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
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import fingerprints as fpm
import gkm_kx
from betti_bb import HD_of, assemble_entries, betti_dict
from betti_general import build_fan_from_rays
from exact_chambers import exact_chambers
from hunt_b5_nfree import surfaces as blow
from loci_cache import get_loci, get_loci_saturated
from search_gkm_fano import SURFACES

# (rho, indice, (-K)^3) -> nombre, solo los que se distinguen sin ambiguedad
# entre los Fano 3-folds con b_3 = 0 que pueden aparecer aqui.
KNOWN = {
    (1, 4, 64): "P^3",
    (1, 3, 54): "Q (cuadrica)",
    (1, 1, 22): "V_22",
    (1, 2, 40): "V_5",
    (2, 2, 56): "V_7 = Bl_pt P^3",
    (2, 2, 48): "W = P(T_P2)",
    (2, 1, 54): "P^1 x P^2  o  Bl_recta P^3  (2-34 / 2-33)",
    (2, 1, 62): "P(O + O(2)) sobre P^2  (2-36)",
    (3, 2, 48): "(P^1)^3",
}


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def loci_safe(rays, H, c1, c2, md, md_max=14):
    """get_loci subiendo max_delta desde md hasta saturar."""
    return quiet(get_loci_saturated, rays, H, c1, c2, md, md_max,
                 verbose=False)


def minus_KC(wp, wq, chi):
    """-K.C para la arista que sale de p en direccion chi.  None si no es
    una P^1 honesta (falta -chi en q o el numerador no es paralelo)."""
    neg = (-chi[0], -chi[1])
    if chi not in wp or neg not in wq:
        return None
    cp = gkm_kx._complement(wp, chi)
    cq = gkm_kx._complement(wq, neg)
    v = (sum(w[0] for w in cp) - sum(w[0] for w in cq),
         sum(w[1] for w in cp) - sum(w[1] for w in cq))
    if v[0] * chi[1] - v[1] * chi[0] != 0:
        return None
    m, _exact = gkm_kx._ratio_along(v, chi)
    return 2 + m


def edge_candidates(wp, wq, als):
    """-K.C de las curvas invariantes posibles entre p y q.

    Vale tambien con pesos DEPENDIENTES.  Una curva invariante C de p a q
    tiene peso w en p y -w en q (en su normalizacion P^1), y por
    localizacion  -K.C = (s_p - s_q) / w  con  s = suma de pesos tangentes
    (= c_1^T(T_M) en el punto).  Se prueba cada alpha que da el criterio A con
    alpha en T_p y -alpha en T_q (en las dos orientaciones).  Se descarta un
    candidato si s_p - s_q no es multiplo ENTERO de alpha: -K.C es entero.
    Devuelve (lista de candidatos, honesta) -- honesta = algun alpha paralelo.
    """
    sp = (sum(w[0] for w in wp), sum(w[1] for w in wp))
    sq = (sum(w[0] for w in wq), sum(w[1] for w in wq))
    v = (sp[0] - sq[0], sp[1] - sq[1])
    cand, honest = set(), False
    for al in als:
        for chi in (tuple(al), (-al[0], -al[1])):
            neg = (-chi[0], -chi[1])
            if chi not in wp or neg not in wq:
                continue
            if v[0] * chi[1] - v[1] * chi[0] != 0:
                continue
            honest = True
            m, exact = gkm_kx._ratio_along(v, chi)
            if exact:
                cand.add(int(m))
    return sorted(cand), honest


def analyse(rays, H, c1, c2, md):
    d = loci_safe(rays, H, c1, c2, md)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return dict(status="vacio")
    if d["exp_dim"] != 3:
        return dict(status=f"dim {d['exp_dim']}")
    if not d["saturated"]:
        return dict(status="no satura")
    md = d["max_delta_used"]
    if any(en["n_zero"] > 0 for en in loci):
        return dict(status="componentes de dim > 0")

    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    poin = betti_dict(P_)
    pal = all(poin.get(k, 0) == poin.get(6 - k, 0) for k in (0, 2, 4, 6))
    rho = poin.get(2, 0)

    data = quiet(fpm.build, rays, H, c1, c2, md)
    verts = data["vertices"]
    fps = [gkm_kx.FixedPoint(v["label"], v["weights"]) for v in verts]
    indep = gkm_kx.check_pairwise_independent(fps)[0]
    EA, _EB, _EC = fpm.graph_edges(verts)

    # contraste con el grafo GKM cuando esta forzado
    eA = sorted(tuple(sorted((i, j))) for i, j, _ in EA)
    res = (quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
           if indep else None)
    if not indep:
        gkm = "pesos dependientes"
    elif res["unique"] and res["edges"]:
        gkm = ("unico, coincide"
               if eA == sorted(tuple(sorted(e["pair"])) for e in res["edges"])
               else "unico, NO COINCIDE")
    else:
        comps = res.get("completions") or []
        hits = [n for n, c in enumerate(comps, 1)
                if eA == sorted(tuple(sorted(e["pair"])) for e in c["edges"])]
        gkm = f"ambiguo ({len(comps)}), A = compl {hits or 'ninguna'}"
    vol, _ = gkm_kx.km_top_via_localization(
        fps, 3, [gkm_kx.default_general_weight(2),
                 gkm_kx.alt_general_weight(2)])

    edges, kcs, bad_edges = [], [], 0
    for i, j, als in EA:
        wp, wq = verts[i]["weights"], verts[j]["weights"]
        cand, honest = edge_candidates(wp, wq, als)
        if not cand:
            bad_edges += 1
        edges.append(dict(p=verts[i]["label"], q=verts[j]["label"],
                          alpha=[list(a) for a in als],
                          mKC=sorted(str(x) for x in cand)))
        kcs.extend(cand)
    deg = Counter()
    for i, j, _ in EA:
        deg[i] += 1
        deg[j] += 1
    regular = all(deg[i] == 3 for i in range(len(verts)))
    nonpos = [e for e in edges if any(int(x) <= 0 for x in e["mKC"])]
    integral = all(Fraction(k).denominator == 1 for k in kcs)
    fano = bool(kcs) and bad_edges == 0 and all(k > 0 for k in kcs)
    idx = 0
    if integral:
        for k_ in kcs:
            idx = gcd(idx, int(k_))
    vol_s = str(vol) if vol is not None else None
    name = KNOWN.get((rho, idx, int(vol) if vol is not None
                      and vol.denominator == 1 else None)) if fano else None
    return dict(status="ok", gkm=gkm, max_delta=md, n_nonpos=len(nonpos),
                n_fixed=len(verts), n_edges=len(EA), regular=regular,
                bad_edges=bad_edges, integral=integral, fano=fano,
                rho=rho, index=idx, volume=vol_s, palindromic=pal,
                betti={str(k): v for k, v in sorted(poin.items())},
                known=name, edges=edges)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default="all")
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=7)
    ap.add_argument("--max-delta", type=int, default=4)
    ap.add_argument("--budget", type=float, default=3600)
    ap.add_argument("--out", default="search_fano_fp.json")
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
    print(f"{len(surfs)} superficies | dim 3 | Fano via grafo de fingerprints",
          flush=True)

    t0, rows, tally = time.time(), [], Counter()

    def dump():
        json.dump(dict(tally=dict(tally), rows=rows), open(a.out, "w"),
                  indent=1, default=str)

    for sname, rays in surfs:
        if time.time() - t0 > a.budget:
            print("[presupuesto agotado]", flush=True)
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
            if (s + 6) % 4:
                continue
            c2 = (s + 6) // 4
            if time.time() - t0 > a.budget:
                break
            try:
                _w, ch = quiet(exact_chambers, rays, c1, c2)
            except Exception:                            # noqa: BLE001
                continue
            for _sg, H in ch:
                if H is None or time.time() - t0 > a.budget:
                    continue
                if iv(c1, H) % 2 == 0:                   # c1.H impar
                    continue
                try:
                    r = analyse(rays, H, c1, c2, a.max_delta)
                except Exception as e:                   # noqa: BLE001
                    r = dict(status=f"error: {type(e).__name__}: {e}")
                tally[r["status"]] += 1
                if r["status"] != "ok":
                    continue
                tally["Fano" if r["fano"] else "no Fano"] += 1
                r.update(surface=sname, rays=[list(x) for x in rays],
                         c1=c1, c2=c2, H=H)
                rows.append(r)
                print(f"[{time.time()-t0:6.0f}s] {sname:<10} c1={c1} c2={c2} "
                      f"H={H}  {r['gkm']:<22} pts={r['n_fixed']} "
                      f"aristas={r['n_edges']}{'' if r['regular'] else ' (NO 3-reg)'}"
                      f"  rho={r['rho']} idx={r['index']} vol={r['volume']}  "
                      f"{'FANO' if r['fano'] else 'no Fano'}"
                      f"{'  -> ' + r['known'] if r['fano'] and r['known'] else ''}",
                      flush=True)
                dump()
    dump()

    print(f"\n{'=' * 78}")
    for k_, v_ in sorted(tally.items()):
        print(f"  {k_:<34} {v_}")
    groups = Counter()
    for r in rows:
        if r["fano"]:
            groups[(r["rho"], r["index"], r["volume"], r["gkm"],
                    r["known"] or "?")] += 1
    print("\n  FANO encontrados  (rho, indice, (-K)^3, tipo, identificacion):")
    for g, n in sorted(groups.items(), key=lambda t: (t[0][0], t[0][2])):
        print(f"    {g}   x{n}")
    print(f"  escrito {a.out}")


if __name__ == "__main__":
    main()

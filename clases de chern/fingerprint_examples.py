"""
fingerprint_examples.py -- corre el grafo de fingerprints (criterio A) en una
bateria de casos y lo contrasta con el grafo GKM.

CRITERIO A  (el bueno):  hay arista entre dos componentes conexas p, q si existe
un peso alpha de la representacion tangente tal que

        (1 - e^alpha)   divide   chi_p(L) - chi_q(L)      para TODO L

de la familia de e+2 twists { O, O(D_0), ..., O(D_{e-1}), O(D_0+D_1) }.  Es la
condicion GKM en K-teoria equivariante: si p y q estan unidos por una P^1
invariante de peso alpha, entonces
K_T(P^1) = {(f,g) : f = g mod (1 - e^alpha)}.

Para cada caso se reporta dim M, el rango de Picard del MODULI (b_2), las
aristas de A, y -- cuando el grafo GKM esta definido -- si coinciden.

    python fingerprint_examples.py
    python fingerprint_examples.py --only 3 --graphs
"""
import argparse
import io
import os
import sys
from contextlib import redirect_stdout

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# (etiqueta, rayos, c1, c2, H, max_delta)
CASES = [
    ("dP7 / dim2",
     [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 1, 0], 1, [2, 3, 2], 4),
    ("F0 / dim3",
     [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 1], 2, [1, 2], 4),
    ("dP7 -> V_7 / dim3",
     [(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)], [1, 1, 0], 2, [1, 3, 1], 4),
    ("Bl_3 P2 / dim3 AMBIGUO",
     [(1, 0), (2, 1), (1, 1), (1, 2), (0, 1), (-1, -1)], [1, 0, 0, 1], 1,
     [1, 4, 4, 2], 4),
    # el unico con una COMPONENTE FIJA DE DIMENSION POSITIVA: 6 puntos
    # aislados + una P^1 (poligono b=4).  Ahi el grafo GKM NO esta definido
    # (hay pesos tangentes nulos), pero la fingerprint si: esta indexada por
    # COMPONENTES CONEXAS, no por puntos fijos.
    ("P2+3 / dim3 con componente P^1",
     [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)], [1, 0, 0, 0], 1,
     [1, 3, 2, 1], 4),
    ("P2 / dim4",
     [(1, 0), (0, 1), (-1, -1)], [1], 2, [1], 4),
]


def gkm_info(rays, H, c1, c2, md, dimM):
    """Grafo GKM de referencia, si esta definido."""
    import gkm_kx
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, md, verbose=False)
    pts = []
    for L in d["layers"]:
        for en in L["entries"]:
            w = []
            for kk, m in (en.get("ext1_weights") or {}).items():
                if m > 0:
                    w.extend([tuple(int(x) for x in kk)] * m)
            pts.append(gkm_kx.FixedPoint(f"p{len(pts)+1}", w))
    if not pts:
        return None
    if any(any(all(c == 0 for c in w) for w in fp.weights) for fp in pts):
        return {"status": "no aplica: hay componentes de dim > 0"}
    if not gkm_kx.check_pairwise_independent(pts)[0]:
        return {"status": "no aplica: pesos tangentes dependientes"}
    xi = gkm_kx.default_general_weight(2)
    res = quiet(gkm_kx.build_edges, pts, xi)
    comps = res.get("completions") or []
    out = {"status": ("unico" if res["unique"]
                      else f"AMBIGUO ({len(comps)} completions)"),
           "n_completions": len(comps)}
    if res["unique"] and res["edges"]:
        out["edges"] = sorted(tuple(sorted(e["pair"])) for e in res["edges"])
        out["KC"] = sorted(int(e["KC"]) for e in res["edges"])
    else:
        out["edge_sets"] = [sorted(tuple(sorted(e["pair"])) for e in c["edges"])
                            for c in comps]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", type=int, default=None,
                    help="correr solo el caso n (1-based)")
    ap.add_argument("--graphs", action="store_true", help="generar los PNG")
    ap.add_argument("--outdir", default="plots")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                   # noqa: BLE001
        pass

    import fingerprints as fp

    cases = CASES if a.only is None else [CASES[a.only - 1]]
    rows = []
    for n, (lbl, rays, c1, c2, H, md) in enumerate(cases, 1):
        print(f"\n{'='*76}\n[{n}] {lbl}")
        print(f"    rayos {rays}")
        print(f"    c1={c1} c2={c2} H={H}")
        data = fp.build(rays, H, c1, c2, md)
        verts = data["vertices"]
        EA, EB, EC = fp.graph_edges(verts)

        # b_2 del MODULI por el ENSAMBLAJE BB (sobre componentes conexas).
        # OJO: gkm_kx.bb_poincare suma sobre ESTRATOS y sobrecuenta en cuanto
        # hay componentes de dimension positiva.
        from betti_bb import HD_of, assemble_entries, betti_dict
        from loci_cache import get_loci
        d = quiet(get_loci, rays, H, c1, c2, md, verbose=False)
        loci = [en for L in d["layers"] for en in L["entries"]]
        P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
        poin = betti_dict(P_)
        b2 = poin.get(2, 0)

        print(f"    dim M = {data['dimM']}   b_2(M) = {b2}   "
              f"P_t = {dict(sorted(poin.items()))}")
        print(f"    componentes conexas = {len(verts)}   "
              f"({data['cs']['n_isolated']} aisladas + "
              f"{data['cs']['n_components']} de dim>0)")
        print(f"    twists = {len(data['family'])}")
        print(f"    ARISTAS   A={len(EA)}   B={len(EB)}   C={len(EC)}")
        for (i, j, als) in EA:
            print(f"       A: {verts[i]['label']} -- {verts[j]['label']}"
                  f"   alpha en {[list(x) for x in als]}")

        g = gkm_info(rays, H, c1, c2, md, data["dimM"])
        if g is None:
            print("    GKM: moduli vacio")
        else:
            print(f"    GKM: {g['status']}")
            eA = sorted((verts[i]["idx"], verts[j]["idx"]) for i, j, _ in EA)
            if "edges" in g:
                same = (eA == sorted(tuple(x) for x in g["edges"]))
                print(f"       aristas GKM = {g['edges']}")
                print(f"       aristas A   = {eA}")
                print(f"       COINCIDEN: {same}")
                rows.append((lbl, data["dimM"], b2, len(verts), len(EA),
                             g["status"], "si" if same else "NO"))
            else:
                hits = [k for k, es in enumerate(g.get("edge_sets", []), 1)
                        if eA == sorted(tuple(x) for x in es)]
                print(f"       aristas A   = {eA}")
                print(f"       A coincide con la(s) completacion(es): "
                      f"{hits if hits else 'ninguna'}")
                rows.append((lbl, data["dimM"], b2, len(verts), len(EA),
                             g["status"],
                             f"compl {hits}" if hits else "ninguna"))
        if a.graphs:
            os.makedirs(a.outdir, exist_ok=True)
            safe = (lbl.replace(" ", "_").replace("/", "")
                    .replace(">", "").replace("-", ""))
            p = os.path.join(a.outdir, f"fp_{n}_{safe}.png")
            fp.draw(p, rays, c1, c2, data, EA, EB, EC)
            print(f"    -> {p}")

    print(f"\n{'='*76}\nRESUMEN")
    print(f"  {'caso':24s} {'dim':>3s} {'b2':>3s} {'comps':>5s} "
          f"{'A':>3s}  {'GKM':<22s} coincide")
    for r in rows:
        print(f"  {r[0]:24s} {r[1]:3d} {r[2]:3d} {r[3]:5d} {r[4]:3d}  "
              f"{r[5]:<22s} {r[6]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

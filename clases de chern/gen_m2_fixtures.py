"""
gen_m2_fixtures.py -- genera m2_fixtures.json con valores de referencia
calculados por el codigo Python, para que el selftest del paquete de
Macaulay2 (ToricSheafModuli.m2) compare contra numeros verificados en vez de
contra numeros escritos a mano.

Cada entrada lleva los INPUTS y los OUTPUTS esperados.  Si algun dia cambia
una convencion en el lado Python, se regenera esto y el selftest de M2 lo
detecta inmediatamente.

    python gen_m2_fixtures.py
    python gen_m2_fixtures.py --out ../m2/m2_fixtures.json
"""
import argparse
import io
import json
import os
import sys
from contextlib import redirect_stdout
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "calculo_numeros_de_betti"))
sys.path.insert(0, os.path.dirname(HERE))


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# ---------------------------------------------------------------- superficies
SURFACES = {
    "P2":    [(1, 0), (0, 1), (-1, -1)],
    "P1xP1": [(1, 0), (0, 1), (-1, 0), (0, -1)],
    "F1":    [(1, 0), (0, 1), (-1, 1), (0, -1)],
    "dP7":   [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
    "dP6":   [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
    # la del ejemplo trabajado: NO empieza por (1,0),(0,1) tras el blowup,
    # asi que ejercita normalizeRays
    "P2+3":  [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)],
    "P2+3b": [(1, 0), (1, 1), (1, 2), (0, 1), (-1, 0), (-1, -1)],
}


def surface_fixtures():
    from betti_general import build_fan_from_rays, normalize_rays
    out = []
    for name, rays in SURFACES.items():
        fan, D, M = build_fan_from_rays(rays)
        k = len(fan.pic_basis)
        e = len(rays)

        def iv(x, y):
            return int(sum(x[p] * y[q] * M[p][q]
                           for p in range(k) for q in range(k)))

        # autointersecciones D_i^2 en coordenadas crudas
        selfint = [iv(D[i], D[i]) for i in range(e)]
        # clase canonica: -K = sum D_i
        mK = [sum(D[i][j] for i in range(e)) for j in range(k)]
        out.append(dict(
            name=name,
            rays=[list(r) for r in rays],
            normalized=[list(r) for r in normalize_rays([tuple(r) for r in rays])],
            rho=k,
            nrays=e,
            intMatrix=[[int(x) for x in row] for row in M],
            DinBasis=[[int(x) for x in d] for d in D],
            selfInt=selfint,
            minusK=[int(x) for x in mK],
            minusKSq=iv(mK, mK),
        ))
    return out


def moduli_fixtures():
    """dim M, c1^2, c1.H, discriminante, H.D_rho para casos concretos."""
    from betti_general import build_fan_from_rays
    cases = [
        ("P2+3", [1, 0, 0, 0], 1, [1, 3, 2, 1]),
        ("P2+3", [0, 0, 0, 1], 3, [1, 3, 2, 1]),
        ("P2+3b", [0, 1, 0, 1], 1, [1, 2, 4, 4]),
        ("F1", [1, 1], 2, [1, 2]),
        ("dP6", [0, 1, 0, 1], 1, [2, 3, 3, 2]),
        ("dP7", [0, 1, 0], 1, [2, 3, 2]),
        ("P2", [1], 2, [1]),
    ]
    out = []
    for sname, c1, c2, H in cases:
        rays = SURFACES[sname]
        fan, D, M = build_fan_from_rays(rays)
        k = len(fan.pic_basis)
        e = len(rays)

        def iv(x, y):
            return int(sum(x[p] * y[q] * M[p][q]
                           for p in range(k) for q in range(k)))

        c1sq = iv(c1, c1)
        out.append(dict(
            surface=sname, rays=[list(r) for r in rays],
            c1=c1, c2=c2, H=H,
            c1Sq=c1sq,
            c1DotH=iv(c1, H),
            dimM=4 * c2 - c1sq - 3,
            disc=4 * c2 - c1sq,
            HdotD=[iv(H, D[i]) for i in range(e)],
            ample=all(iv(H, D[i]) > 0 for i in range(e)),
        ))
    return out


def wall_fixtures():
    from chambers_general import surface_data, numerical_walls
    from exact_chambers import exact_chambers
    cases = [
        ("F1", [1, 1], 2),
        ("dP6", [0, 1, 0, 1], 1),
        ("dP7", [0, 1, 0], 1),
        ("P2", [1], 2),
        ("P2+3", [1, 0, 0, 0], 1),
    ]
    out = []
    for sname, c1, c2 in cases:
        rays = SURFACES[sname]
        sd = surface_data(rays)
        walls = [list(map(int, f)) for f in numerical_walls(sd, c1, c2)]
        _w, ch = quiet(exact_chambers, rays, c1, c2)
        out.append(dict(
            surface=sname, rays=[list(r) for r in rays], c1=c1, c2=c2,
            nWalls=len(walls),
            walls=sorted(walls),
            nChambers=len(ch),
            chambers=sorted([list(map(int, H)) for _s, H in ch if H is not None]),
            nChambersNoOddH=sum(1 for _s, H in ch if H is None),
        ))
    return out


def polygon_fixtures():
    from polygon_space import polygon_poincare
    from poincare_m0n import poincare_M0
    out = dict(polygon=[], m0n=[])
    for b, w in [(3, [1, 1, 1]), (4, [1, 3, 4, 1]), (4, [1, 1, 3, 4]),
                 (5, [1, 1, 1, 1, 1]), (5, [1, 2, 2, 3, 3]),
                 (5, [1, 1, 2, 2, 3]), (5, [1, 1, 1, 2, 4]),
                 (6, [1, 1, 1, 1, 1, 1])]:
        P, how = polygon_poincare(b, w)
        out["polygon"].append(dict(b=b, w=w, betti=[int(x) for x in P],
                                   how=how))
    for n in range(4, 10):
        out["m0n"].append(dict(n=n, betti=[int(x) for x in poincare_M0(n)]))
    return out


def gkm_fixtures():
    """Puntos fijos (pesos) + todo lo que GKM deriva de ellos."""
    import gkm_kx
    from loci_cache import get_loci
    cases = [
        # (etiqueta, rayos, c1, c2, H, max_delta)
        ("dim3_48", SURFACES["P2+3b"], [0, 1, 0, 1], 1, [1, 2, 4, 4], 4),
        ("dim3_ambiguo", [(1, 0), (2, 1), (1, 1), (1, 2), (0, 1), (-1, -1)],
         [1, 0, 0, 1], 1, [1, 4, 4, 2], 4),
        ("dim3_dP6", SURFACES["dP6"], [0, 1, 0, 1], 1, [2, 3, 3, 2], 4),
    ]
    xi = gkm_kx.default_general_weight(2)
    xi2 = gkm_kx.alt_general_weight(2)
    out = []
    for lbl, rays, c1, c2, H, md in cases:
        rays = [tuple(r) for r in rays]
        d = quiet(get_loci, rays, H, c1, c2, md, verbose=False)
        pts = []
        for L in d["layers"]:
            for en in L["entries"]:
                w = []
                for kk, m in (en.get("ext1_weights") or {}).items():
                    if m > 0:
                        w.extend([[int(x) for x in kk]] * m)
                pts.append(dict(nPlus=en["n_plus"], nZero=en["n_zero"],
                                weights=sorted(w)))
        fps = [gkm_kx.FixedPoint(f"p{i}", p["weights"])
               for i, p in enumerate(pts)]
        rec = dict(label=lbl, rays=[list(r) for r in rays], c1=c1, c2=c2,
                   H=H, maxDelta=md, dimM=d["exp_dim"],
                   nFixed=len(pts), points=pts,
                   xi=list(xi), xiAlt=list(xi2))
        if pts and all(p["nZero"] == 0 for p in pts):
            rec["pairwiseIndependent"] = bool(
                gkm_kx.check_pairwise_independent(fps)[0])
            vol, _ = gkm_kx.km_top_via_localization(fps, d["exp_dim"],
                                                    [xi, xi2])
            rec["minusKTop"] = str(vol)
            poin = gkm_kx.bb_poincare(fps, xi)
            rec["bbPoincare"] = {str(k): int(v) for k, v in sorted(poin.items())}
            rec["rho"] = int(poin.get(2, 0))
            res = quiet(gkm_kx.build_edges, fps, xi)
            rec["nCompletions"] = len(res.get("completions") or [])
            rec["unique"] = bool(res["unique"])
            if res["unique"] and res["edges"]:
                kcs = sorted(int(e["KC"]) for e in res["edges"])
                rec["KC"] = kcs
                rec["nEdges"] = len(kcs)
                rec["fano"] = all(k < 0 for k in kcs)
                from math import gcd
                g = 0
                for k in kcs:
                    g = gcd(g, abs(k))
                rec["index"] = g
        out.append(rec)
    return out


def bb_fixtures():
    """Ensamblaje BB: estratos -> P_t.  Incluye el ejemplo trabajado."""
    from betti_bb import HD_of, assemble_layers, n_free_of
    from betti_corrected import _blocks
    from loci_cache import get_loci
    cases = [
        ("worked_dim3", [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)],
         [1, 0, 0, 0], 1, [1, 3, 2, 1], 4),
        ("worked_dim10", [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)],
         [0, 0, 0, 1], 3, [1, 3, 2, 1], 7),
    ]
    out = []
    for lbl, rays, c1, c2, H, md in cases:
        rays = [tuple(r) for r in rays]
        HD = HD_of(rays, H)
        d = quiet(get_loci, rays, H, c1, c2, md, verbose=False)
        P, comps, iso, sk = assemble_layers(d["layers"], HD)
        strata = []
        for L in d["layers"]:
            for en in L["entries"]:
                bl = [sorted(int(x) for x in b)
                      for b in _blocks(en["pattern"]) if b]
                strata.append(dict(
                    d=L["d"], nPlus=en["n_plus"], nZero=en["n_zero"],
                    nFree=en.get("n_free", n_free_of(en)),
                    blocks=bl, deltas=[int(x) for x in en["deltas"]]))
        out.append(dict(label=lbl, rays=[list(r) for r in rays],
                        c1=c1, c2=c2, H=H, maxDelta=md,
                        dimM=d["exp_dim"], HdotD=[int(x) for x in HD],
                        nStrata=len(strata), strata=strata,
                        betti=[int(x) for x in P],
                        nIsolated=iso, nComponents=len(comps),
                        nBoundary=sk))
    return out


def normal_fixtures():
    """normal_degrees: P^3 sintetico + un caso real con curva fija."""
    import normal_degrees as nd
    out = dict(synthetic=[], real=[])

    # P^2 con pesos (0,0,1): recta + punto;  P^3 con (0,0,1,1): dos rectas
    out["synthetic"].append(dict(
        label="P2_weights_001", n=2, expectedVol="9",
        components=[
            dict(name="L", weights=[[0], [1]], nZero=1, d={"1": 1}),
            dict(name="pt", weights=[[-1], [-1]], nZero=0, d={}),
        ]))
    out["synthetic"].append(dict(
        label="P3_weights_0011", n=3, expectedVol="64", expectedC1C2="24",
        components=[
            dict(name="L1", weights=[[0], [1], [1]], nZero=1, d={"1": 2}),
            dict(name="L2", weights=[[0], [-1], [-1]], nZero=1, d={"-1": 2}),
        ]))

    reales = [
        ("P2+3_H1321", [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)],
         [1, 0, 0, 0], 1, [1, 3, 2, 1]),
        ("P2+3_H1331", [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)],
         [1, 0, 0, 0], 1, [1, 3, 3, 1]),
    ]
    for lbl, rays, c1, c2, H in reales:
        rays = [tuple(r) for r in rays]
        comps, dim, sk = nd.components_of(rays, H, c1, c2, 4)
        r = nd.solve_degrees(comps, dim)
        out["real"].append(dict(
            label=lbl, rays=[list(r_) for r_ in rays], c1=c1, c2=c2, H=H,
            dimM=dim,
            components=[dict(
                name=c.name, nZero=c.n_zero, kind=c.kind,
                normal=[[list(chi), rk] for chi, rk in c.normal])
                for c in comps],
            status=r["status"],
            # estructurado (no como cadena) para que el lado M2 compare sin
            # depender del formato de repr de listas de cada lenguaje
            degreeList=[dict(comp=nm, chi=list(chi), value=str(v))
                        for (nm, chi), v in sorted(r.get("degrees", {}).items())],
            degK={k: str(v) for k, v in (r.get("degK") or {}).items()},
            volume=str(r.get("volume")),
        ))
    return out


# ------------------------------------------------------------------ a M2
def to_m2(obj, indent=0):
    """Serializa a literales de Macaulay2.  M2 base no trae parser JSON, asi
    que el dato se emite como fuente M2 y se carga con `load`."""
    pad = " " * indent
    if obj is None:
        return "null"
    if obj is True:
        return "true"
    if obj is False:
        return "false"
    if isinstance(obj, str):
        return '"' + obj.replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(obj, int):
        return str(obj)
    if isinstance(obj, float):
        f = Fraction(obj).limit_denominator(10 ** 9)
        return f"({f.numerator}/{f.denominator})"
    if isinstance(obj, Fraction):
        return (str(obj.numerator) if obj.denominator == 1
                else f"({obj.numerator}/{obj.denominator})")
    if isinstance(obj, (list, tuple)):
        if not obj:
            return "{}"
        simple = all(isinstance(x, (int, str, bool)) or x is None for x in obj)
        if simple:
            return "{" + ", ".join(to_m2(x) for x in obj) + "}"
        inner = (",\n" + pad + "  ").join(to_m2(x, indent + 2) for x in obj)
        return "{\n" + pad + "  " + inner + "\n" + pad + "}"
    if isinstance(obj, dict):
        if not obj:
            return "new HashTable from {}"
        items = (",\n" + pad + "  ").join(
            f'"{k}" => {to_m2(v, indent + 2)}' for k, v in obj.items())
        return ("new HashTable from {\n" + pad + "  " + items
                + "\n" + pad + "}")
    raise TypeError(f"no se como pasar {type(obj).__name__} a M2")


def write_m2(data, path):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("-- m2_fixtures.m2  --  GENERADO por gen_m2_fixtures.py\n")
        fh.write("-- NO editar a mano: se regenera con\n")
        fh.write("--     python gen_m2_fixtures.py\n")
        fh.write("--\n")
        fh.write("-- Valores de referencia calculados por el codigo Python del\n")
        fh.write("-- proyecto.  El selftest de ToricSheafModuli.m2 compara sus\n")
        fh.write("-- resultados contra estos, asi que un cambio de convencion\n")
        fh.write("-- en cualquiera de los dos lados salta inmediatamente.\n\n")
        fh.write("fixtures = " + to_m2(data) + "\n")
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "m2", "m2_fixtures.json"))
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    data = {}
    steps = [
        ("surfaces", surface_fixtures),
        ("moduli", moduli_fixtures),
        ("walls", wall_fixtures),
        ("polygons", polygon_fixtures),
        ("bb", bb_fixtures),
        ("gkm", gkm_fixtures),
        ("normal", normal_fixtures),
    ]
    for key, fn in steps:
        print(f"  {key} ...", end="", flush=True)
        try:
            data[key] = fn()
            n = len(data[key]) if isinstance(data[key], list) else "ok"
            print(f" {n}")
        except Exception as exc:                            # noqa: BLE001
            print(f" FALLO: {type(exc).__name__}: {exc}")
            data[key] = None

    json.dump(data, open(a.out, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False)
    print(f"\nescrito {a.out}")
    m2path = os.path.splitext(a.out)[0] + ".m2"
    write_m2(data, m2path)
    print(f"escrito {m2path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

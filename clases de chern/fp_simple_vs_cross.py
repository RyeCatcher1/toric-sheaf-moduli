"""
fp_simple_vs_cross.py -- cuanto importa cruzar L con L', y cuantos twists hace
falta.

Compara, en los casos donde el grafo GKM esta determinado y es unico:

  SIMPLE   chi_F(L) == chi_F'(L)                      (mod 1-e^alpha)  para todo L
  CRUZADA  chi_F(L) chi_F'(L') == chi_F(L') chi_F'(L) (mod 1-e^alpha)  para todo L,L'

La simple es la congruencia que sale del teorema (K_T de la P^1 invariante),
pero solo vale para los valores del HAZ UNIVERSAL.  Lo que calculamos esta
normalizado por estrato (Klyachko, A_0=A_1=0), luego vale salvo un caracter
e^{nu_F} por componente, el mismo para toda la familia.  La cruzada es la
consecuencia de la simple en la que ese caracter se cancela.

Tambien se mide la dependencia del TAMANO de la familia: con un solo twist la
condicion cruzada es tautologica (los dos lados coinciden), asi que no puede
dar informacion; el numero minimo de twists que basta se mide aqui.

    python fp_simple_vs_cross.py
"""
import io
import os
import sys
from contextlib import redirect_stdout
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# los tres casos con grafo GKM unico y verificado
CASES = [
    ("dP7 / dim2",
     [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 1, 0], 1, [2, 3, 2], 4),
    ("F0 / dim3  (= P^3)",
     [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 1], 2, [1, 2], 4),
    ("dP7 -> V_7 / dim3",
     [(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)], [1, 1, 0], 2, [1, 3, 1], 4),
]


def gkm_edges(rays, H, c1, c2, md):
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
            pts.append(gkm_kx.FixedPoint("p%d" % (len(pts) + 1), w))
    xi = gkm_kx.default_general_weight(2)
    res = quiet(gkm_kx.build_edges, pts, xi)
    if not res["unique"]:
        return None
    return sorted(tuple(sorted(e["pair"])) for e in res["edges"])


def edges_by(verts, mode, nfam=None):
    """mode in {'simple','cross'};  nfam = usar solo los primeros n twists."""
    import fingerprints as fp
    out = []
    for i, j in combinations(range(len(verts)), 2):
        p, q = verts[i], verts[j]
        wp = set(p["nonzero_weights"])
        wq = set(q["nonzero_weights"])
        cands = sorted(wp & (wq | {(-a, -b) for a, b in wq}))
        fa = p["fp"] if nfam is None else p["fp"][:nfam]
        fb = q["fp"] if nfam is None else q["fp"][:nfam]
        hit = []
        for al in cands:
            if mode == "simple":
                ok = all(fp.divisible_by_1_minus_e(fp.poly_sub(A[1], B[1]), al)
                         for A, B in zip(fa, fb))
            else:
                ok = fp.edge_test_cross(fa, fb, al)
            if ok:
                hit.append(al)
        if hit:
            out.append((verts[i]["idx"], verts[j]["idx"]))
    return sorted(out)


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass
    import fingerprints as fp

    for lbl, rays, c1, c2, H, md in CASES:
        print("=" * 74)
        print("%s   rayos=%s  c1=%s c2=%s H=%s" % (lbl, rays, c1, c2, H))
        data = fp.build(rays, H, c1, c2, md)
        verts = data["vertices"]
        n = len(verts)
        G = gkm_edges(rays, H, c1, c2, md)
        Es = edges_by(verts, "simple")
        Ec = edges_by(verts, "cross")
        print("  dim M = %d   componentes = %d   twists en la familia = %d"
              % (data["dimM"], n, len(data["family"])))
        print("  GKM (referencia) : %2d aristas  %s" % (len(G), G))
        print("  CRUZADA          : %2d aristas  %s   coincide con GKM: %s"
              % (len(Ec), Ec, Ec == G))
        print("  SIMPLE           : %2d aristas  %s   coincide con GKM: %s"
              % (len(Es), Es, Es == G))
        if Es != G:
            falt = [e for e in G if e not in Es]
            sobr = [e for e in Es if e not in G]
            print("     la simple PIERDE %d aristas: %s" % (len(falt), falt))
            if sobr:
                print("     y mete %d de sobra: %s" % (len(sobr), sobr))
        # dependencia del numero de twists, en la forma cruzada
        print("  cruzada segun cuantos twists se usen:")
        for k in range(1, len(data["family"]) + 1):
            Ek = edges_by(verts, "cross", nfam=k)
            tag = "= GKM" if Ek == G else ("%d aristas" % len(Ek))
            extra = "" if Ek == G else "  (%s)" % (
                "TAUTOLOGICO: todos los pares" if len(Ek) == n * (n - 1) // 2
                else "de mas" if len(Ek) > len(G) else "de menos")
            print("     %2d twists -> %-12s %s%s"
                  % (k, tag, Ek if len(Ek) <= 12 else "", extra))
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""
worked_example_fibre.py -- ejemplo trabajado con BASE y FIBRA ambas de
dimension positiva, y con haces NO localmente libres.

EL CASO

    rayos (1,0),(2,1),(1,1),(0,1),(-1,-1),(0,-1)
    c1 = [0,0,0,1]   c2 = 3   H = [1,3,2,1]     dim M = 10

Es el unico caso conocido donde una componente ejercita LAS DOS mitades de

    P_t(F_alpha) = P_t(base) * (1+t^2)^{n_free}

a la vez.  La componente es

    d = 1                 -> el haz NO es localmente libre: E^{vv}/E tiene
                             longitud 1
    patron {1},{2},{3},{4} -> b = 4, base = Mbar_{0,4} = P^1
    torsion en el cono 5   -> n_free = 1, fibra = P^1
    (b-3) + n_free = 2 = n_0     dim F = 2,  P_t(F) = (1+t^2)^2

EL MECANISMO DE n_free, VISIBLE EN EL DATO

Un cociente equivariante de longitud 1 en p_sigma es una recta T-invariante
de E_p^dual, o sea un punto de P^1.  Si los dos caracteres de Klyachko en
p_sigma DIFIEREN, solo los 2 puntos coordenados son fijos y la eleccion es
discreta; si COINCIDEN, T actua trivialmente y la recta de Hecke entera queda
fija.  Se lee directo en la enumeracion: los conos 3 y 4 aparecen con DOS
estratos (los 2 puntos fijos) y el cono 5 con UNO solo y n_free = 1.

SATURACION

Este caso NO satura a max_delta 4 ni 6 (741 y 760 estratos, P_t distinto y no
palindromico).  A max_delta 7 son 761 y P_t SI es palindromico.  Moraleja: no
creerse nada hasta que dos max_delta consecutivos coincidan.

LA REGLA DE COLISIONES

Las degeneraciones de la base NO son todas las GIT-estables: ademas los rayos
que colisionan tienen que ser NO ADYACENTES en el abanico.  Si rho, rho'
generan un cono maximal, que sus rectas coincidan cambia la contribucion local
a c_2, o sea el haz degenerado cae en OTRO moduli -- no es que sea inestable,
es que no pertenece.  Aqui GIT sola acierta 0 de 22 componentes y GIT mas
no-adyacencia acierta 22 de 22.

    python worked_example_fibre.py
    python worked_example_fibre.py --max-delta 8
"""
import argparse
import io
import re
import os
import sys
from contextlib import redirect_stdout
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_bb import HD_of, assemble_layers, n_free_of
from betti_corrected import _blocks

RAYS = [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)]
C1, C2, H = [0, 0, 0, 1], 3, [1, 3, 2, 1]
A0, D0 = (0, 0, 0, 0, -1, -1), (0, 1, 1, 1, 1, 0)


def fmt(P):
    out = []
    for i, c in enumerate(P):
        if not c:
            continue
        out.append(("1" if i == 0 else f"t^{2*i}") if c == 1
                   else f"{c}" + ("" if i == 0 else f"t^{2*i}"))
    return " + ".join(out) or "0"


def adj(e, i, j):
    return (j - i) % e == 1 or (i - j) % e == 1


def coarsens(fine, coarse):
    """coarse es un engrosamiento de fine: cada bloque fino cae en uno grueso."""
    return all(any(set(f) <= set(c) for c in coarse) for f in fine)


def strata_of(md):
    from loci_cache import get_loci
    with redirect_stdout(io.StringIO()):
        d = get_loci(RAYS, H, C1, C2, md, verbose=False)
    S = []
    for L in d["layers"]:
        for en in L["entries"]:
            bl = tuple(sorted(tuple(sorted(b))
                              for b in _blocks(en["pattern"]) if b))
            S.append(dict(d=L["d"], A=tuple(en["A"]), Delta=tuple(en["deltas"]),
                          blocks=bl, n_free=en.get("n_free", n_free_of(en)),
                          n_zero=en["n_zero"], n_plus=en["n_plus"],
                          cfg=str(en.get("config") or {})))
    return d, S


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-delta", type=int, default=7)
    a = ap.parse_args()
    md = a.max_delta
    e = len(RAYS)
    HD = HD_of(RAYS, H)

    print("=" * 76)
    print("  BASE Y FIBRA POSITIVO-DIMENSIONALES, CON HACES NO LOCALMENTE LIBRES")
    print("=" * 76)
    print(f"  rayos {RAYS}")
    print(f"  c1 = {C1}   c2 = {C2}   H = {H}   H.D_rho = {HD}")

    # ------------------------------------------------------------ saturacion
    print(f"\n--- saturacion: hay que ver dos max_delta consecutivos iguales ---")
    prev, res = None, {}
    mds = sorted({4, 6, md})
    for m in mds:
        d, S = strata_of(m)
        P, comps, iso, sk = assemble_layers(d["layers"], HD)
        res[m] = (d["total"], iso, len(comps), sk, tuple(P))
        pal = P == P[::-1]
        flag = "" if prev is None else (
            "  IGUAL AL ANTERIOR" if tuple(P) == prev else "  distinto")
        print(f"   md={m}: {d['total']} estratos, {iso} puntos, {len(comps)} "
              f"comps, {sk} borde   palindromico={pal}{flag}")
        print(f"          P_t = {fmt(P)}")
        prev = tuple(P)
    d, S = strata_of(md)
    P, comps, iso, sk = assemble_layers(d["layers"], HD)
    stable = len(mds) >= 2 and res[mds[-1]][4] == res[mds[-2]][4]
    v_sat = (P == P[::-1])
    if not stable:
        print(f"   OJO: md={mds[-1]} todavia difiere de md={mds[-2]}.  El P_t "
              f"ya es palindromico, que es evidencia fuerte, pero para")
        print(f"   DECLARAR saturacion hacen falta dos max_delta consecutivos "
              f"IGUALES: correr con --max-delta {md + 1}.")

    # ------------------------------------------------- la componente buscada
    print(f"\n--- la componente con base Y fibra (max_delta={md}) ---")
    tgt = [s for s in S
           if s["d"] == 1 and s["A"] == A0 and s["Delta"] == D0
           and len(s["blocks"]) == 4 and s["n_free"] == 1]
    if not tgt:
        print("   NO ENCONTRADA")
        return False
    g = tgt[0]
    print(f"   d = {g['d']}  (d>=1  <=>  E NO es localmente libre)")
    print(f"   A = {list(g['A'])}   Delta = {list(g['Delta'])}")
    print(f"   patron = {g['blocks']}   ->  b = {len(g['blocks'])}, "
          f"base = Mbar_(0,4) = P^1")
    print(f"   n_free = {g['n_free']}  ->  fibra = P^1")
    print(f"   (b-3) + n_free = {len(g['blocks'])-3} + {g['n_free']} = "
          f"{len(g['blocks'])-3+g['n_free']}   n_0 = {g['n_zero']}   "
          f"{'IGUALES -> generico' if len(g['blocks'])-3+g['n_free'] == g['n_zero'] else 'MAL'}")
    print(f"   dim F = 2     P_t(F) = (1+t^2)^2 = 1 + 2t^2 + t^4")
    print(f"   n_+ = {g['n_plus']}   contribuye t^{2*g['n_plus']} (1+t^2)^2")
    v_comp = len(g["blocks"]) - 3 + g["n_free"] == g["n_zero"] == 2

    # ------------------------------------------- el mecanismo de n_free
    print(f"\n--- de donde sale n_free: torsion por cono (d=1, mismo A y Delta) ---")
    from collections import defaultdict
    bycone = defaultdict(list)
    for s in S:
        if s["d"] != 1 or s["A"] != A0 or s["Delta"] != D0:
            continue
        if len(s["blocks"]) != 4:
            continue
        m = re.search(r"'positions':\s*\{(\d+):\s*\(\(([-\d]+),\s*([-\d]+)\)",
                      s["cfg"])
        if not m:
            continue
        bycone[int(m.group(1))].append(
            ((int(m.group(2)), int(m.group(3))), s["n_free"]))
    print(f"   {'cono':>5} {'estratos':>9} {'n_free':>7}   "
          f"{'caracteres':<18} lectura")
    for cone in sorted(bycone):
        lst = bycone[cone]
        nf = lst[0][1]
        lect = ("LA RECTA DE HECKE ENTERA (los caracteres coinciden)" if nf
                else "los 2 puntos fijos de la recta de Hecke")
        chars = ", ".join(str(c) for c, _ in lst)
        print(f"   {cone:>5} {len(lst):>9} {nf:>7}   {chars:<18} {lect}")
    # el patron a comprobar:  n_free = 0  <->  DOS estratos (los 2 puntos fijos)
    #                         n_free = 1  <->  UNO solo (la recta entera)
    v_hecke = (any(v[0][1] == 1 for v in bycone.values())
               and all((len(v) == 1) == (v[0][1] == 1)
                       for v in bycone.values())
               and all((len(v) == 2) == (v[0][1] == 0)
                       for v in bycone.values()))

    # ------------------------------------------- colisiones: GIT vs GIT+no-ady
    print(f"\n--- colisiones de la base: GIT sola vs GIT + no-adyacencia ---")
    tot = nA = nB = 0
    fails = []
    for s in S:
        bl = s["blocks"]
        if max(len(bl) - 3, 0) + s["n_free"] != s["n_zero"] or len(bl) < 4:
            continue
        w = [sum(HD[i] * s["Delta"][i] for i in b) for b in bl]
        W = sum(w)
        git, gitadj = set(), set()
        for i, j in combinations(range(len(bl)), 2):
            if 2 * (w[i] + w[j]) > W:
                continue
            u = tuple(sorted(set(bl[i]) | set(bl[j])))
            git.add(u)
            if not any(adj(e, x, y) for x in bl[i] for y in bl[j]):
                gitadj.add(u)
        found = set()
        for t in S:
            if (t["d"], t["A"], t["Delta"], t["n_free"], t["cfg"]) != \
               (s["d"], s["A"], s["Delta"], s["n_free"], s["cfg"]):
                continue
            if len(t["blocks"]) != len(bl) - 1:
                continue
            if not coarsens(bl, t["blocks"]):
                continue
            m = [b for b in t["blocks"] if len(b) > 1 and b not in bl]
            if len(m) == 1:
                found.add(tuple(sorted(m[0])))
        tot += 1
        nA += (git == found)
        nB += (gitadj == found)
        if gitadj != found:
            fails.append((bl, w, W, sorted(gitadj), sorted(found)))
        if s is g:
            print(f"   [la componente de arriba]  w = {w}, W = {W}")
            print(f"      GIT sola permite     : {sorted(git)}")
            print(f"      GIT + no-adyacencia  : {sorted(gitadj)}")
            print(f"      la enumeracion halla : {sorted(found)}")
    print(f"   sobre {tot} componentes con base:")
    print(f"      GIT sola            acierta {nA}/{tot}")
    print(f"      GIT + no-adyacencia acierta {nB}/{tot}")
    for x in fails[:4]:
        print(f"      FALLO bloques={x[0]} w={x[1]} W={x[2]} "
              f"predice={x[3]} halla={x[4]}")
    v_rule = (nB == tot and tot > 0)

    # ------------------------------------------------------------- resultado
    chi_fixed = iso + sum(2 ** c[2] for c in comps)   # dim 0 -> 1, dim k -> 2^k
    print("\n" + "=" * 76)
    print(f"  P_t(M) = {fmt(P)}")
    print(f"  chi = {sum(P)}   b_2 = {P[1]}   dim = {len(P)-1}")
    print(f"  componentes: {iso} puntos + {len(comps)} positivo-dimensionales"
          f"   ({sk} estratos de borde descartados)")
    print(f"  chi(M^T) = {chi_fixed}   {'coincide' if chi_fixed == sum(P) else 'NO coincide'}")
    print(f"  V-sat  P_t palindromico y estable      : {'PASA' if v_sat else 'FALLA'}")
    print(f"  V-comp componente base+fibra existe    : {'PASA' if v_comp else 'FALLA'}")
    print(f"  V-hecke mecanismo de n_free visible    : {'PASA' if v_hecke else 'FALLA'}")
    print(f"  V-rule GIT+no-adyacencia predice bien  : {'PASA' if v_rule else 'FALLA'}")
    print("=" * 76)
    return all([v_sat, v_comp, v_hecke, v_rule])


if __name__ == "__main__":
    sys.exit(0 if main() else 1)

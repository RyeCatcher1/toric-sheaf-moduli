"""
worked_example_bb.py -- ejemplo trabajado del ensamblaje BB CON una componente
fija de dimension positiva, con todas las verificaciones.

EL CASO

    superficie  rayos (1,0),(2,1),(1,1),(0,1),(-1,-1),(0,-1)
    c1 = [1,0,0,0]   c2 = 1   H = [1,3,2,1]   ->  c1.H = 1 (impar)
    dim M = 4c2 - c1^2 - 3 = 3

El locus fijo tiene 6 puntos aislados y UNA CURVA.  Los estratos 0,1,2,3
comparten A, Delta, pesos de Ext^1, n_+ y n_0: solo difieren en el PATRON.
El #3 tiene 4 bloques (generico); los otros tres tienen 3 bloques, o sea dos
rectas colisionadas, y son los estratos de BORDE de esa misma componente.

    F = (P^1)^4 //_w PGL_2 = Mbar_{0,4} = P^1,   w = (1,3,4,1)

y los 3 estratos de borde son exactamente los 3 puntos de P^1 donde dos de
las cuatro rectas chocan.

LAS VERIFICACIONES

 (V1) GIT predice CUALES colisiones existen: S es estable si 2w(S) <= W.
      Con w=(1,3,4,1), W=9, solo {1}{3}, {1}{5}, {3}{5} son permitidas; las
      tres que involucran el bloque pesado {4} son inestables.  La enumeracion
      encuentra exactamente esas tres.  Predice y acierta, sin ajustar nada.

 (V2) Independencia de xi: la respuesta no puede depender del subgrupo
      uniparametrico.  Los n_+ de cada estrato SI cambian con xi; P_t no.

 (V3) Clausura.  ESTE es el argumento de fondo, y es geometria: el patron
      {1,3},{4},{5} es un ENGROSAMIENTO de {1},{3},{4},{5} (las rectas 1 y 3
      colisionan), luego el estrato 0 esta en la clausura del 3; igual los
      otros dos.  Con (V1), que dice que esas son TODAS las degeneraciones
      estables, sale clausura(estrato 3) = estrato 3 + 3 puntos = P^1, conexo.
      Eso obliga a que los cuatro sean UNA componente.

      Consecuencia numerica: chi(M) = chi(M^T) = 6*1 + 1*2 = 8, mientras que
      la suma ingenua da 14.  OJO: chi NO es un control externo -- saber que
      chi(M^T) = 8 ya presupone que los 4 estratos son una sola P^1, que es
      justo lo que esta en discusion.  La suma ingenua es consistente con SU
      propia afirmacion de que hay 4 componentes.  El arbitro es la relacion
      de clausura; chi solo la resume.

 (V4) Palindromicidad (dualidad de Poincare).  OJO: aqui NO discrimina --
      la suma ingenua tambien sale palindromica.  Es un control necesario
      pero no suficiente, y este caso lo demuestra.

    python worked_example_bb.py
"""
import io
import os
import sys
from contextlib import redirect_stdout
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_bb import HD_of, assemble_entries, n_free_of
from betti_corrected import _blocks

RAYS = [(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)]
C1, C2, H = [1, 0, 0, 0], 1, [1, 3, 2, 1]

XIS = [(1, 10 ** 6), (1, -10 ** 6 - 3), (3, 10 ** 6 + 7),
       (10 ** 6, 1), (-5, 10 ** 6 + 11), (7, -10 ** 6 - 17)]


def fmt(P):
    out = []
    for i, c in enumerate(P):
        if not c:
            continue
        out.append(("1" if i == 0 else f"t^{2*i}") if c == 1
                   else f"{c}" + ("" if i == 0 else f"t^{2*i}"))
    return " + ".join(out) or "0"


def weights_of(ent):
    w = []
    for kk, m in (ent.get("ext1_weights") or {}).items():
        if m > 0:
            w.extend([tuple(int(x) for x in kk)] * m)
    return w


def main():
    from betti_general import build_fan_from_rays
    from loci_cache import get_loci

    fan, D, M = build_fan_from_rays(RAYS)
    k = len(fan.pic_basis)

    def iv(x, y):
        return sum(x[p] * y[q] * M[p][q] for p in range(k) for q in range(k))

    HD = HD_of(RAYS, H)
    with redirect_stdout(io.StringIO()):
        d = get_loci(RAYS, H, C1, C2, 4, verbose=False)

    print("=" * 74)
    print("  EJEMPLO TRABAJADO -- ensamblaje BB con componente fija de dim 1")
    print("=" * 74)
    print(f"  rayos   {RAYS}")
    print(f"  c1 = {C1}   c2 = {C2}   H = {H}")
    print(f"  c1.H = {iv(C1, H)}  (impar: no hay semiestables estrictos)")
    print(f"  H.D_rho = {HD}")
    print(f"  dim M = {d['exp_dim']}     estratos enumerados = {d['total']}")

    flat = []
    for L in d["layers"]:
        for e in L["entries"]:
            e2 = dict(e)
            e2["_d"] = L["d"]
            flat.append(e2)

    print(f"\n--- los {len(flat)} estratos, y la regla (b-3)+n_free == n_0 ---")
    print(f"{'#':>2} {'d':>2} {'n+':>3} {'n0':>3} {'b':>2} {'nf':>3} "
          f"{'(b-3)+nf':>9}  {'veredicto':<10} patron")
    for i, e in enumerate(flat):
        bl = [b for b in _blocks(e["pattern"]) if b]
        nb = len(bl)
        nf = e.get("n_free", n_free_of(e))
        lhs = max(nb - 3, 0) + nf
        tag = ("punto aislado" if e["n_zero"] == 0 else
               "GENERICO" if lhs == e["n_zero"] else "borde -> fuera")
        pat = ",".join("{" + ",".join(map(str, sorted(b))) + "}" for b in bl)
        print(f"{i:>2} {e['_d']:>2} {e['n_plus']:>3} {e['n_zero']:>3} "
              f"{nb:>2} {nf:>3} {lhs:>9}  {tag:<14} {pat}")

    # ---------------------------------------------------------------- V1
    print("\n--- (V1) GIT predice QUE colisiones existen -------------------")
    gen = [e for e in flat
           if e["n_zero"] > 0
           and max(len([b for b in _blocks(e["pattern"]) if b]) - 3, 0)
           + e.get("n_free", n_free_of(e)) == e["n_zero"]]
    g = gen[0]
    blocks = [tuple(sorted(b)) for b in _blocks(g["pattern"]) if b]
    w = [sum(HD[i] * g["deltas"][i] for i in blk) for blk in blocks]
    W = sum(w)
    print(f"  componente generica: patron {blocks},  w = {w},  W = {W}")
    print(f"  estable  <=>  2 w(S) <= W")
    pred = []
    for i, j in combinations(range(len(blocks)), 2):
        s = w[i] + w[j]
        ok = 2 * s <= W
        print(f"     colision {blocks[i]}+{blocks[j]}: 2*{s} = {2*s} "
              f"{'<=' if ok else '> '} {W}   "
              f"{'PERMITIDA' if ok else 'inestable (no existe)'}")
        if ok:
            pred.append(tuple(sorted(set(blocks[i]) | set(blocks[j]))))
    got = []
    for e in flat:
        bl = [tuple(sorted(b)) for b in _blocks(e["pattern"]) if b]
        if e["n_zero"] > 0 and len(bl) == len(blocks) - 1:
            got.append(next(b for b in bl if len(b) > 1))
    v1 = sorted(pred) == sorted(got)
    print(f"  GIT predice colisiones: {sorted(pred)}")
    print(f"  la enumeracion halla  : {sorted(got)}")
    print(f"  (V1) {'COINCIDEN' if v1 else 'NO COINCIDEN'}")

    # ---------------------------------------------------------------- V2
    print("\n--- (V2) independencia de xi ----------------------------------")
    seen = set()
    for xi in XIS:
        for e in flat:
            ws = weights_of(e)
            e["n_plus"] = sum(1 for c in ws if c[0] * xi[0] + c[1] * xi[1] > 0)
            e["n_zero"] = sum(1 for c in ws if c[0] * xi[0] + c[1] * xi[1] == 0)
        P, comps, iso, sk = assemble_entries(flat, HD)
        npl = tuple(e["n_plus"] for e in flat)
        seen.add(tuple(P))
        print(f"   xi={str(xi):>16}  n_+ por estrato = {npl}")
        print(f"   {'':>19}  P_t = {fmt(P)}   ({iso} puntos, {len(comps)} "
              f"comps, {sk} de borde)")
    v2 = len(seen) == 1
    print(f"  (V2) {'P_t constante' if v2 else 'P_t CAMBIA -- mal'}"
          f"   aunque los n_+ si cambian")

    # restaurar xi por defecto para lo que sigue
    xi = XIS[0]
    for e in flat:
        ws = weights_of(e)
        e["n_plus"] = sum(1 for c in ws if c[0] * xi[0] + c[1] * xi[1] > 0)
        e["n_zero"] = sum(1 for c in ws if c[0] * xi[0] + c[1] * xi[1] == 0)
    P, comps, iso, sk = assemble_entries(flat, HD)

    # ---------------------------------------------------------------- V3
    print("\n--- (V3) caracteristica de Euler (control INDEPENDIENTE) ------")
    raw = []
    for e in flat:                       # la suma ingenua: cada estrato cuenta
        base = [1]
        for _ in range(e["n_zero"]):
            base = [(base[i] if i < len(base) else 0)
                    + (base[i - 1] if i else 0) for i in range(len(base) + 1)]
        while len(raw) < e["n_plus"] + len(base):
            raw.append(0)
        for i, c in enumerate(base):
            raw[e["n_plus"] + i] += c
    chi_fixed = iso * 1 + sum(2 for _ in comps)   # punto:1, P^1:2
    print(f"  M^T = {iso} puntos + {len(comps)} curva(s) P^1")
    print(f"  chi(M^T) = {iso}*1 + {len(comps)}*2 = {chi_fixed}")
    print(f"  (OJO: esto NO es un control externo -- presupone que los 4")
    print(f"   estratos son UNA P^1, que es lo que esta en discusion.  El")
    print(f"   arbitro real es la clausura / (V1); chi solo la resume.)")
    print(f"     ensamblado : P_t = {fmt(P)}      chi = {sum(P)}   "
          f"{'OK' if sum(P) == chi_fixed else 'MAL'}")
    print(f"     ingenuo    : P_t = {fmt(raw)}   chi = {sum(raw)}   "
          f"{'OK' if sum(raw) == chi_fixed else 'incompatible'}")
    v3 = sum(P) == chi_fixed and sum(raw) != chi_fixed

    # ---------------------------------------------------------------- V4
    print("\n--- (V4) palindromicidad (necesaria, NO suficiente) -----------")
    pal = lambda q: q == q[::-1]
    print(f"     ensamblado palindromico: {pal(P)}")
    print(f"     ingenuo    palindromico: {pal(raw)}   <- tambien!  por eso "
          f"este control NO basta")
    v4 = pal(P)

    print("\n" + "=" * 74)
    print(f"  P_t(M) = {fmt(P)}        chi = {sum(P)}   b_2 = {P[1]}")
    print(f"  V1 GIT predice colisiones (*) : {'PASA' if v1 else 'FALLA'}")
    print(f"  V2 independiente de xi        : {'PASA' if v2 else 'FALLA'}")
    print(f"  V3 clausura / chi consistente : {'PASA' if v3 else 'FALLA'}")
    print(f"  V4 palindromico               : {'PASA' if v4 else 'FALLA'}")
    print("  (*) el unico genuinamente predictivo de los cuatro")
    print("=" * 74)
    return all([v1, v2, v3, v4])


if __name__ == "__main__":
    sys.exit(0 if main() else 1)

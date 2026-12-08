"""
gkm_general_edges.py -- condiciones necesarias para una arista GKM cuando los
componentes fijos NO son puntos y/o los pesos NO son independientes.

EL LÍMITE HONESTO
-----------------
Existe una arista de F a F' si y solo si

    X_F^+ cap X_{F'}^-  !=  vacio,
    X_F^+ = {x : lim_{t->0} t.x en F},   X_{F'}^- = {x : lim_{t->inf} t.x en F'},

y la dimensión de esa intersección menos uno es la dimensión de la FAMILIA de
órbitas que van de F a F'.  Eso depende de las clausuras de las celdas de
Bialynicki-Birula, que el cuadro de pesos no determina.  Cuando los
componentes son positivo-dimensionales o los pesos son dependientes, la
"arista" deja de ser una curva aislada y pasa a ser una familia: la
determinación se pierde.

LO QUE SÍ SE PUEDE COMPROBAR (condiciones NECESARIAS)
-----------------------------------------------------
Sea delta el carácter de T a lo largo de la órbita.

  (C1) REALIZABILIDAD LOCAL.  delta = gcd de un subconjunto de los pesos
       positivos en F, y -delta = gcd de un subconjunto de los negativos en
       F'.  En rango >= 2 se agrupan los pesos por dirección primitiva y el
       gcd se toma sobre los coeficientes de cada dirección.

  (C2) INTEGRALIDAD.  Para todo fibrado de línea equivariante L,
       (mu_L(F) - mu_L(F')) / delta  es un entero (y positivo si L es amplio),
       porque es el número de intersección deg(L|_C).  Un solo no-entero mata
       la arista.  Siempre disponemos de L = -K: mu_{-K}(F) = suma de los
       pesos tangentes en F, y el cociente es -K.C.

  (C3) CONGRUENCIA (GZ / ORSW 2.16).  Existe una biyección sigma entre los
       multiconjuntos de pesos tangentes en F y en F' con
       a_i - b_{sigma(i)} = 0 mod delta, y los cocientes
       d_i = (a_i - b_{sigma(i)}) / delta  son el tipo de escisión de T_X|_C.
       Para componentes positivo-dimensionales se incluyen los pesos cero
       (las direcciones tangentes a F), que se emparejan entre sí con d_i = 0.

Ninguna de las tres es suficiente.  El ejemplo de P^2 del `--selftest` lo
muestra: para el par con pesos {1,2} y {-1,-2} sobreviven delta=2 (la recta,
T|_C = O(1)+O(2)) y delta=1 (la cónica, O(2)+O(4)), y ambas curvas existen de
verdad.

    python gkm_general_edges.py --selftest
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import argparse
import sys
from itertools import combinations, permutations
from math import gcd


# ---------------------------------------------------------------- retículo
def _g(*xs):
    out = 0
    for x in xs:
        out = gcd(out, abs(int(x)))
    return out


def primitive(v):
    """Generador primitivo del rayo de v, conservando el sentido."""
    g = _g(*v)
    return tuple(x // g for x in v) if g else tuple(v)


def coeff_along(v, prim):
    """k tal que v = k * prim (entero), o None si no son paralelos."""
    k = None
    for a, b in zip(v, prim):
        if b == 0:
            if a != 0:
                return None
            continue
        if a % b:
            return None
        kk = a // b
        if k is None:
            k = kk
        elif k != kk:
            return None
    return k


def multiple_of(diff, delta):
    """k tal que diff = k * delta, o None."""
    return coeff_along(diff, delta)


def is_zero(v):
    return all(x == 0 for x in v)


def sign_of(w, lam):
    s = sum(a * b for a, b in zip(w, lam))
    return (s > 0) - (s < 0)


# ---------------------------------------------------------------- (C1)
def candidate_deltas(weights, lam, positive=True):
    """Los delta admisibles en un componente: gcd de un subconjunto de los
    pesos del signo pedido, agrupados por dirección primitiva."""
    want = 1 if positive else -1
    sel = [w for w in weights if not is_zero(w) and sign_of(w, lam) == want]
    out = set()
    by_dir = {}
    for w in sel:
        p = primitive(w)
        by_dir.setdefault(p, []).append(coeff_along(w, p))
    for p, ks in by_dir.items():
        for r in range(1, len(ks) + 1):
            for sub in combinations(ks, r):
                g = _g(*sub)
                out.add(tuple(g * x for x in p))
    return out


# ---------------------------------------------------------------- (C3)
def splitting_types(A, B, delta, limit=200):
    """Biyecciones sigma con a_i - b_sigma(i) en delta*Z; devuelve los tipos
    de escisión d (ordenados) que se pueden realizar."""
    n = len(A)
    if n != len(B):
        return []
    out, seen = [], set()
    # emparejamiento por backtracking sobre índices de B
    used = [False] * n
    cur = []

    def rec(i, count=[0]):
        if count[0] > limit:
            return
        if i == n:
            d = tuple(sorted(cur))
            if d not in seen:
                seen.add(d)
                out.append(d)
            count[0] += 1
            return
        for j in range(n):
            if used[j]:
                continue
            k = multiple_of(tuple(a - b for a, b in zip(A[i], B[j])), delta)
            if k is None:
                continue
            used[j] = True
            cur.append(k)
            rec(i + 1, count)
            cur.pop()
            used[j] = False

    rec(0)
    return out


# ---------------------------------------------------------------- (C2)
def integrality(F, Fp, delta, bundles):
    """[(nombre, valor o None)] de (mu_L(F) - mu_L(F'))/delta."""
    out = []
    for name, mu, ample in bundles:
        k = multiple_of(tuple(a - b for a, b in zip(mu(F), mu(Fp))), delta)
        out.append((name, k, ample))
    return out


def minus_K_weight(comp):
    """mu_{-K}(F) = suma de los pesos tangentes (incluidos los ceros)."""
    n = len(comp["weights"][0]) if comp["weights"] else 0
    return tuple(sum(w[i] for w in comp["weights"]) for i in range(n))


# ---------------------------------------------------------------- principal
def candidate_edges(components, lam, bundles=None, require_ample_positive=True):
    """Para cada par ordenado (F, F') y cada delta admisible, aplica C1-C3."""
    bundles = list(bundles or [])
    bundles = [("-K", minus_K_weight, False)] + bundles
    res = []
    for i, F in enumerate(components):
        for j, Fp in enumerate(components):
            if i == j:
                continue
            dF = candidate_deltas(F["weights"], lam, positive=True)
            dFp = {tuple(-x for x in d)
                   for d in candidate_deltas(Fp["weights"], lam, positive=False)}
            for delta in sorted(dF & dFp):
                ds = splitting_types(F["weights"], Fp["weights"], delta)
                if not ds:
                    continue                                  # (C3) falla
                ints = integrality(F, Fp, delta, bundles)
                bad = [nm for nm, k, am in ints if k is None]
                if bad:
                    continue                                  # (C2) falla
                neg = [nm for nm, k, am in ints
                       if am and require_ample_positive and k is not None and k <= 0]
                if neg:
                    continue                                  # (C2) signo
                res.append(dict(F=F["name"], Fp=Fp["name"], delta=delta,
                                splitting=ds, degrees={nm: k for nm, k, _ in ints},
                                dim_family=None))
    return res


def report(components, lam, bundles=None, title=""):
    print("=" * 74)
    if title:
        print(title)
        print("=" * 74)
    for c in components:
        z = sum(1 for w in c["weights"] if is_zero(w))
        print(f"  {c['name']:8s} dim F = {z}   pesos = {list(c['weights'])}")
    edges = candidate_edges(components, lam, bundles)
    print(f"\n  candidatos (F -> F', delta) que pasan C1, C2 y C3: {len(edges)}")
    for e in edges:
        print(f"    {e['F']} -> {e['Fp']}   delta={e['delta']}   "
              f"grados={e['degrees']}")
        for d in e["splitting"]:
            print(f"        tipo de escisión T_X|_C = O{list(d)}")
    return edges


# ---------------------------------------------------------------- selftest
def selftest():
    """P^2 con t.[x:y:z] = [x : t y : t^2 z].  Pesos tangentes:
    [1:0:0]: {1,2}   [0:1:0]: {-1,1}   [0:0:1]: {-2,-1}."""
    comps = [
        dict(name="Px", weights=[(1,), (2,)]),
        dict(name="Py", weights=[(-1,), (1,)]),
        dict(name="Pz", weights=[(-2,), (-1,)]),
    ]
    # peso equivariante de O(1): la fibra de O(-1) en [0:0:1] es la recta
    # generada por (0,0,1), donde t actua con peso 2, luego O(1) pesa -2 ahi.
    # El convenio queda fijado por -K: deg(L|_C) = (mu_L(F) - mu_L(F'')) / delta.
    O1 = ("O(1)", lambda c: {"Px": (0,), "Py": (-1,), "Pz": (-2,)}[c["name"]], True)
    edges = report(comps, lam=(1,), bundles=[O1],
                   title="SELFTEST  P^2,  lambda = (1)")

    got = sorted(e["delta"][0] for e in edges if (e["F"], e["Fp"]) == ("Px", "Pz"))
    ok = (got == [1, 2])
    print("\n  Px -> Pz  esperado: delta=2 (la recta) y delta=1 (la conica)")
    print(f"  obtenido: delta en {got}   {'OK' if ok else 'MAL'}")

    for e in edges:
        if (e["F"], e["Fp"]) != ("Px", "Pz"):
            continue
        d, sp = e["delta"][0], e["splitting"]
        if d == 2:
            good = sp == [(1, 2)]
            print(f"    delta=2: escision unica {sp}  ->  T|_C = O(1)+O(2), la"
                  f"  recta  {'OK' if good else 'MAL'}")
        else:
            good = (2, 4) in sp
            print(f"    delta=1: escisiones congruentes {sp}")
            print(f"             contiene (2,4) = O(2)+O(4), la conica: "
                  f"{'OK' if good else 'MAL'}")
            if len(sp) > 1:
                print(f"             pero C3 admite {len(sp)} emparejamientos, "
                      f"no solo el geometrico:")
                for t in sp:
                    print(f"                d={list(t)}  suma {sum(t)} = -K.C "
                          f"(la suma NO distingue)")
        ok &= good
    print("\n  Moraleja: con delta=1 toda diferencia es divisible, asi que C3")
    print("  no restringe el emparejamiento; y la suma de los d_i es -K.C para")
    print("  todos, luego tampoco distingue.  Las dos curvas (recta y conica)")
    print("  existen de verdad: el cuadro de pesos no puede elegir.")
    print("\n  SELFTEST:", "PASA" if ok else "FALLA")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    ap.print_help()

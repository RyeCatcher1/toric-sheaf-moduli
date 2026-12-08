"""
test_lambda_prune.py -- los fibrados determinante lambda(u) deciden grafos GKM
que ni las cámaras ni las simetrías pueden decidir.

EL TEST
-------
Condición (C2) de gkm_general_edges: para toda L en Pic(M) y toda arista p--q
con carácter delta,   deg L|_C = ( mu_L(p) - mu_L(q) ) / delta   es un ENTERO.
Con L = -K eso es K.C (ya lo comprueba gkm_kx).  Aquí se usan además los
lambda(u) = det Rp_*(E (x) u), cuyos pesos salen del primer momento de
chi^T(X, F (x) u)  [lambda_bundles.py].

EL GAUGE -- la parte delicada
-----------------------------
La estructura equivariante de cada haz fijo está definida SALVO UN CARÁCTER:
torcer F_p por e^{m_p} desplaza el primer momento en  chi(F_p (x) u) * m_p.
La caché guarda un gauge por punto, no una linealización global del haz
universal, así que mu_{lambda(u)}(p) NO es comparable entre puntos tal cual.
(Se nota solo cuando los puntos fijos tienen (A, Delta) distintos: si todos
comparten gauge, como en el control, el desplazamiento se cancela solo.)

La salida limpia: chi(F (x) u) es CONSTANTE en el moduli, luego para dos
clases u, u' con  chi(F (x) u) = chi(F (x) u')  el desplazamiento es el mismo
y se cancela en la diferencia.  Es decir, se usa el fibrado honesto

    lambda(u) (x) lambda(u')^{-1},        mu = mu_{lambda(u)} - mu_{lambda(u')},

cuyos pesos SÍ son comparables entre puntos fijos.  El script agrupa las
clases por chi y usa todos los pares dentro de cada grupo.

RESULTADOS (2026-09-19)
-----------------------
  CONTROL  dP6, c1=[1,0,0,1], c2=1, H=[1,3,3,2].  Sobrevive UNA completion,
           K.C = {-2 x12}: exactamente la que eligió la simetría del hexágono.
           Confirmación independiente de las dos herramientas.

  ABIERTO  P2+3 (rayos (1,0),(2,1),(1,1),(0,1),(-1,0),(-1,-1)), c1=[1,0,0,1],
           c2=1, H=[1,3,4,2].  Ni cámaras ni simetrías deciden (|Aut| = 2, y
           las 10 cámaras comparten la ambigüedad).  lambda SÍ: sobrevive una
           sola, K.C = {-4 x2, -2 x8, 0 x2}.

    python test_lambda_prune.py
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import io
import os
import sys
from contextlib import redirect_stdout
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from gkm_general_edges import multiple_of
from lambda_bundles import chi_T, first_moment, sheaf_m_dicts


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def fixed_points(rays, H, c1, c2, max_delta=3):
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    pts = []
    for L in d["layers"]:
        for e in L["entries"]:
            w = []
            for kk, m in (e.get("ext1_weights") or {}).items():
                if m > 0:
                    w.extend([tuple(int(x) for x in kk)] * m)
            pts.append(dict(name=f"q{len(pts)}", weights=w, entry=e))
    return pts, d


def gauge_invariant_weights(rays, pts, twists):
    """mu por clase, y chi(F (x) u) por clase (constante en el moduli)."""
    mu, chi_u = {}, {}
    for nm, a in twists:
        ms, dims = [], set()
        for p in pts:
            ch = chi_T(rays, sheaf_m_dicts(p["entry"]), a)
            ms.append(first_moment(ch))
            dims.add(sum(ch.values()))
        mu[nm] = ms
        chi_u[nm] = dims.pop() if len(dims) == 1 else None
    return mu, chi_u


def prune(name, rays, H, c1, c2, max_delta=3, expect_kc=None):
    print("=" * 78)
    print(name)
    print(f"   rayos={rays}  H={H}  c1={c1}  c2={c2}")
    print("=" * 78)
    pts, _ = fixed_points(rays, H, c1, c2, max_delta)
    fps = [gkm_kx.FixedPoint(p["name"], p["weights"]) for p in pts]
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    comps = res["completions"]
    print(f"   {len(pts)} puntos fijos | {len(comps)} completions | "
          f"forzado={res['unique']}")

    e = len(rays)
    twists = [("O", [0] * e)]
    for s in (1, -1):
        for i in range(e):
            twists.append((f"O({'-' if s < 0 else ''}D{i})",
                           [s if j == i else 0 for j in range(e)]))
    print(f"   calculando chi^T para {len(twists)} clases u ...", flush=True)
    mu, chi_u = gauge_invariant_weights(rays, pts, twists)

    groups = {}
    for nm, _ in twists:
        if chi_u[nm] is not None:
            groups.setdefault(chi_u[nm], []).append(nm)
    pairs = [(a, b) for g in groups.values() for a, b in combinations(g, 2)]
    print(f"   chi(F(x)u) por clase: "
          f"{ {k: v for k, v in sorted(chi_u.items())} }")
    print(f"   pares con igual chi (el gauge se cancela): {len(pairs)}")

    alive = []
    for n, c in enumerate(comps, 1):
        kc = {str(x): y for x, y in c["KC_multiset"].items()}
        bad = 0
        for ed in c["edges"]:
            i, j = ed["pair"]
            delta = tuple(int(x) for x in ed["chi"])
            for A, B in pairs:
                dif = tuple((mu[A][i][t] - mu[B][i][t])
                            - (mu[A][j][t] - mu[B][j][t]) for t in (0, 1))
                if multiple_of(dif, delta) is None:
                    bad += 1
        tag = "SOBREVIVE" if not bad else f"muere ({bad} grados no enteros)"
        print(f"   completion {n}: K.C={kc}   {tag}")
        if not bad:
            alive.append(n)

    print(f"\n   completions que pasan (C2): {alive}")
    if len(alive) == 1:
        kc = {str(x): y for x, y in comps[alive[0] - 1]["KC_multiset"].items()}
        print(f"   => DECIDIDO.  K_M.C = {kc}")
        if expect_kc is not None:
            print(f"   => coincide con lo esperado ({expect_kc}): {kc == expect_kc}")
    elif not alive:
        print("   => NINGUNA sobrevive: revisar el gauge o la enumeración")
    return alive, comps


if __name__ == "__main__":
    prune("CONTROL  -- la simetría del hexágono ya lo resolvió",
          [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
          [1, 3, 3, 2], [1, 0, 0, 1], 1, expect_kc={"-2": 12})
    print()
    prune("ABIERTO  -- ni cámaras ni simetrías deciden",
          [(1, 0), (2, 1), (1, 1), (0, 1), (-1, 0), (-1, -1)],
          [1, 3, 4, 2], [1, 0, 0, 1], 1)

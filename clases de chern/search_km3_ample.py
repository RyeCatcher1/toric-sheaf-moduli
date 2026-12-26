"""
search_km3_ample.py -- massive scan for moduli  M(r=2, c1, c2)  on smooth
toric surfaces whose GKM/BB analysis gives

        dim M = 3   AND   -K_M  ample .

For every (surface, c1, c2, H) that lands there it records:

    surface (rays) , pic_rank , c1 (Pic basis) , c1^2 , c2 , H (Pic basis) ,
    H^2 , H.D_i , dim_M ,
    check_pairwise , check_finite , betti_palindromic , edges_unique ,
    -K_M nef? , -K_M ample? ,
    (-K_M)^{dim M}   (torus localisation) ,
    rank Pic(M) = b_2 ,
    index  = gcd_C ( -K_M . C )   over the invariant curves ,
    the multiset  { -K_M . C } , P_t(M) , #fixed points , #curves .

Surfaces: the del Pezzo / Hirzebruch presets, plus iterated blow-ups at
T-invariant points (star subdivision of a smooth 2-cone: insert  u+v  between
adjacent rays  u, v ), deduplicated up to rotation/reflection of the fan; the
frame is normalised so the first two rays are the standard basis (required by
build_fan_from_rays).

Search heuristics (in the order they prune, cheapest first)
----------------------------------------------------------
  H1  dim M = 4 c2 - c1^2 - 3 depends only on (c1, c2), never on the moduli.
      We want dim M = 3, so  c2 = (c1^2 + 6)/4  -- for each c1 there is AT MOST
      ONE c2.  We only ever evaluate that one; wrong-dimension cases never
      reach the expensive moduli computation.
  H2  M(c1) depends on c1 only mod 2 Pic(X) and up to sign (twist by a line
      bundle / dualising).  We take c1 over {0,1}^rho minus {0}, deduped by
      sign.
  H3  skip c1 whose coordinates are ALL odd (the c1 == (1,...,1) mod 2 class),
      and skip c1 in 2 Pic(X) (c1 . H forced even -- no fine moduli; with the
      {0,1} representatives that is just c1 = 0, already gone by H2).
  H4  Note  Delta_Bog = 4 c2 - c1^2 = 6  for every dim-3 case, so the numerical
      wall bound is T = 6 always: wall enumeration is cheap.
  H5  One H per chamber of the numerical-wall arrangement (numerical_walls_v2),
      each nudged to  c1 . H  ODD.  No blind H sampling.

Printing: every evaluated (surface, c1, c2, H) prints a line -- including the
nef / not-nef / undetermined ones.  Only genuinely different dimensions are
suppressed (they never occur given H1).  The CSV / JSON keep only the CLEAN
dim-3 & -K_M-ample hits.

Usage:
    python search_km3_ample.py                    # sensible defaults
    python search_km3_ample.py --max-rays 7 --c2-max 3 --time 1800
Outputs (streamed, so a partial run is still useful):
    km3_ample.csv , km3_ample.json
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import argparse
import csv
import io
import json
import math
import os
import sys
import time
from contextlib import redirect_stdout
from fractions import Fraction
from functools import reduce
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_general import build_fan_from_rays
from gkm_kx import fixed_points_from_moduli, analyze
from exact_chambers import exact_chambers
from numerical_walls_v2 import surface_from_QD


def _normalize_rays(rays):
    """Frame-change so the first two rays are (1,0),(0,1) -- required by
    build_fan_from_rays, which every downstream module here uses.  g = U^{-1}
    with U = [u0 | u1] (det +1 for a CCW smooth fan); an isomorphism of the
    surface, so all intersection theory is preserved."""
    u = [(int(a), int(b)) for a, b in rays]
    d = u[0][0] * u[1][1] - u[0][1] * u[1][0]
    if d != 1:
        return None                       # not CCW / not a lattice basis
    g = [[u[1][1], -u[1][0]], [-u[0][1], u[0][0]]]
    return tuple((g[0][0] * x + g[0][1] * y, g[1][0] * x + g[1][1] * y)
                 for x, y in u)


# --------------------------------------------------------------------------
#  base surfaces  (counter-clockwise ray order; consecutive rays span cones)
# --------------------------------------------------------------------------
BASES = {
    "P2":  [(1, 0), (0, 1), (-1, -1)],
    "F0":  [(1, 0), (0, 1), (-1, 0), (0, -1)],
    "F1":  [(1, 0), (0, 1), (-1, 1), (0, -1)],
    "F2":  [(1, 0), (0, 1), (-1, 2), (0, -1)],
    "F3":  [(1, 0), (0, 1), (-1, 3), (0, -1)],
    "dP7": [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
    "dP6": [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
    # NO Fano (–K solo nef / ni nef): weak del Pezzo de 7 rayos, K^2=5.
    "wdP5": [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)],
}

#: las superficies del Pezzo TORICAS (–K amplio) son exactamente estas 5.
FANO_BASES = {"P2", "F0", "F1", "dP7", "dP6"}


def _canon(rays):
    """Canonical key up to cyclic rotation + reflection of the ray cycle."""
    n = len(rays)
    cands = []
    for seq in (rays, rays[::-1]):
        for k in range(n):
            cands.append(tuple(seq[k:] + seq[:k]))
    return min(cands)


def star_subdivide(rays, i):
    """Blow up the T-fixed point of the cone (rays[i], rays[i+1])."""
    n = len(rays)
    u, v = rays[i], rays[(i + 1) % n]
    new = (u[0] + v[0], u[1] + v[1])
    return tuple(rays[:i + 1]) + (new,) + tuple(rays[i + 1:])


def _accept(rays):
    """Normalise the frame and confirm build_fan_from_rays is happy."""
    nr = _normalize_rays(rays)
    if nr is None:
        return None
    try:
        build_fan_from_rays(list(nr))
    except Exception:
        return None
    return nr


def parse_ray_sets(spec):
    """';'-separated ray sets, each '(a,b),(c,d),...'  ->  list of ray tuples."""
    import re
    out = []
    for chunk in spec.split(";"):
        pts = re.findall(r"\((-?\d+)\s*,\s*(-?\d+)\)", chunk)
        if pts:
            out.append([(int(a), int(b)) for a, b in pts])
    return out


def base_name(nm):
    """'dP7+b6+b7' -> 'dP7'  (blow-ups inherit their base's time budget)."""
    return nm.split("+")[0]


def generate_surfaces(max_rays, cap, names=None, extra=None, blowups=0):
    """names: subset of BASES (None = all).  extra: custom ray sets, added as
    extra1, ...  blowups: cuantos NIVELES de blow-up en puntos T-fijos generar
    a partir de las elegidas (0 = solo las elegidas, sin blow-ups)."""
    seen = set()
    out = []
    frontier = []          # (name, rays, nivel)
    roots = []
    for name, rays in BASES.items():
        if names is not None and name not in names:
            continue
        roots.append((name, rays))
    for i, rs in enumerate(extra or [], 1):
        roots.append((f"extra{i}", rs))

    for name, rays in roots:
        rays = _accept(rays)
        if rays is None:
            print(f"  (superficie {name} rechazada: no CCW / no lisa / "
                  f"primeros dos rayos no son base)")
            continue
        key = _canon(rays)
        if key in seen:
            continue
        seen.add(key)
        out.append((name, rays))
        frontier.append((name, rays, 0))

    while frontier and len(out) < cap:
        name, rays, lvl = frontier.pop(0)
        if lvl >= blowups or len(rays) >= max_rays:
            continue
        for i in range(len(rays)):
            nr = _accept(star_subdivide(rays, i))
            if nr is None:
                continue
            key = _canon(nr)
            if key in seen:
                continue
            seen.add(key)
            nm = f"{name}+b{len(nr)}"
            out.append((nm, nr))
            frontier.append((nm, nr, lvl + 1))
            if len(out) >= cap:
                break
    return out


# --------------------------------------------------------------------------
#  intersection helpers on the Pic basis
# --------------------------------------------------------------------------
def make_iv(int_matrix, k):
    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y]
                   for x in range(k) for y in range(k))
    return iv


def enumerate_c1_c2(int_matrix, k, c2_max, box=1, dedup_mod2=True):
    """Pares (c1, c2) que dan  dim M = 3  (heuristicas H1-H3).

    c1 recorre  [-box, box]^k \\ {0}  (box=1 -> {0,1}^k, una repr. por clase).
    Se exige  c1^2 = 2 mod 4  (=> c2 = (c1^2+6)/4 entero) con  1 <= c2 <= c2_max,
    c1 NO todas impares (H3), y c1 no en 2 Pic(X) (para que c1.H sea impar).

    dedup_mod2: quedarse con UNA repr. por clase de  c1 mod 2 Pic(X) -- la de
    menor |c1^2| (=> menor c2).  M(c1) ~= M(c1 + 2L) por twist, asi que con
    dedup no se pierde ningun moduli; sin dedup (--all-c1) salen todas las
    repr., util para verificar la invariancia por twist."""
    iv = make_iv(int_matrix, k)
    basis = [[1 if j == i else 0 for j in range(k)] for i in range(k)]
    raw = []
    for coeff in product(range(-box, box + 1), repeat=k):
        if not any(coeff):
            continue
        c1 = list(coeff)
        if all(x % 2 == 1 for x in c1):                   # H3: c1 todas impares
            continue
        s = iv(c1, c1)
        if (s + 6) % 4 != 0:                              # need c1^2 = 2 mod 4
            continue
        c2 = (s + 6) // 4
        if c2 < 1 or c2 > c2_max:
            continue
        if all(iv(c1, ej) % 2 == 0 for ej in basis):      # c1 in 2 Pic(X)
            continue
        raw.append((tuple(c1), c2, s))

    if not dedup_mod2:
        seen, out = set(), []
        for c1, c2, _ in raw:
            neg = tuple(-x for x in c1)
            if neg in seen:                               # M(c1) ~= M(-c1)
                continue
            seen.add(c1)
            out.append((c1, c2))
        return out

    best = {}                        # clase mod 2 -> repr. con menor c1^2 (=> menor c2)
    for c1, c2, s in raw:
        key = tuple(x % 2 for x in c1)
        if key not in best or (s, sum(abs(x) for x in c1)) < \
                (best[key][2], sum(abs(x) for x in best[key][0])):
            best[key] = (c1, c2, s)
    return [(v[0], v[1]) for v in best.values()]


def enumerate_H(int_matrix, D_in_basis, k, e, hmax, cap):
    """Ample H in the Pic basis.  We want a spread of GIT chambers, so we
    take  -K , small multiples of  -K  with unit perturbations (these land in
    chamber interiors), and small ample lattice points."""
    iv = make_iv(int_matrix, k)
    mK = tuple(sum(D_in_basis[i][a] for i in range(e)) for a in range(k))  # -K

    def ample(H):
        return all(iv(H, D_in_basis[i]) > 0 for i in range(e))

    cand = []
    if ample(mK):
        cand.append(mK)
    for s in (2, 3, 4):
        base = tuple(s * x for x in mK)
        cand.append(base)
        for a in range(k):
            for d in (-1, 1, 2):
                pert = tuple(base[x] + (d if x == a else 0) for x in range(k))
                cand.append(pert)
    for coeff in product(range(1, hmax + 1), repeat=k):
        cand.append(coeff)

    out, seen = [], set()
    for H in cand:
        if H in seen or not ample(H):
            continue
        seen.add(H)
        out.append(H)
    out.sort(key=lambda H: (iv(H, H), sum(H)))
    # keep a spread: -K first, then every few
    if not out:
        return []
    picked = [out[0]]
    step = max(1, len(out) // cap)
    for j in range(1, len(out), step):
        if len(picked) >= cap:
            break
        picked.append(out[j])
    return picked[:cap]


# --------------------------------------------------------------------------
#  one (surface, c1, H) evaluation
#
#  Al recorrer las camaras de un mismo cono amplio, los pasos caros
#  (enumerar los haces equivariantes con (c1,c2) fijos, y calcular su Ext^1)
#  NO dependen de H -- solo la desigualdad de estabilidad GIT lo hace.  Aca
#  los cacheamos: enum_candidates una vez por (rays,c1,c2); Ext^1 perezoso y
#  memoizado por haz; por cada H solo el filtro de estabilidad + analyze.
#  Esto NO toca el pipeline original (betti_general / precompute_all_loci):
#  solo REUSA enum_candidates + build_bundle + compute_ext1.
#
#  Solo c2 = 1 (una sola capa BB, d=0).  Para c2 >= 2 hay capas singulares
#  d>=1 y se cae al pipeline completo sin cachear.
# --------------------------------------------------------------------------
_SD_CACHE: dict = {}
_CAND_CACHE: dict = {}
_EXT1_CACHE: dict = {}


def _sd_for(rays):
    key = tuple(rays)
    if key not in _SD_CACHE:
        from toric_cert import surface_data
        _SD_CACHE[key] = surface_data(list(rays))
    return _SD_CACHE[key]


def _pat_key(pat):
    return frozenset(frozenset(g) for g in pat)


def _candidates(rays, c1, c2, max_delta):
    key = (tuple(rays), tuple(c1), c2, max_delta)
    if key not in _CAND_CACHE:
        from chambers_general import enum_candidates
        _CAND_CACHE[key] = enum_candidates(_sd_for(rays), list(c1), c2, max_delta)
    return _CAND_CACHE[key]


def _ext1_for(rays, cd):
    """Ext^1(E,E) del haz equivariante `cd` -- H-independiente, memoizado."""
    key = (tuple(rays), tuple(cd["A"]), tuple(cd["deltas"]), _pat_key(cd["pat"]))
    if key not in _EXT1_CACHE:
        import numpy as _np
        from betti_general import build_bundle, compute_ext1
        fan = _sd_for(rays)["fan"]
        e = len(rays)
        L = [_np.array([[1.0, float(i)]]) for i in range(e)]
        la = [None] * e
        for gi, g in enumerate(cd["pat"]):
            for r in g:
                la[r] = L[gi]
        bundle = build_bundle(fan, cd["A"], cd["deltas"], la)
        _EXT1_CACHE[key] = compute_ext1(bundle, fan)
    return _EXT1_CACHE[key]


def _evaluate_full(rays, H, c1, c2, max_delta):
    """Pipeline original (todas las capas), sin cache -- para c2 >= 2."""
    with redirect_stdout(io.StringIO()):
        fps, extra = fixed_points_from_moduli(rays, list(H), list(c1), c2,
                                              max_delta=max_delta)
        if not fps:
            return None
        res = analyze(fps, log=lambda *a: None, ref_betti=extra["betti"])
    res["_extra_betti"] = extra["betti"]
    res["_n_fixed"] = len(fps)
    res["_dims"] = sorted({fp.dim for fp in fps})
    return res


def evaluate(rays, H, c1, c2, max_delta, mode=None, md_max=14):
    if mode in ("bound", "converge"):       # res["_stop"] dice por que paro
        with redirect_stdout(io.StringIO()):
            fps, extra = fixed_points_from_moduli(
                rays, list(H), list(c1), c2, max_delta=max_delta, mode=mode,
                md_max=md_max)
            if not fps:
                return dict(_empty=True, _stop=extra["stop"])
            res = analyze(fps, log=lambda *a: None, ref_betti=extra["betti"])
        res.update(_extra_betti=extra["betti"], _n_fixed=len(fps),
                   _dims=sorted({fp.dim for fp in fps}), _stop=extra["stop"])
        return res
    res = _evaluate_fixed(rays, H, c1, c2, max_delta)
    if mode == "fixed":
        from effective_bound import stop_info
        res = res or dict(_empty=True)
        res["_stop"] = stop_info(rays, H, c1, c2, max_delta,
                                 empty="_empty" in res)
    return res


def _evaluate_fixed(rays, H, c1, c2, max_delta):
    if c2 != 1:
        return _evaluate_full(rays, H, c1, c2, max_delta)

    from math import comb
    from betti_helpers import classify_weights_fast
    from gkm_kx import FixedPoint, analyze as _analyze

    sd = _sd_for(rays)
    D, iv, e = sd["D"], sd["iv"], sd["e"]
    hw = [iv(list(H), D[i]) for i in range(e)]                 # H . D_i

    fps, all_ni = [], []
    for cd in _candidates(rays, c1, c2, max_delta):
        dl, pat = cd["deltas"], cd["pat"]
        w = [hw[i] * dl[i] for i in range(e)]
        tot = sum(w)
        if tot == 0:
            continue
        # estabilidad GIT (identica a betti_general.search_stable):
        if any(2 * sum(w[i] for i in g if dl[i] > 0) >= tot for g in pat):
            continue
        ext1 = _ext1_for(rays, cd)
        wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
        wts = []
        for wv, mult in (ext1 or {}).items():
            if mult > 0:
                wts.extend([tuple(int(x) for x in wv)] * mult)
        fps.append(FixedPoint(f"d0.{len(fps)}", wts, meta=dict(
            d=0, A=tuple(cd["A"]), deltas=tuple(dl), pattern=str(pat),
            n_i=wc["n_i"], n_zero=wc["zero"])))
        all_ni.append((wc["n_i"], wc["zero"]))

    if not fps:
        return None

    poincare: dict = {}
    for ni, n0 in all_ni:
        for kk in range(n0 + 1):
            poincare[2 * ni + 2 * kk] = poincare.get(2 * ni + 2 * kk, 0) + comb(n0, kk)
    betti = {k: v for k, v in sorted(poincare.items()) if v > 0}

    with redirect_stdout(io.StringIO()):
        res = _analyze(fps, log=lambda *a: None, ref_betti=betti)
    res["_extra_betti"] = betti
    res["_n_fixed"] = len(fps)
    res["_dims"] = sorted({fp.dim for fp in fps})
    return res


def _as_int(x):
    if isinstance(x, Fraction):
        return int(x) if x.denominator == 1 else None
    return int(x)


def index_from_edges(edges):
    """gcd_C ( -K_M . C )  over the invariant curves.  Returns None if any
    -K_M . C is non-integral (should not happen for a genuine moment graph)."""
    negs = []
    for e in edges:
        v = _as_int(-e["KC"])
        if v is None:
            return None
        if v != 0:
            negs.append(abs(v))
    if not negs:
        return 0
    return reduce(math.gcd, negs)


# --------------------------------------------------------------------------
#  main
# --------------------------------------------------------------------------
def main():
    try:
        sys.stdout.reconfigure(line_buffering=True)   # salida en vivo en la terminal
    except Exception:
        pass
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--max-surfaces", type=int, default=24)
    ap.add_argument("--blowups", type=int, default=0,
                    help="niveles de blow-up en puntos T-fijos a generar a "
                         "partir de las superficies elegidas (0 = solo esas)")
    ap.add_argument("--quiet", action="store_true",
                    help="nivel 0: solo HITs limpios y ALARMAS + resumen")
    ap.add_argument("--verbose", action="store_true",
                    help="nivel 2: TODO (camaras, moduli vacio, motivos de skip, "
                         "rayos).  Por defecto (nivel 1): HIT / NEF / "
                         "INDETERMINADO / ALARMA, sin ruido de bookkeeping")
    ap.add_argument("--surfaces", default=None,
                    help="lista separada por comas de bases a usar "
                         f"({','.join(BASES)}); por defecto todas")
    ap.add_argument("--extra-rays", default=None,
                    help="superficies extra: sets de rayos separados por ';', "
                         "cada uno '(a,b),(c,d),...' en orden CCW")
    ap.add_argument("--c1-box", type=int, default=1,
                    help="c1 recorre [-c1-box, c1-box]^rho (1 = {0,1}^rho, una "
                         "repr. por clase mod 2Pic)")
    ap.add_argument("--all-c1", action="store_true",
                    help="NO deduplicar c1 por clase mod 2Pic (salen todas las "
                         "repr.; util para verificar invariancia por twist)")
    ap.add_argument("--c2-max", type=int, default=3,
                    help="mayor c2 a considerar (dim 3 fija c2 = (c1^2+6)/4)")
    from effective_bound import add_mode_args, resolve_mode, stop_line, stop_tag
    add_mode_args(ap)
    ap.add_argument("--time", type=float, default=600.0,
                    help="presupuesto TOTAL de tiempo (s)")
    ap.add_argument("--time-per", default=None,
                    help="presupuesto por superficie: 'dP7=300,dP6=600' en "
                         "SEGUNDOS; las no listadas usan --time como tope; los "
                         "blow-ups heredan el de su base")
    ap.add_argument("--out", default="km3_ample")
    args = ap.parse_args()
    mode, md0 = resolve_mode(args)
    print(f"modo de búsqueda: {mode}", flush=True)

    names = None
    if args.surfaces:
        names = [s.strip() for s in args.surfaces.split(",") if s.strip()]
    extra = parse_ray_sets(args.extra_rays) if args.extra_rays else None
    time_per = {}
    if args.time_per:
        for kv in args.time_per.split(","):
            if "=" in kv:
                nm_, sec = kv.split("=", 1)
                time_per[nm_.strip()] = float(sec)

    lvl = 0 if args.quiet else (2 if args.verbose else 1)

    def v1(*a):                       # veredictos (NEF / INDETERMINADO): nivel >= 1
        if lvl >= 1:
            print(*a, flush=True)

    def v2(*a):                       # bookkeeping (camaras, vacio, skips): nivel >= 2
        if lvl >= 2:
            print(*a, flush=True)

    surfaces = generate_surfaces(args.max_rays, args.max_surfaces, names, extra,
                                 blowups=args.blowups)
    bl = f", +{args.blowups} nivel(es) de blow-up" if args.blowups else ""
    print(f"{len(surfaces)} superficie(s){bl}:  "
          + ", ".join(nm for nm, _ in surfaces), flush=True)
    for nm, rays in surfaces:
        v2(f"  {nm:<12} {list(rays)}")

    fields = ["surface", "n_rays", "rays", "pic_rank",
              "c1", "c1_sq", "c2", "H", "c1_dot_H", "H_sq", "H_dot_Di",
              "dim_M", "check_pairwise", "check_finite",
              "betti_palindromic", "edges_unique",
              "minusK_nef", "minusK_ample",
              "minusK_dimM", "rank_Pic_b2", "index_gcd",
              "KC_multiset", "P_t", "n_fixed", "n_curves",
              "search_stop", "max_delta", "bound"]

    vol_only = []        # casos con volumen pero sin veredicto de amplitud
    csv_path = args.out + ".csv"
    json_path = args.out + ".json"
    cf = open(csv_path, "w", newline="", encoding="utf-8")
    writer = csv.DictWriter(cf, fieldnames=fields)
    writer.writeheader()
    cf.flush()
    hits = []

    t0 = time.time()
    n_runs = 0
    n_dim3 = 0
    n_nonpal = 0
    n_stop = {}                      # por que se detuvo cada busqueda
    nonpal = []
    stop = False

    for nm, rays in surfaces:
        if stop:
            break
        e = len(rays)
        k = e - 2
        fan, D_in_basis, int_matrix = build_fan_from_rays(list(rays))
        iv = make_iv(int_matrix, k)
        surf = surface_from_QD(rays, int_matrix, D_in_basis)
        c1c2 = enumerate_c1_c2(int_matrix, k, args.c2_max,
                               box=args.c1_box, dedup_mod2=not args.all_c1)
        if not c1c2:
            continue
        s_budget = time_per.get(base_name(nm), args.time)
        s_t0 = time.time()
        v1(f"\n=== {nm}  (Pic rank {k}, {len(c1c2)} clases c1, "
           f"presupuesto {s_budget:.0f}s) ===")
        for c1, c2 in c1c2:
            if stop or time.time() - s_t0 > s_budget:
                if time.time() - s_t0 > s_budget:
                    v1(f"  [{nm}: presupuesto agotado -> siguiente superficie]")
                break
            # H5: un H por cada camara del arreglo de paredes numericas
            # EXHAUSTIVAS, ya movido a  c1 . H  IMPAR  (moduli fino).
            _w0 = time.time()
            try:
                # exactas: chamber_representatives muestrea y con rango de
                # Picard 4 se saltaba camaras (en un caso hallaba 4 de 16)
                with redirect_stdout(io.StringIO()):
                    Hs = [h for _s, h in exact_chambers(rays, list(c1), c2)[1]
                          if h is not None]
            except Exception as ex:
                print(f"  {nm} c1={list(c1)} c2={c2}: [walls err] {ex}", flush=True)
                continue
            if not Hs:
                v2(f"  {nm} c1={list(c1)} c2={c2}: 0 camaras con c1.H impar")
                continue
            v2(f"  {nm} c1={list(c1)} c2={c2}: {len(Hs)} camara(s)  "
               f"[paredes {time.time()-_w0:.0f}s]")
            for H in Hs:
                if time.time() - t0 > args.time:
                    print(f"\n[presupuesto TOTAL {args.time:.0f}s agotado]", flush=True)
                    stop = True
                    break
                if time.time() - s_t0 > s_budget:
                    v1(f"  [{nm}: presupuesto agotado -> siguiente superficie]")
                    break
                n_runs += 1
                c1H = iv(c1, H)
                assert c1H % 2 == 1, (nm, c1, H, c1H)     # invariante del algoritmo
                _e0 = time.time()
                try:
                    res = evaluate(rays, H, c1, c2, md0, mode, args.md_max)
                except Exception as ex:
                    print(f"  [err]  {nm} c1={list(c1)} c2={c2} H={list(H)}: {ex}",
                          flush=True)
                    continue
                tag = f"{nm} c1={list(c1)} c2={c2} H={list(H)} c1.H={c1H}"
                st = res["_stop"]
                tag += "  " + stop_tag(st)
                n_stop[st["reason"]] = n_stop.get(st["reason"], 0) + 1
                if "_empty" in res:
                    v2(f"  {tag}  -> moduli vacio")
                    continue

                # ---- Poincare (BB).  El polinomio  Sum t^{2n+}(1+t^2)^{n0}  es
                # el Poincare GENUINO de M cuando los puntos fijos son AISLADOS
                # (check2 OK) -- ahi NO necesita l.i. 2 a 2 (basta BB / Morse).
                # Si check2 falla (loci fijos positivo-dim), esa formula asume
                # que cada componente es (P^1)^{n0}: puede no serlo -> P_t no
                # confiable, NO es alarma.
                if res.get("palindromic") is False and res.get("check2"):
                    n_nonpal += 1
                    pt = _poincare_str(res.get("poincare") or res.get("_extra_betti") or {})
                    bad = dict(surface=nm, c1=list(c1), c2=c2, H=list(H),
                               c1_dot_H=c1H, P_t=pt,
                               betti=res.get("_extra_betti"),
                               check1=res.get("check1"), check2=res.get("check2"),
                               n_fixed=res.get("_n_fixed"), max_delta=st["max_delta"],
                               stop=st)
                    nonpal.append(bad)
                    json.dump(nonpal, open(args.out + "_NONPAL.json", "w",
                                           encoding="utf-8"), indent=1)
                    print("  " + "!" * 66, flush=True)
                    print(f"  !!! ALARMA: BETTI NO PALINDROMICO  {tag}", flush=True)
                    print(f"  !!!   P_t = {pt}   ({res.get('_n_fixed')} ptos fijos "
                          f"AISLADOS, check1={res.get('check1')}, "
                          f"max_delta={st['max_delta']})", flush=True)
                    print(f"  !!!   {stop_line(st)}", flush=True)
                    why = ("la enumeracion esta completa, asi que es un BUG"
                           if st["proven"] else
                           "enumeracion truncada (usa --mode bound) o BUG")
                    print(f"  !!!   -> dualidad de Poincare rota: {why}.  Ver "
                          f"{args.out}_NONPAL.json", flush=True)
                    print("  " + "!" * 66, flush=True)
                    continue

                # ---- de aca para abajo hace falta GKM (aristas + K_M.C) ----
                _pt = _poincare_str(res.get('poincare') or {})
                if not res["check1"]:
                    # Atiyah-Bott para (-K_M)^dim NO necesita l.i. 2 a 2, solo
                    # puntos fijos aislados (check2).  Antes estos casos solo se
                    # imprimian y se perdian; ahora se REGISTRAN con su volumen,
                    # marcados como amplitud indecidible (sin aristas no hay K.C).
                    v1(f"  {tag}  P_t={_pt}  b2={res.get('pic_rank')}  "
                       f"(-K_M)^{res['dimM']}={res.get('km_top')}  -> pesos NO "
                       f"l.i. 2 a 2: aristas GKM / K_M.C NO calculables "
                       f"(amplitud indecidible)")
                    if res.get("km_top") is not None and res["_dims"] == [3]:
                        n_dim3 += 1
                        row = dict(
                            surface=nm, n_rays=e,
                            rays=json.dumps([list(r) for r in rays]), pic_rank=k,
                            c1=json.dumps(list(c1)), c1_sq=iv(c1, c1), c2=c2,
                            H=json.dumps(list(H)), c1_dot_H=c1H, H_sq=iv(H, H),
                            H_dot_Di=json.dumps([iv(H, D_in_basis[i])
                                                 for i in range(e)]),
                            dim_M=3, check_pairwise=False,
                            check_finite=res["check2"],
                            betti_palindromic=bool(res.get("palindromic")),
                            edges_unique=None, minusK_nef=None,
                            minusK_ample=None,
                            minusK_dimM=str(res.get("km_top")),
                            rank_Pic_b2=res.get("pic_rank"), index_gcd=None,
                            KC_multiset=json.dumps([]),
                            P_t=_pt, n_fixed=res["_n_fixed"], n_curves=0,
                            search_stop=st["reason"], max_delta=st["max_delta"],
                            bound=st["bound"],
                        )
                        writer.writerow(row)
                        cf.flush()
                        vol_only.append(row)
                        json.dump(vol_only,
                                  open(args.out + "_volumen.json", "w",
                                       encoding="utf-8"), indent=1)
                    continue
                if not res["check2"]:
                    npc = ("" if res.get("palindromic")
                           else "  (P_t NO palindromico: la formula (P^1)^n0 "
                                "no aplica, heuristico)")
                    v1(f"  {tag}  P_t={_pt}{npc}  -> puntos fijos NO aislados: "
                       f"aristas GKM, K_M.C y (-K_M)^dim por localizacion NO "
                       f"calculables")
                    continue
                if res["_dims"] != [3]:
                    v2(f"  {tag}  -> dims tangentes {res['_dims']} != [3] "
                       f"(polarizacion degenerada / pared)")
                    continue

                n_dim3 += 1
                mk = res["minusK"]
                ample = (mk == "ample")
                nef = mk in ("ample", "nef")
                kmt = res.get("km_top")
                edges = res.get("edges") or []
                idx = index_from_edges(edges)
                kc_ms = sorted((e_["KC"] for e_ in edges), key=float)
                pal = bool(res.get("palindromic"))

                # Un M(dim 3) "limpio" (variedad lisa proyectiva de verdad):
                # Betti palindromico, aristas GKM unicas, (-K_M)^3 independiente
                # de xi, b_2 >= 1, indice bien definido.  SOLO en ese caso el
                # veredicto nef/amplio es de fiar.
                reasons = []
                if not res["unique"]:
                    reasons.append("aristas GKM no unicas")
                if kmt is None:
                    reasons.append("(-K)^3 depende de xi")
                if res.get("pic_rank", 0) < 1:
                    reasons.append("b2=0")
                if idx in (None, 0):
                    reasons.append("indice mal definido")
                if reasons:
                    v1(f"  {tag}  b2={res.get('pic_rank')} -> INDETERMINADO "
                       f"({', '.join(reasons)})")
                    continue
                if not ample:
                    verdict = "NEF (no amplio)" if nef else "NI SIQUIERA NEF"
                    v1(f"  {tag}  (-K_M)^3={kmt} b2={res['pic_rank']} "
                       f"index={idx}  -> -K_M {verdict}")
                    continue
                print(f"  {tag}  (-K_M)^3={kmt}  b2={res['pic_rank']}  "
                      f"index={idx}   *** HIT LIMPIO: -K_M AMPLIO ***", flush=True)

                row = dict(
                    surface=nm, n_rays=e, rays=json.dumps([list(r) for r in rays]),
                    pic_rank=k,
                    c1=json.dumps(list(c1)), c1_sq=iv(c1, c1), c2=c2,
                    H=json.dumps(list(H)), c1_dot_H=c1H, H_sq=iv(H, H),
                    H_dot_Di=json.dumps([iv(H, D_in_basis[i]) for i in range(e)]),
                    dim_M=3,
                    check_pairwise=res["check1"], check_finite=res["check2"],
                    betti_palindromic=pal, edges_unique=res["unique"],
                    minusK_nef=nef, minusK_ample=ample,
                    minusK_dimM=str(kmt), rank_Pic_b2=res.get("pic_rank"),
                    index_gcd=idx,
                    KC_multiset=json.dumps([str(x) for x in kc_ms]),
                    P_t=_poincare_str(res.get("poincare") or {}),
                    n_fixed=res["_n_fixed"], n_curves=len(edges),
                    search_stop=st["reason"], max_delta=st["max_delta"],
                    bound=st["bound"],
                )
                writer.writerow(row)
                cf.flush()
                hits.append(row)
                json.dump(hits, open(json_path, "w", encoding="utf-8"), indent=1)

    cf.close()
    dt = time.time() - t0

    print("\n" + "=" * 78)
    if vol_only:
        vols = sorted({r["minusK_dimM"] for r in vol_only})
        print(f"  ademas {len(vol_only)} casos con (-K_M)^3 calculable por "
              f"Atiyah-Bott pero amplitud indecidible (pesos dependientes):")
        print(f"     volumenes: {vols}   ->  {args.out}_volumen.json")
    print(f"runs={n_runs}   dim3 cases={n_dim3}   CLEAN dim3 & -K ample = {len(hits)}   "
          f"({dt:.0f}s)")
    print(f"búsquedas: {n_stop.get('bound', 0)} completas (demostrado), "
          f"{n_stop.get('converged', 0)} convergieron sin llegar a la cota, "
          f"{n_stop.get('not_converged', 0)} NO convergieron, "
          f"{n_stop.get('fixed', 0)} con max_delta fijo sin comprobar")
    if n_nonpal:
        print("!" * 78)
        print(f"!!!  {n_nonpal} CASO(S) CON BETTI NO PALINDROMICO  -- algo esta MAL, "
              f"revisar {args.out}_NONPAL.json")
        for b in nonpal:
            print(f"!!!    {b['surface']}  c1={b['c1']} c2={b['c2']} H={b['H']}  "
                  f"P_t={b['P_t']}")
        print("!" * 78)
    else:
        print("(todos los Betti calculados fueron palindromicos)")
    if hits:
        vals = {}
        for h in hits:
            vals[_num(h["minusK_dimM"])] = vals.get(_num(h["minusK_dimM"]), 0) + 1
        print(f"distinct (-K_M)^3 values (value: count): "
              f"{dict(sorted(vals.items()))}")
        seen_combo = sorted({(h["surface"], _num(h["minusK_dimM"]),
                              h["rank_Pic_b2"], h["index_gcd"]) for h in hits})
        print(f"\n{'surface':<14} {'c1':<16} {'H':<16} {'c1.H':>5} {'(-K)^3':>7} "
              f"{'b2':>3} {'idx':>4}  KC-multiset")
        for h in sorted(hits, key=lambda r: (_num(r['minusK_dimM']), r['surface'])):
            print(f"{h['surface']:<14} {h['c1']:<16} {h['H']:<16} "
                  f"{str(h['c1_dot_H']):>5} {str(h['minusK_dimM']):>7} "
                  f"{str(h['rank_Pic_b2']):>3} {str(h['index_gcd']):>4}  "
                  f"{h['KC_multiset']}")
    print(f"\nwrote {csv_path}  and  {json_path}")


def _num(s):
    try:
        return int(s)
    except (TypeError, ValueError):
        return 10 ** 9


def _poincare_str(poin):
    if not poin:
        return "0"
    out = []
    for kk in sorted(poin):
        c = poin[kk]
        out.append(str(c) if kk == 0 else (f"t^{kk}" if c == 1 else f"{c}t^{kk}"))
    return " + ".join(out)


if __name__ == "__main__":
    main()

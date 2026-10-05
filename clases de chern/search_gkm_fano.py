"""
search_gkm_fano.py -- sweep moduli spaces M(r=2, c1, c2) over smooth toric
surfaces, keep the ones that are GKM *and* Fano, and report their invariants.

For each case:
  * fixed points + tangent weights Ext^1(E,E)      [gkm_kx.fixed_points_from_moduli]
  * GKM hypotheses: no zero tangent weight anywhere (=> isolated fixed
    points, equivalently n_0 = 0 on every locus) and the weights at each
    fixed point pairwise independent
  * GKM edges (invariant curves) and K_M . C for each   [gkm_kx.build_edges]
  * -K_M ample  <=>  K_M . C < 0 for every invariant curve   => M is FANO

and then reports

  dim        4 c2 - c1^2 - 3
  rho        Picard rank = b_2  (GKM => H^odd = 0, so rho = b_2)
  index      Fano index r, with -K_M = r L.  The invariant curves of a GKM
             variety generate H_2(M,Z), so r = gcd { -K_M . C }.
  volume     (-K_M)^{dim M} by Atiyah-Bott localization, cross-checked at a
             second very general xi   [gkm_kx.km_top_via_localization]

Only legitimate cases are swept: H ample (H.D_rho > 0 for every ray), c1.H
odd (no strictly semistables), c2 >= ceil(c1^2/4) (Bogomolov), dim > 0.
c1 is taken mod 2 only, since E |-> E (x) L gives M(c1,c2) = M(c1+2L, ...)
with the same dimension.

    python search_gkm_fano.py
    python search_gkm_fano.py --max-dim 6 --surfaces P2,F0,F1,dP7 --budget 600
"""
import argparse
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import product
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from betti_general import build_fan_from_rays

SURFACES = {
    "P2":  [(1, 0), (0, 1), (-1, -1)],
    "F0":  [(1, 0), (0, 1), (-1, 0), (0, -1)],
    "F1":  [(1, 0), (0, 1), (-1, 1), (0, -1)],
    "F2":  [(1, 0), (0, 1), (-1, 2), (0, -1)],
    "dP7": [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
    "dP6": [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
}


def quiet(fn, *args, **kw):
    with redirect_stdout(io.StringIO()):
        return fn(*args, **kw)


def cases(names, max_dim, hbox, per_surface_H):
    for name in names:
        rays = SURFACES[name]
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(x, y):
            return sum(x[p] * y[q] * int_matrix[p][q]
                       for p in range(k) for q in range(k))

        def hw(H):
            return [iv(H, D_in_basis[i]) for i in range(len(rays))]

        amples = [list(H) for H in product(range(0, hbox + 1), repeat=k)
                  if any(H) and all(x > 0 for x in hw(list(H)))]
        amples.sort(key=lambda H: (sum(H), H))
        for H in amples[:per_surface_H]:
            for c1 in product((0, 1), repeat=k):
                c1 = list(c1)
                if iv(c1, H) % 2 == 0:            # need c1.H odd
                    continue
                c1sq = iv(c1, c1)
                c2 = -(-c1sq // 4)                # Bogomolov floor
                while True:
                    dim = 4 * c2 - c1sq - 3
                    if dim > max_dim:
                        break
                    if dim > 0:
                        yield name, rays, H, c1, c2, dim
                    c2 += 1


def analyse(rays, H, c1, c2, dim, max_delta):
    """Returns a dict describing the case, or None if it is not GKM."""
    # gkm_kx.fixed_points_from_moduli calls precompute_all_loci directly, with
    # NO caching -- re-enumerating the same moduli on every sweep.  Go through
    # loci_cache instead and build the FixedPoints here; this shares the
    # on-disk cache with every other sweep in the project.
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    fps = []
    for layer in d["layers"]:
        for idx, ent in enumerate(layer["entries"]):
            wts = []
            for w, mult in (ent.get("ext1_weights") or {}).items():
                if mult > 0:
                    wts.extend([tuple(int(x) for x in w)] * mult)
            fps.append(gkm_kx.FixedPoint(
                f"d{layer['d']}.{idx}", wts,
                meta=dict(d=layer["d"], A=ent.get("A"),
                          deltas=ent.get("deltas"), pattern=ent.get("pattern"),
                          n_i=ent.get("n_i"), n_zero=ent.get("n_zero"))))
    if not fps:
        return dict(status="empty")

    finite, offenders = gkm_kx.check_finitely_many_fixed_points(fps)
    if not finite:
        return dict(status="not-GKM: positive-dimensional fixed loci",
                    n_bad=len(offenders), n_fixed=len(fps))
    indep, per = gkm_kx.check_pairwise_independent(fps)
    if not indep:
        return dict(status="not-GKM: dependent tangent weights",
                    n_bad=sum(1 for v in per.values() if v), n_fixed=len(fps))

    xi = gkm_kx.default_general_weight(2)
    xi2 = gkm_kx.alt_general_weight(2)
    res = gkm_kx.build_edges(fps, xi)
    if not res["unique"] or not res["edges"]:
        return dict(status="GKM edges not forced", n_fixed=len(fps),
                    n_completions=len(res.get("completions") or []))

    edges = res["edges"]
    # KC comes back as a Fraction (it is a ratio of characters); it must be
    # an integer for an honest curve class, so check rather than assume.
    kcs = [Fraction(e["KC"]) for e in edges]
    non_int = [k_ for k_ in kcs if k_.denominator != 1]
    if non_int:
        return dict(status=f"non-integral K.C ({len(non_int)} edges)",
                    n_fixed=len(fps), n_edges=len(edges))
    kcs = [int(k_) for k_ in kcs]
    cls = gkm_kx.classify_minus_K(edges)

    poin = gkm_kx.bb_poincare(fps, xi)
    rho = poin.get(2, 0)
    pal = gkm_kx.is_palindromic(poin, dim)

    # Fano index: -K.C = -KC > 0 for every invariant curve when Fano, and the
    # invariant curves generate H_2 for a GKM variety, so the index is their gcd.
    idx = 0
    for k_ in kcs:
        idx = gcd(idx, abs(k_))

    vol, vols = gkm_kx.km_top_via_localization(fps, dim, [xi, xi2])

    return dict(status="ok", cls=cls, fano=(cls == "ample"),
                n_fixed=len(fps), n_edges=len(edges),
                rho=rho, index=idx,
                volume=(str(vol) if vol is not None else None),
                volume_is_int=(vol is not None and vol.denominator == 1),
                KC_min=min(kcs), KC_max=max(kcs),
                palindromic=pal, betti={str(k_): v for k_, v in sorted(poin.items())})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default=",".join(SURFACES))
    ap.add_argument("--max-dim", type=int, default=6)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--hbox", type=int, default=3)
    ap.add_argument("--per-surface-H", type=int, default=3)
    ap.add_argument("--max-cases", type=int, default=200)
    ap.add_argument("--budget", type=float, default=600)
    ap.add_argument("--out", default="gkm_fano.json")
    a = ap.parse_args()

    names = [s for s in a.surfaces.split(",") if s in SURFACES]
    todo = list(cases(names, a.max_dim, a.hbox, a.per_surface_H))[:a.max_cases]
    print(f"{len(todo)} candidate cases\n")
    print(f"{'surface':6s} {'H':12s} {'c1':10s} {'c2':>3s} {'dim':>3s} "
          f"{'#fix':>5s} {'rho':>3s} {'idx':>3s} {'volume':>12s}  status")
    print("-" * 92)

    rows, t0 = [], time.time()
    for i, (name, rays, H, c1, c2, dim) in enumerate(todo, 1):
        if time.time() - t0 > a.budget:
            print(f"\n[budget reached after {i-1} cases]")
            break
        try:
            r = analyse(rays, H, c1, c2, dim, a.max_delta)
        except Exception as exc:                       # noqa: BLE001
            r = dict(status=f"error: {exc}")
        r.update(surface=name, rays=[list(x) for x in rays], H=H, c1=c1,
                 c2=c2, dim=dim)
        rows.append(r)
        if r["status"] == "ok":
            tag = "FANO" if r["fano"] else f"-K {r['cls']}"
            print(f"{name:6s} {str(H):12s} {str(c1):10s} {c2:3d} {dim:3d} "
                  f"{r['n_fixed']:5d} {r['rho']:3d} {r['index']:3d} "
                  f"{str(r['volume']):>12s}  {tag}", flush=True)
        else:
            print(f"{name:6s} {str(H):12s} {str(c1):10s} {c2:3d} {dim:3d} "
                  f"{'':5s} {'':3s} {'':3s} {'':>12s}  {r['status']}", flush=True)

    json.dump(rows, open(a.out, "w"), indent=1)
    fano = [r for r in rows if r.get("fano")]
    print(f"\n{'='*92}")
    print(f"  {len(rows)} cases in {time.time()-t0:.0f}s   |   "
          f"GKM: {sum(1 for r in rows if r['status']=='ok')}   |   "
          f"FANO: {len(fano)}")
    if fano:
        print(f"\n  {'case':44s} {'dim':>3s} {'rho':>3s} {'index':>5s} {'volume':>12s}")
        for r in fano:
            lbl = f"{r['surface']} H={r['H']} c1={r['c1']} c2={r['c2']}"
            print(f"  {lbl:44s} {r['dim']:3d} {r['rho']:3d} {r['index']:5d} "
                  f"{str(r['volume']):>12s}")
    print(f"\n  wrote {a.out}")


if __name__ == "__main__":
    main()

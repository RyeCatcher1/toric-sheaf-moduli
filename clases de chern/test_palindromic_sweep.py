"""
test_palindromic_sweep.py -- sweep many (surface, H, c1, c2) and check that
the Bialynicki-Birula assembly in betti_bb.py always returns a Poincare
polynomial that a smooth projective moduli space MUST have:

    P1  palindromic            (Poincare duality on Mbar, which is smooth
                                projective because c1.H odd => no strictly
                                semistables, and K_X.H < 0 => Ext^2_0 = 0)
    P2  deg P_t == 2 * dim M   (top class in the expected dimension)
    P3  b_0 == 1 and b_top == 1  (Mbar connected)
    P4  all b_i >= 0

Only legitimate cases are tested:
  * H ample  <=>  H.D_rho > 0 for every ray (the invariant curves generate
    the Mori cone of a toric surface, so this is Nakai-Moishezon here);
  * c1.H odd (no strictly semistables);
  * c2 >= ceil(c1^2/4) (Bogomolov), and dim M = 4c2 - c1^2 - 3 > 0;
  * c1 taken mod 2 only, since E |-> E tensor L gives
    M(c1, c2) = M(c1+2L, c2 + c1.L + L^2)  with the same dimension.

Empty moduli (0 loci) are reported separately, not as failures.

    python test_palindromic_sweep.py                    # default budget
    python test_palindromic_sweep.py --max-dim 8 --max-cases 200
"""
import argparse
import json
import os
import sys
import time
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import betti_bb
from betti_general import build_fan_from_rays
from betti_corrected import _fmt, _pal, raw_from_layers
from loci_cache import get_loci

SURFACES = {
    "P2":   [(1, 0), (0, 1), (-1, -1)],
    "F0":   [(1, 0), (0, 1), (-1, 0), (0, -1)],
    "F1":   [(1, 0), (0, 1), (-1, 1), (0, -1)],
    "F2":   [(1, 0), (0, 1), (-1, 2), (0, -1)],
    "dP7":  [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
    "dP6":  [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],
}


def surface_data(rays):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    k = len(fan.pic_basis)

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    def hw(H):
        return [iv(H, D_in_basis[i]) for i in range(len(rays))]

    return k, iv, hw


def enumerate_cases(max_dim, hbox, per_surface_H, names):
    """Yield (surface, rays, H, c1, c2, dim)."""
    for name in names:
        rays = SURFACES[name]
        k, iv, hw = surface_data(rays)
        amples = []
        for H in product(range(0, hbox + 1), repeat=k):
            if all(x == 0 for x in H):
                continue
            if all(x > 0 for x in hw(list(H))):
                amples.append(list(H))
        # prefer small ample classes, and keep a spread
        amples.sort(key=lambda H: (sum(abs(x) for x in H), H))
        amples = amples[:per_surface_H]

        for H in amples:
            for c1 in product((0, 1), repeat=k):     # c1 matters only mod 2
                c1 = list(c1)
                if iv(c1, H) % 2 == 0:               # need c1.H odd
                    continue
                c1sq = iv(c1, c1)
                c2min = -(-c1sq // 4)                # Bogomolov: ceil(c1^2/4)
                c2 = c2min
                while True:
                    dim = 4 * c2 - c1sq - 3
                    if dim > max_dim:
                        break
                    if dim > 0:
                        yield name, rays, H, c1, c2, dim
                    c2 += 1


def quiet(fn, *args, **kw):
    """Run fn with stdout muted (the enumeration is very chatty)."""
    import io
    from contextlib import redirect_stdout
    buf = io.StringIO()
    with redirect_stdout(buf):
        return fn(*args, **kw)


def check(P, dim):
    fails = []
    b = list(P)
    while b and b[-1] == 0:
        b.pop()
    if not _pal(b):
        fails.append("not palindromic")
    if any(x < 0 for x in b):
        fails.append("negative Betti")
    if b:
        if len(b) - 1 != dim:
            fails.append(f"deg P_t = 2*{len(b)-1} != 2*{dim}")
        if b[0] != 1:
            fails.append(f"b_0 = {b[0]} != 1")
        if b[-1] != 1:
            fails.append(f"b_top = {b[-1]} != 1")
    return fails


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-dim", type=int, default=6)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--max-cases", type=int, default=120)
    ap.add_argument("--hbox", type=int, default=3)
    ap.add_argument("--per-surface-H", type=int, default=3)
    ap.add_argument("--surfaces", default=",".join(SURFACES))
    ap.add_argument("--saturate", type=int, default=3,
                    help="how far max_delta may be auto-bumped")
    ap.add_argument("--out", default="palindromic_sweep.json")
    a = ap.parse_args()

    names = [s for s in a.surfaces.split(",") if s in SURFACES]
    cases = list(enumerate_cases(a.max_dim, a.hbox, a.per_surface_H, names))[:a.max_cases]
    print(f"{len(cases)} candidate cases (max dim {a.max_dim}, "
          f"max_delta {a.max_delta})\n")

    rows, npass, nfail, nempty, nerr, nraw_bad, nunsat = [], 0, 0, 0, 0, 0, 0
    t0 = time.time()
    for i, (name, rays, H, c1, c2, dim) in enumerate(cases, 1):
        tag = f"{name:5s} H={H} c1={c1} c2={c2:3d} dim={dim:2d}"
        try:
            # The Klyachko search is bounded by max_delta.  Too small a bound
            # silently DROPS fixed points and then nothing is palindromic --
            # not an assembly error, a truncation.  So bump the bound until
            # the locus count stops growing.
            md = a.max_delta
            d = quiet(get_loci, rays, H, c1, c2, md, verbose=False)
            while md < a.max_delta + a.saturate:
                d2 = quiet(get_loci, rays, H, c1, c2, md + 1, verbose=False)
                if d2["total"] == d["total"]:
                    break
                md, d = md + 1, d2
            saturated = md < a.max_delta + a.saturate
            P, comps, iso, skip = betti_bb.assemble_layers(
                d["layers"], betti_bb.HD_of(rays, H))
            raw = raw_from_layers(d["layers"])
        except Exception as exc:                       # noqa: BLE001
            nerr += 1
            print(f"[{i:3d}/{len(cases)}] ERROR {tag}: {exc}")
            rows.append(dict(surface=name, H=H, c1=c1, c2=c2, dim=dim,
                             status="error", detail=str(exc)))
            continue

        if d["total"] == 0:
            nempty += 1
            rows.append(dict(surface=name, H=H, c1=c1, c2=c2, dim=dim,
                             status="empty"))
            print(f"[{i:3d}/{len(cases)}] ---- {tag}  (empty moduli)")
            continue

        fails = check(P, dim)
        raw_ok = _pal(raw)
        if not raw_ok:
            nraw_bad += 1
        if fails and not saturated:
            status, mark = "unsaturated", "SAT?"
            nunsat += 1
        else:
            status = "PASS" if not fails else "FAIL"
            mark = "ok " if not fails else "FAIL"
            npass += not fails
            nfail += bool(fails)
        rows.append(dict(surface=name, H=H, c1=c1, c2=c2, dim=dim,
                         status=status, loci=d["total"], max_delta=md,
                         comps=len(comps),
                         isolated=iso, skipped=skip, P_t=_fmt(P),
                         chi=sum(P), raw_P_t=_fmt(raw), raw_palindromic=raw_ok,
                         fails=fails))
        note = "" if raw_ok else "   [old rule: NOT palindromic]"
        print(f"[{i:3d}/{len(cases)}] {mark} {tag}  loci={d['total']:4d} "
              f"md={md} comps={len(comps):3d}  P_t={_fmt(P)}{note}")
        if fails:
            print(f"          ^^ {'; '.join(fails)}")

    print(f"\n{'='*78}")
    print(f"  tested {npass+nfail} non-empty cases in {time.time()-t0:.0f}s: "
          f"{npass} PASS, {nfail} FAIL   ({nempty} empty, {nerr} errors, "
          f"{nunsat} not saturated in max_delta)")
    print(f"  of those, the OLD per-stratum rule was non-palindromic in "
          f"{nraw_bad}/{npass+nfail}")
    print(f"{'='*78}")
    with open(a.out, "w") as f:
        json.dump(rows, f, indent=1)
    print(f"  wrote {a.out}")
    return 1 if (nfail or nerr) else 0


if __name__ == "__main__":
    sys.exit(main())

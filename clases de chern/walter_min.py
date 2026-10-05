"""Smallest toric surfaces with a non-Walter polarization, from lattice
triangles (box R) and, with a second argument, quadrilaterals; each is
double-checked with the LP margin of walter_margin.

  python walter_min.py 9 q
"""
import sys, itertools
from walter_polygons import analyse, det, convex_hull, selfint_from_rays
from rigid_walls import Surface, canonical
from walter_margin import margin


def main():
    R = int(sys.argv[1]); Q = len(sys.argv) > 2
    cands = [[(0, 0), (a, b), (c, d)]
             for a, b, c, d in itertools.product(range(-R, R+1), repeat=4)
             if det((a, b), (c, d)) > 0]
    if Q:
        r = min(R, 5)
        for pts in itertools.combinations(list(itertools.product(range(-r, r+1), repeat=2)), 4):
            if (0, 0) in pts:
                h = convex_hull(pts)
                if len(h) == 4:
                    cands.append(h)
    found = {}
    for V in cands:
        per, rays, pairs, slack = analyse(V)
        if slack is None or slack <= 0:
            continue
        n = len(rays)
        key = canonical(selfint_from_rays(rays))
        if len(found.get(n, {})) < 3:
            found.setdefault(n, {}).setdefault(key, (slack, per, V, pairs))
    for n in sorted(found)[:4]:
        for key, (slack, per, V, pairs) in found[n].items():
            S = Surface(key)
            m, _ = margin(S)
            print(f"n={n} slack={slack} per={per} P={V} pairs={pairs}\n   selfint={key}\n"
                  f"   LP margin s*={m:+.4f}  #rulings={len(S.fibrations)}")


if __name__ == "__main__":
    main()

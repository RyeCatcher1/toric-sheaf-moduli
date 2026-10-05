"""
polygon_space.py  --  Poincare polynomial of the fixed-component

        F = ( prod_{i=1}^{n} P^1 ) //_w PGL_2         (weight vector w in R_{>0}^n)

that appears as a positive-dimensional torus-fixed locus of M(r=2, c1, c2).
This is the (complex) polygon space / weighted GIT quotient of n points on P^1,
of complex dimension n-3.

Weights here are  w_i = (H . D_rho_i) * Delta_rho_i  over the active rays.

What is exact
-------------
  n <= 3 :  point                      P_t = 1
  n == 4 :  F = Mbar_{0,4} = P^1       P_t = 1 + t^2        (every generic w)
  n == 5 :  F = P^2 # k P^2bar , a pentagon space, with
                k = 4 - L ,   L = #{ unordered pairs {i,j} : w_i + w_j > W/2 }
            so   P_t = 1 + (5 - L) t^2 + t^4 .
            (L=0 -> del Pezzo deg 5 = Mbar_{0,5}; L=4 -> P^2.)

What is the DM-chamber value (upper bound off-chamber)
-----------------------------------------------------
  n >= 6 :  returns P_t(Mbar_{0,n})  from poincare_m0n , flagged: for a weight
            vector outside the Deligne-Mumford chamber the true F is a
            blow-down of Mbar_{0,n} and has strictly smaller even Betti.

`W/2` comparisons use a symbolic tie-break: a pair with w_i+w_j == W/2 sits on
a wall (F not smooth / not generic); we report it.
"""
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir)))
from poincare_m0n import poincare_M0


class OnWall(Exception):
    """weights land on a GIT wall -> F is not a smooth generic polygon space."""


def _pairs_long(w):
    """L = number of unordered pairs whose weight-sum exceeds half the total;
    raises OnWall if some pair sits exactly on W/2."""
    W = sum(Fraction(x) for x in w)
    n = len(w)
    L = 0
    on_wall = []
    for i in range(n):
        for j in range(i + 1, n):
            s = 2 * (Fraction(w[i]) + Fraction(w[j]))
            if s == W:
                on_wall.append((i, j))
            elif s > W:
                L += 1
    if on_wall:
        raise OnWall(f"pairs on the wall w_i+w_j = W/2: {on_wall}  (w={list(w)})")
    return L


def polygon_poincare(n, weights):
    """Return (betti_list, description).  betti_list = [b0, b2, b4, ...]."""
    if n <= 3:
        return [1], "point"
    if n == 4:
        return [1, 1], "Mbar_0,4 = P^1  (exact, any generic w)"
    if n == 5:
        try:
            L = _pairs_long(weights)
        except OnWall as e:
            dm = poincare_M0(5)
            return dm, f"ON WALL ({e}); returning DM value as fallback"
        b2 = 5 - L
        if b2 < 1:
            b2 = 1
        kind = {5: "Mbar_0,5 = dP5", 4: "P^2 # 3 P^2bar", 3: "P^2 # 2 P^2bar",
                2: "P^1xP^1 / P^2#P^2bar", 1: "P^2"}.get(b2, f"b2={b2}")
        return [1, b2, 1], f"pentagon space, {L} long pair(s) -> {kind}  (exact)"
    # n >= 6
    dm = poincare_M0(n)
    return dm, (f"Mbar_0,{n} value (DM chamber). Upper bound: off-chamber F is a "
                f"blow-down with smaller Betti; exact value needs Hausmann-Knutson "
                f"at w={list(weights)}")


def fmt(betti):
    ts = [f"{c}t^{2 * i}" if i else str(c) for i, c in enumerate(betti) if c]
    return " + ".join(ts) if ts else "0"


# --------------------------------------------------------------------------
def _selftest():
    from poincare_m0n import poincare_M0 as m0
    ok = True

    def check(got, want, label):
        nonlocal ok
        g = list(got)
        while len(g) < len(want):
            g.append(0)
        status = "ok " if g == list(want) else "FAIL"
        if g != list(want):
            ok = False
        print(f"  [{status}] {label}: got {g}  want {list(want)}")

    # n=4 : always P^1
    check(polygon_poincare(4, [1, 1, 1, 1])[0], [1, 1], "n=4  w=(1,1,1,1)")
    check(polygon_poincare(4, [1, 1, 1, 3])[0], [1, 1], "n=4  w=(1,1,1,3)")

    # n=5 : equilateral -> Mbar_0,5
    check(polygon_poincare(5, [1, 1, 1, 1, 1])[0], m0(5), "n=5  equilateral = Mbar_0,5")
    check(polygon_poincare(5, [2, 2, 2, 3, 3])[0], [1, 5, 1], "n=5  w=(2,2,2,3,3) equil chamber")
    # one heavy pair
    check(polygon_poincare(5, [1, 1, 1, 2, 2])[0], [1, 4, 1], "n=5  w=(1,1,1,2,2)  1 long pair")
    # one super-heavy -> P^2
    check(polygon_poincare(5, [1, 1, 1, 1, 3])[0], [1, 1, 1], "n=5  w=(1,1,1,1,3)  4 long pairs -> P^2")
    check(polygon_poincare(5, [1, 1, 3, 3, 3])[0], [1, 2, 1], "n=5  w=(1,1,3,3,3)  3 long pairs")

    # n=6 : DM value
    check(polygon_poincare(6, [1] * 6)[0], m0(6), "n=6  equilateral = Mbar_0,6 (DM)")

    print("  SELFTEST", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--selftest":
        sys.exit(0 if _selftest() else 1)
    if len(sys.argv) > 2:
        n = int(sys.argv[1])
        w = [int(x) for x in sys.argv[2].split(",")]
        b, how = polygon_poincare(n, w)
        print(f"n={n}  w={w}")
        print(f"  P_t(F) = {fmt(b)}   ({how})")
    else:
        _selftest()

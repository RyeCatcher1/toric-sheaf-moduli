#!/usr/bin/env python3
"""
Poincare polynomials of the Deligne-Mumford compactification \\bar M_{0,n}.

Implements:

  * the pi-sequence (2.3)
        pi_k(t) = (k-1)!/(k+1) * binom(t^2 - 2, k-1)
                = (t^2-2)(t^2-3)...(t^2-k) / (k+1)      (empty product for k=1)

  * the polynomials
        P_n(x)     = sum_{m=1}^{n-1} P_{n,m}(x)
        P_{n,m}(x) = (n+m-1)!/(n-1)! * B_{n-1,m}(x_1, x_2, ...)
    where B_{N,m} is the partial (incomplete) exponential Bell polynomial.

  * Theorem 2.4:
        P_{\\bar M_{0,n+1}}(t) = P_n( pi_1(t), ..., pi_{n-1}(t) )

Everything is exact (fractions.Fraction).  Polynomials are handled in the
variable u = t^2 and printed back in t at the end.
"""

from fractions import Fraction
from math import comb, factorial

# --------------------------------------------------------------------------
# minimal dense polynomial arithmetic; a poly is a list of Fraction coeffs,
# coeff[i] multiplies u**i
# --------------------------------------------------------------------------

def p_zero():
    return [Fraction(0)]

def p_const(c):
    return [Fraction(c)]

def p_trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def p_add(a, b):
    n = max(len(a), len(b))
    return p_trim([(a[i] if i < len(a) else Fraction(0)) +
                   (b[i] if i < len(b) else Fraction(0)) for i in range(n)])

def p_scale(a, s):
    s = Fraction(s)
    return p_trim([c * s for c in a])

def p_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return p_trim(out)

# --------------------------------------------------------------------------
# the pi-sequence:  pi_k as a polynomial in u = t^2
# --------------------------------------------------------------------------

def pi_poly(k):
    """pi_k(t) as a polynomial in u = t^2."""
    if k == 1:
        return [Fraction(1, 2)]
    acc = [Fraction(1)]                     # product_{j=2}^{k} (u - j)
    for j in range(2, k + 1):
        acc = p_mul(acc, [Fraction(-j), Fraction(1)])
    return p_scale(acc, Fraction(1, k + 1))

# --------------------------------------------------------------------------
# partial Bell polynomials evaluated at x_i = pi_i  (recurrence)
#   B_{n,k} = sum_{i=1}^{n-k+1} C(n-1, i-1) * x_i * B_{n-i, k-1}
# --------------------------------------------------------------------------

def bell_table(N, xs):
    """B[n][k] for 0 <= n,k <= N, each entry a polynomial in u."""
    B = [[p_zero() for _ in range(N + 1)] for _ in range(N + 1)]
    B[0][0] = p_const(1)
    for n in range(1, N + 1):
        for k in range(1, n + 1):
            acc = p_zero()
            for i in range(1, n - k + 2):
                term = p_scale(xs[i], comb(n - 1, i - 1))
                term = p_mul(term, B[n - i][k - 1])
                acc = p_add(acc, term)
            B[n][k] = acc
    return B

# --------------------------------------------------------------------------
# P_n(pi_1, ..., pi_{n-1})  ->  Poincare polynomial of \bar M_{0, n+1}
# --------------------------------------------------------------------------

def poincare_M0(n_plus_1):
    """Poincare polynomial of \\bar M_{0, n_plus_1}, as list of Betti numbers
    b_0, b_2, b_4, ...  (odd Betti numbers all vanish)."""
    n = n_plus_1 - 1
    N = n - 1
    xs = [None] + [pi_poly(k) for k in range(1, N + 1)]   # xs[1..N]
    B = bell_table(N, xs)
    res = p_zero()
    for m in range(1, n):
        coeff = Fraction(factorial(n + m - 1), factorial(n - 1))
        res = p_add(res, p_scale(B[N][m], coeff))
    betti = [c for c in res]
    assert all(c.denominator == 1 for c in betti), betti
    return [int(c) for c in betti]

# --------------------------------------------------------------------------

def fmt(betti):
    """pretty-print sum b_{2i} t^{2i}."""
    parts = []
    for i, b in enumerate(betti):
        if b == 0:
            continue
        if i == 0:
            parts.append(f"{b}")
        elif i == 1:
            parts.append("t^2" if b == 1 else f"{b}*t^2")
        else:
            parts.append(f"t^{2*i}" if b == 1 else f"{b}*t^{2*i}")
    return " + ".join(parts)

if __name__ == "__main__":
    import sys
    hi = int(sys.argv[1]) if len(sys.argv) > 1 else 17   # \bar M_{0,3} .. \bar M_{0,hi}
    for m in range(3, hi + 1):
        betti = poincare_M0(m)
        palo = betti == betti[::-1]
        euler = sum(betti)
        print(f"M_0,{m:<2}  (dim {m-3})")
        print(f"   P(t)  = {fmt(betti)}")
        print(f"   betti = {betti}   palindromic={palo}   chi={euler}")
        print()

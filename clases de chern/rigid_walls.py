"""
rigid_walls.py — pi_0 (and full Betti numbers) of M_H(2, c1, c2) on smooth
projective toric surfaces, by Ellingsrud–Göttsche wall-crossing starting from
the empty chamber.

Theory
------
Delta = 4 c2 - c1^2,  dim M = Delta - 3.  K.H < 0 for every ample H on a toric
surface, so every wall is good and M is smooth of expected dimension.

A wall of type (c1, c2) is a class eta with eta = c1 (mod 2), -Delta <= eta^2 < 0,
eta.H_W = 0 for some ample H_W; it carries strata with l + m = (Delta+eta^2)/4.
Crossing INTO the side eta.H < 0 adds P^{A-1}-bundles over Hilb^l x Hilb^m
(nonsplit extensions 0 -> I_{Z_l}(F) -> E -> I_{Z_m}(G) -> 0, F - G = eta) and
removes P^{B-1}-bundles, where
    A = l+m-1-(eta^2 - K.eta)/2 = dim Ext^1(I_{Z_m}(G), I_{Z_l}(F)),
    B = l+m-1-(eta^2 + K.eta)/2 .
Anchor: if f is a toric fibre with c1.f odd, M is empty for H near f.  Every
wall class has eta.f = c1.f odd, hence nonzero, so
    P(M_H) = sum over eta with eta.f > 0 > eta.H of  sum_{l+m} P_l P_m ([A] - [B]).

pi_0 only changes where a stratum has codimension 0, i.e. B = 0, which forces
l = m = 0, eta^2 = -Delta and K.eta = Delta - 2  ("rigid wall"); there a whole
component P^{Delta-3} is born or dies.  So b_0(M_H) is the signed count of
rigid walls between f and H.

Nef classes f with f^2 = 0 on a toric surface are toric fibrations (the polytope
is a segment), so the conic-bundle classes are exactly the opposite-ray pairs.

Conventions: fans start with (1,0),(0,1); Pic basis is {D3,...,Dn}; a class x
(basis coords) pairs with H via x . ell_tail, ell_i = H.D_i.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import sys, os, math, argparse, itertools, json, random, time
from fractions import Fraction
import numpy as np

sys.setrecursionlimit(10000)

# ----------------------------------------------------------------------------
# Surfaces
# ----------------------------------------------------------------------------

def rays_from_selfint(s):
    """Rays of the smooth toric surface with cyclic self-intersections s.
    v_{i-1} + v_{i+1} = -s_i v_i."""
    n = len(s)
    v = [(1, 0), (0, 1)]
    for i in range(1, n - 1):
        a, b = v[i]; c, d = v[i - 1]
        v.append((-s[i] * a - c, -s[i] * b - d))
    # closure
    a, b = v[n - 1]; c, d = v[n - 2]
    assert (-s[n - 1] * a - c, -s[n - 1] * b - d) == v[0], f"fan does not close: {s}"
    a, b = v[0]; c, d = v[n - 1]
    assert (-s[0] * a - c, -s[0] * b - d) == v[1], f"fan does not close: {s}"
    return v


def canonical(s):
    n = len(s); best = None
    for seq in (list(s), list(reversed(s))):
        for r in range(n):
            t = tuple(seq[r:] + seq[:r])
            if best is None or t < best:
                best = t
    return best


def blowups(s):
    n = len(s); out = []
    for i in range(n):
        j = (i + 1) % n
        t = list(s)
        t[i] -= 1; t[j] -= 1
        t.insert(i + 1, -1)   # for j == 0 this appends, which is also correct
        out.append(tuple(t))
    return out


def enumerate_surfaces(n_max, B):
    """All smooth complete toric surfaces with 4 <= n <= n_max rays and every
    self-intersection >= -B (up to isomorphism), as canonical sequences."""
    by_n = {4: sorted({canonical((0, -a, 0, a)) for a in range(0, B + 1)})}
    for n in range(5, n_max + 1):
        nxt = set()
        for s in by_n[n - 1]:
            for t in blowups(s):
                if min(t) >= -B:
                    nxt.add(canonical(t))
        by_n[n] = sorted(nxt)
    return by_n


class Surface:
    def __init__(self, s):
        self.s = tuple(s)
        self.n = n = len(s)
        self.k = k = n - 2
        self.rays = rays_from_selfint(s)
        assert self.rays[0] == (1, 0) and self.rays[1] == (0, 1)
        # D_i in basis D3..Dn
        D = np.zeros((n, k), dtype=np.int64)
        D[0] = [-self.rays[i][0] for i in range(2, n)]
        D[1] = [-self.rays[i][1] for i in range(2, n)]
        for i in range(2, n):
            D[i, i - 2] = 1
        self.D = D
        G = np.zeros((k, k), dtype=np.int64)
        for a in range(k):
            for b in range(k):
                i, j = a + 2, b + 2
                if i == j:
                    G[a, b] = s[i]
                elif (i - j) % n in (1, n - 1):
                    G[a, b] = 1
        self.G = G
        assert round(abs(np.linalg.det(G))) == 1, "Pic not unimodular?"
        self.K = -D.sum(axis=0)
        assert self.dot(self.K, self.K) == 12 - n
        self.fibrations = self._fibrations()

    def dot(self, x, y):
        return int(np.asarray(x, dtype=np.int64) @ self.G @ np.asarray(y, dtype=np.int64))

    def _fibrations(self):
        out = []
        for i in range(self.n):
            for j in range(i + 1, self.n):
                if self.rays[i] == (-self.rays[j][0], -self.rays[j][1]):
                    vx, vy = self.rays[i]
                    f = np.zeros(self.k, dtype=np.int64)
                    for m, (x, y) in enumerate(self.rays):
                        phi = vx * y - vy * x
                        if phi > 0:
                            f += phi * self.D[m]
                    assert self.dot(f, f) == 0 and self.dot(self.K, f) == -2
                    out.append(((i, j), f))
        return out

    # --- polarizations, parametrised by ell_i = H.D_i > 0, sum ell_i v_i = 0
    def ell_full(self, ell_tail):
        ell_tail = np.asarray(ell_tail)
        l1 = -sum(ell_tail[i - 2] * self.rays[i][0] for i in range(2, self.n))
        l2 = -sum(ell_tail[i - 2] * self.rays[i][1] for i in range(2, self.n))
        return np.concatenate([[l1, l2], ell_tail])

    def is_ample(self, ell_tail):
        return bool(np.all(self.ell_full(ell_tail) > 0))

    def H_class(self, ell_tail):
        """H in basis coordinates (integral: Pic is unimodular)."""
        H = np.linalg.solve(self.G.astype(float), np.asarray(ell_tail, float))
        Hi = np.rint(H).astype(np.int64)
        assert np.allclose(H, Hi)
        return Hi

    def walter_holds(self, ell_tail):
        """True if some ruling f has H.(K+f) < 0 (then M irreducible, Walter)."""
        return any(int((self.K + f) @ ell_tail) < 0 for _, f in self.fibrations)

    def label(self):
        return "(" + ",".join(map(str, self.s)) + ")"


# ----------------------------------------------------------------------------
# Lattice enumeration (Fincke–Pohst with a centre)
# ----------------------------------------------------------------------------

def fincke_pohst(R, bound, center=None):
    """All integer x with (x-c)^T R (x-c) <= bound (R positive definite)."""
    k = R.shape[0]
    c = np.zeros(k) if center is None else np.asarray(center, float)
    L = np.linalg.cholesky(R)
    U = L.T  # R = U^T U, U upper triangular
    out = []
    x = [0] * k
    tol = 1e-7 * max(1.0, bound)

    def rec(i, acc):
        s = 0.0
        for j in range(i + 1, k):
            s += U[i, j] * (x[j] - c[j])
        rem = bound - acc + tol
        if rem < 0:
            return
        rad = math.sqrt(rem) / U[i, i]
        ctr = c[i] - s / U[i, i]
        lo, hi = math.ceil(ctr - rad), math.floor(ctr + rad)
        for xi in range(lo, hi + 1):
            y = U[i, i] * (xi - c[i]) + s
            x[i] = xi
            if i == 0:
                out.append(tuple(x))
            else:
                rec(i - 1, acc + y * y)
        x[i] = 0

    rec(k - 1, 0.0)
    return out


def lll_form(R, delta=0.99):
    """LLL-reduce the standard basis w.r.t. the positive definite form R.
    Returns unimodular integer T (columns = reduced basis)."""
    k = R.shape[0]
    T = np.eye(k, dtype=np.int64)
    def ip(u, v): return float(u @ R @ v)
    def gso(T):
        B = T.astype(float); Bs = np.zeros_like(B); mu = np.zeros((k, k)); nrm = np.zeros(k)
        for i in range(k):
            v = B[:, i].copy()
            for j in range(i):
                mu[i, j] = ip(B[:, i], Bs[:, j]) / nrm[j]
                v -= mu[i, j] * Bs[:, j]
            Bs[:, i] = v; nrm[i] = ip(v, v)
        return mu, nrm
    mu, nrm = gso(T); i = 1; it = 0
    while i < k and it < 100000:
        it += 1
        for j in range(i - 1, -1, -1):
            r = int(round(mu[i, j]))
            if r:
                T[:, i] -= r * T[:, j]
                mu, nrm = gso(T)
        if nrm[i] >= (delta - mu[i, i - 1] ** 2) * nrm[i - 1]:
            i += 1
        else:
            T[:, [i - 1, i]] = T[:, [i, i - 1]]
            mu, nrm = gso(T)
            i = max(i - 1, 1)
    return T


try:
    from numba import njit
except ImportError:  # pragma: no cover
    njit = None

if njit is not None:
    @njit(cache=True)
    def _fp_kernel(U, c, bound, Gp, fv, lv, kv, bv, mult, Delta, rigid, out):
        """Enumerate y with ||U (y - c)||^2 <= bound; eta = base + mult*T y is
        represented through the transformed linear forms:
          a = fa0 + mult*fv.y, etc.  (bv = [a0, b0, k0, e0-terms...])
        Writes accepted y into out; returns count (or -1 on overflow)."""
        k = U.shape[0]
        x = np.zeros(k, np.int64); hi = np.zeros(k, np.int64)
        s = np.zeros(k); acc = np.zeros(k + 1)
        tol = 1e-7 * max(1.0, bound)
        cnt = 0
        i = k - 1
        # set up level i
        ss = 0.0
        rem = bound - acc[i + 1] + tol
        rad = np.sqrt(rem) / U[i, i]
        ctr = c[i]
        x[i] = np.int64(np.ceil(ctr - rad)) - 1
        hi[i] = np.int64(np.floor(ctr + rad))
        s[i] = 0.0
        while True:
            x[i] += 1
            if x[i] > hi[i]:
                i += 1
                if i == k:
                    break
                continue
            y = U[i, i] * (x[i] - c[i]) + s[i]
            acc[i] = acc[i + 1] + y * y
            if acc[i] > bound + tol:
                continue
            if i == 0:
                # leaf: eta = base + mult * T x ; linear data pretransformed
                a = bv[0]; b = bv[1]; ke = bv[2]; g0x = 0; q = 0
                for j in range(k):
                    a += mult * fv[j] * x[j]
                    b += mult * lv[j] * x[j]
                    ke += mult * kv[j] * x[j]
                    g0x += bv[4 + j] * x[j]
                if a % 2 == 0 or a * b > 0:
                    continue
                for j in range(k):
                    if x[j] != 0:
                        r = 0
                        for m in range(k):
                            r += Gp[j, m] * x[m]
                        q += x[j] * r
                # eta^2 = e0 + 2 mult (g0.x) + mult^2 x^T Gp x, g0 = T^T G base
                e2 = bv[3] + 2 * mult * g0x + mult * mult * q
                if e2 < -Delta or e2 >= 0:
                    continue
                if rigid and (e2 != -Delta or abs(ke) != Delta - 2):
                    continue
                if cnt >= out.shape[0]:
                    return -1
                out[cnt, :] = x
                cnt += 1
                continue
            i -= 1
            ss = 0.0
            for j in range(i + 1, k):
                ss += U[i, j] * (x[j] - c[j])
            s[i] = ss
            rem = bound - acc[i + 1] + tol
            if rem < 0:
                i += 1
                continue
            rad = np.sqrt(rem) / U[i, i]
            ctr = c[i] - ss / U[i, i]
            x[i] = np.int64(np.ceil(ctr - rad)) - 1
            hi[i] = np.int64(np.floor(ctr + rad))
        return cnt


def _enumerate_fast(S, R, bound, center, base, mult, f, ell, Delta, rigid):
    """eta = base + mult*z with (z-center)^T R (z-center) <= bound, filtered."""
    T = lll_form(R)
    Rp = T.T @ R @ T
    U = np.linalg.cholesky((Rp + Rp.T) / 2).T.copy()
    cp = np.linalg.solve(T.astype(float), center)
    G = S.G
    fv = (T.T @ (G @ f)).astype(np.int64)
    lv = (T.T @ ell).astype(np.int64)
    kv = (T.T @ (G @ S.K)).astype(np.int64)
    Gp = (T.T @ G @ T).astype(np.int64)
    base = np.asarray(base, dtype=np.int64)
    bv = np.concatenate([[int(base @ G @ f), int(base @ ell), int(base @ G @ S.K),
                          int(base @ G @ base)], T.T @ (G @ base)]).astype(np.int64)
    size = 4096
    while True:
        out = np.zeros((size, len(base)), np.int64)
        cnt = _fp_kernel(U, cp, float(bound), Gp, fv, lv, kv, bv, int(mult), int(Delta),
                         bool(rigid), out)
        if cnt >= 0:
            break
        size *= 8
    return [base + mult * (T @ out[i]) for i in range(cnt)]


def walls_between(S, f, ell_tail, Delta, rigid_only=False, parity=None):
    """Classes eta with -Delta <= eta^2 < 0 and (eta.f)(eta.H) <= 0,
    eta.f odd.  Returns list of (eta, a=eta.f, b=eta.H, eta^2, K.eta).
    If parity is given (0/1 vector), only eta = parity (mod 2).
    If rigid_only, only eta^2 = -Delta and |K.eta| = Delta - 2."""
    G = S.G.astype(float)
    ell = np.asarray(ell_tail, dtype=np.int64)
    Hc = S.H_class(ell)
    p = int(f @ ell)             # f.H
    q = int(Hc @ ell)            # H^2
    assert p > 0 and q > 0
    Fv = (S.G @ f).astype(float)  # eta.f = eta . Fv
    Lv = ell.astype(float)         # eta.H = eta . Lv
    A = p * math.sqrt(Delta / q)
    Bb = p * Delta / 2.0
    R = (-G + (np.outer(Fv, Lv) + np.outer(Lv, Fv)) / p
         + (1.0 / A**2 - q / p**2) * np.outer(Fv, Fv)
         + np.outer(Lv, Lv) / Bb**2)
    R = (R + R.T) / 2
    bound = Delta + 2.0
    k = S.k
    if njit is not None:
        if parity is None:
            etas = _enumerate_fast(S, R, bound, np.zeros(k), np.zeros(k, np.int64), 1,
                                   f, ell, Delta, rigid_only)
        else:
            eps = np.asarray(parity, dtype=np.int64)
            etas = _enumerate_fast(S, R, bound / 4.0, -eps / 2.0, eps, 2,
                                   f, ell, Delta, rigid_only)
    elif parity is None:
        pts = fincke_pohst(R, bound)
        etas = [np.array(z, dtype=np.int64) for z in pts]
    else:
        eps = np.asarray(parity, dtype=np.int64)
        pts = fincke_pohst(R, bound / 4.0, center=-eps / 2.0)
        etas = [eps + 2 * np.array(z, dtype=np.int64) for z in pts]
    out = []
    for eta in etas:
        a = int(eta @ S.G @ f)
        if a % 2 == 0:
            continue
        b = int(eta @ ell)
        if a * b > 0:
            continue
        e2 = int(eta @ S.G @ eta)
        if not (-Delta <= e2 < 0):
            continue
        ke = int(S.K @ S.G @ eta)
        if rigid_only and not (e2 == -Delta and abs(ke) == Delta - 2):
            continue
        out.append((eta, a, b, e2, ke))
    return out


# ----------------------------------------------------------------------------
# Poincaré polynomials (in t^2: index i <-> t^{2i})
# ----------------------------------------------------------------------------

def _pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def _padd(a, b, sign=1):
    n = max(len(a), len(b)); out = [0] * n
    for i, x in enumerate(a): out[i] += x
    for i, y in enumerate(b): out[i] += sign * y
    return out


def proj(N):
    """P(P^{N-1}) = 1 + t^2 + ... ; empty for N <= 0."""
    return [1] * N if N > 0 else [0]


_HILB_CACHE = {}

def hilb_poincare(b2, lmax):
    """P(S^[l]) for l = 0..lmax, S with b1=b3=0, b2 given (Göttsche)."""
    key = (b2, lmax)
    if key in _HILB_CACHE:
        return _HILB_CACHE[key]
    # series in q, coefficients polys in u = t^2
    series = [[1]] + [[0] for _ in range(lmax)]
    def mul_geom(series, k, shift, power):
        # multiply by 1/(1 - u^shift q^k)^power
        for _ in range(power):
            new = [list(c) for c in series]
            for l in range(lmax + 1):
                # new[l] = sum_{j>=0} series[l - j k] u^{j shift}
                acc = [0]
                j = 0
                while l - j * k >= 0:
                    acc = _padd(acc, [0] * (j * shift) + series[l - j * k])
                    j += 1
                new[l] = acc
            series = new
        return series
    for k in range(1, lmax + 1):
        series = mul_geom(series, k, k - 1, 1)
        series = mul_geom(series, k, k, b2)
        series = mul_geom(series, k, k + 1, 1)
    _HILB_CACHE[key] = series
    return series


def _trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poincare_M(S, ell_tail, eps, Delta, f):
    """Poincaré polynomial of M_H(2,c1,c2), c1 = eps (mod 2), Delta = 4c2-c1^2,
    by wall-crossing from the empty chamber near f (needs eps.f odd).
    Returns (poly in u=t^2, list of walls used, on_wall flag)."""
    assert int(np.asarray(eps) @ S.G @ f) % 2 == 1
    walls = walls_between(S, f, ell_tail, Delta, parity=eps)
    lmax = Delta // 4 + 1
    hp = hilb_poincare(S.n - 2, lmax)
    P = [0]; on_wall = False; used = []
    for eta, a, b, e2, ke in walls:
        if b == 0:
            on_wall = True
            continue
        if not (a > 0 > b):
            continue  # a<0<b is the same wall as -eta
        s = (Delta + e2) // 4
        assert (Delta + e2) % 4 == 0
        for l in range(s + 1):
            m = s - l
            Aext = l + m - 1 - (e2 - ke) // 2
            Bext = l + m - 1 - (e2 + ke) // 2
            term = _pmul(_pmul(hp[l], hp[m]), _padd(proj(Aext), proj(Bext), -1))
            P = _padd(P, term)
        used.append((tuple(int(x) for x in eta), a, b, e2, ke))
    return _trim(P), used, on_wall


def b0_rigid(S, ell_tail, Delta):
    """Signed rigid-wall counts, for every parity eps with an odd anchor.
    Returns {eps_tuple: {anchor_index: count}}; a parity whose rigid wall
    contains H maps to None (H is not generic for that parity)."""
    res = {}; on_wall = set()
    for fi, (_, f) in enumerate(S.fibrations):
        for eta, a, b, e2, ke in walls_between(S, f, ell_tail, Delta, rigid_only=True):
            eps = tuple(int(x) % 2 for x in eta)
            if b == 0:
                on_wall.add(eps)
                continue
            # orient: P^{Delta-3} lives on the side eta.H<0 when K.eta = Delta-2
            if ke != Delta - 2:
                continue
            sign = +1 if (a > 0 > b) else -1
            res.setdefault(eps, {}).setdefault(fi, 0)
            res[eps][fi] += sign
    for eps in on_wall:
        res[eps] = None
    return res


def anchors_for(S, eps):
    return [fi for fi, (_, f) in enumerate(S.fibrations)
            if int(np.asarray(eps) @ S.G @ f) % 2 == 1]


# ----------------------------------------------------------------------------
# Sampling polarizations
# ----------------------------------------------------------------------------

def sample_ells(S, count, bad_only, rng, scale=2000):
    """Integral ell_tail of ample H; if bad_only, H.(K+f) > 0 for all rulings f.
    Returns [] if that region has empty interior."""
    from scipy.optimize import linprog
    n, k = S.n, S.k
    # ell_full = M @ ell_tail
    M = np.zeros((n, k))
    for i in range(2, n):
        M[0, i - 2] = -S.rays[i][0]; M[1, i - 2] = -S.rays[i][1]; M[i, i - 2] = 1
    rows = [M]                       # ell_i >= t
    if bad_only:
        rows += [np.array([(S.K + f).astype(float)]) for _, f in S.fibrations]
    Arow = np.vstack(rows)
    # variables (ell_tail, t): maximise t s.t. Arow ell >= t, sum ell_full = 1
    A_ub = np.hstack([-Arow, np.ones((Arow.shape[0], 1))])
    b_ub = np.zeros(Arow.shape[0])
    A_eq = np.hstack([M.sum(axis=0)[None, :], [[0]]])
    res = linprog(np.r_[np.zeros(k), -1.0], A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1],
                  bounds=[(None, None)] * (k + 1), method="highs")
    if res.status != 0 or res.x[-1] <= 1e-9:
        return []
    center = res.x[:k]
    out = []; tries = 0
    while len(out) < count and tries < 20 * count:
        tries += 1
        c = rng.normal(size=k)
        r = linprog(np.r_[c, 0.0], A_ub=np.hstack([-Arow, np.zeros((Arow.shape[0], 1))]),
                    b_ub=np.zeros(Arow.shape[0]), A_eq=A_eq, b_eq=[1],
                    bounds=[(None, None)] * k + [(0, 0)], method="highs")
        if r.status != 0:
            continue
        lam = rng.uniform(0.02, 1.0)
        x = lam * center + (1 - lam) * r.x[:k]
        ell = np.rint(x * scale * rng.uniform(0.5, 1.5)).astype(np.int64)
        if not S.is_ample(ell):
            continue
        if bad_only and S.walter_holds(ell):
            continue
        out.append(ell)
    return out


# ----------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------

def scan(n_list, B, Deltas, samples, bad_only, seed, out_csv, full_check_every=0,
         verbose=True):
    rng = np.random.default_rng(seed)
    by_n = enumerate_surfaces(max(n_list), B)
    rows = []; hits = []; anomalies = []
    t0 = time.time()
    for n in n_list:
        surfs = by_n[n]
        if verbose:
            print(f"n={n}: {len(surfs)} surfaces (self-int >= -{B})"); sys.stdout.flush()
        for si, s in enumerate(surfs):
            S = Surface(s)
            if not S.fibrations:
                continue
            ells = sample_ells(S, samples, bad_only, rng)
            if not ells:
                rows.append(dict(n=n, fan=S.label(), bad_region=False))
                continue
            maxb0 = 0
            for ell in ells:
                walter = S.walter_holds(ell)
                for Delta in Deltas:
                    res = b0_rigid(S, ell, Delta)
                    for eps, per_anchor in res.items():
                        if per_anchor is None:
                            continue
                        anchors = anchors_for(S, eps)
                        vals = {fi: per_anchor.get(fi, 0) for fi in anchors}
                        if not vals:
                            continue
                        vset = set(vals.values())
                        b0 = max(vset)
                        # Delta = -c1^2 mod 4 is automatic for rigid eta
                        if len(vset) > 1 or min(vset) < 0:
                            anomalies.append(dict(fan=S.label(), ell=ell.tolist(),
                                                  Delta=Delta, eps=eps, vals=vals))
                        if b0 >= 2 and walter:
                            anomalies.append(dict(kind="walter", fan=S.label(),
                                                  ell=ell.tolist(), Delta=Delta,
                                                  eps=eps, b0=b0))
                        maxb0 = max(maxb0, b0)
                        if b0 >= 2:
                            hits.append(dict(n=n, fan=S.label(), rays=S.rays,
                                             ell=ell.tolist(),
                                             H=S.H_class(ell).tolist(), Delta=Delta,
                                             eps=list(eps), b0=b0, walter=walter))
            rows.append(dict(n=n, fan=S.label(), bad_region=True, samples=len(ells),
                             max_b0=maxb0))
            if verbose and (si % 50 == 0):
                print(f"  [{si}/{len(surfs)}] {S.label()} max_b0={maxb0} "
                      f"hits={len(hits)} anomalies={len(anomalies)} "
                      f"{time.time()-t0:.0f}s"); sys.stdout.flush()
    with open(out_csv, "w") as fh:
        json.dump(dict(rows=rows, hits=hits, anomalies=anomalies), fh, indent=1,
                  default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    return rows, hits, anomalies


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", default="10")
    ap.add_argument("--B", type=int, default=3)
    ap.add_argument("--Delta", default="4,5,6,7,8")
    ap.add_argument("--samples", type=int, default=20)
    ap.add_argument("--all-H", action="store_true", help="sample whole ample cone")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="rigid_walls_scan.json")
    a = ap.parse_args()
    ns = [int(x) for x in a.n.split(",")]
    Ds = [int(x) for x in a.Delta.split(",")]
    rows, hits, anom = scan(ns, a.B, Ds, a.samples, not a.all_H, a.seed, a.out)
    print(f"\nsurfaces={len(rows)} hits(b0>=2)={len(hits)} anomalies={len(anom)}")
    for h in hits[:20]:
        print("HIT", h)
    for x in anom[:20]:
        print("ANOMALY", x)

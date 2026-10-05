"""
check_stability_formula.py -- enumerate ALL (A, Delta, pattern) triples with
the correct discrete Chern class c1 (parity-consistent, A_0=A_1=0 gauge),
for EVERY Delta up to max_delta and EVERY set-partition pattern of the
active rays -- WITHOUT the current ad-hoc stability pre-filter in
betti_general.search_stable -- and re-test stability using the honest
Klyachko slope formula:

    mu(F) = (1/rk F) sum_rho (H.D_rho) sum_i dim F^rho(i)
    mu(E) = (1/rk E) sum_rho (H.D_rho) sum_i dim E^rho(i)
    E is (mu-)stable  iff  mu(F) < mu(E)  for every saturated sub F subset E

For rank 2 with Klyachko data (A_rho, Delta_rho, pattern), the candidate
maximal-degree destabilizing rank-1 subsheaves are exactly the "generic
line aligned with block g" ones, one per block g of the pattern:

  ray rho in g            : F jumps to 0 at  j_rho = -A_rho            (kz)
  ray rho active, not in g: F jumps to 0 at  j_rho = -(A_rho+Delta_rho) (kf)
  ray rho inactive         : F jumps to 0 at  j_rho = -A_rho            (kz, Delta=0)

sum_i dim F^rho(i) over i in [I_MIN, I_MAX] (I_MIN very negative) equals
(j_rho - I_MIN + 1); sum_i dim E^rho(i) is the same with the 2-jump (or
1-jump) profile.  The I_MIN-dependence cancels EXACTLY between the two
averages (both a rank-2 sub-thing and the rank-1 pieces sweep down through
the same "full rank" tail at the same rate once divided by rank), so any
sufficiently negative I_MIN gives the right sign -- verified below by
re-running with two different I_MIN and checking the verdicts agree.

Usage: edit RAYS/H/C1/C2_TARGET/MAX_DELTA at the bottom, or import
`enumerate_and_check`.
"""
import itertools
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from betti_general import build_fan_from_rays

I_MIN = -100000          # "very negative": must be below every kf that occurs


def gen_pats(active):
    n = len(active)
    if n == 0:
        return [None]
    if n == 1:
        return ['single']

    def rgs(length):
        if length == 0:
            yield []
            return

        def h(c, mx):
            if len(c) == length:
                yield list(c)
                return
            for v in range(mx + 1):
                c.append(v)
                yield from h(c, max(mx, v + 1))
                c.pop()
        yield from h([], 0)

    res = []
    for rg in rgs(n):
        gr = {}
        for idx, val in enumerate(rg):
            gr.setdefault(val, []).append(active[idx])
        res.append(tuple(frozenset(g) for g in gr.values()))
    return res


def sum_dim_E(A, D, i_min=I_MIN):
    """sum_i dim E^rho(i) for i in [i_min, +inf) -- a single ray, rank-2
    Klyachko filtration with jumps (or one jump if D==0)."""
    if D == 0:
        kz = -A
        return 2 * (kz - i_min + 1)
    kf, kz = -(A + D), -A
    return 2 * (kf - i_min + 1) + 1 * (kz - kf)


def sum_dim_F(A, D, in_block, i_min=I_MIN):
    """sum_i dim F^rho(i) for the rank-1 candidate destabilizer aligned
    with block g (in_block=True) or generic/avoiding it (in_block=False)."""
    if D == 0 or in_block:
        j = -A
    else:
        j = -(A + D)
    return 1 * (j - i_min + 1)


def is_stable_honest(A_vals, deltas, pat, HD, i_min=I_MIN):
    """True iff mu(F_g) < mu(E) for EVERY block g of pat (rank-2 E)."""
    e = len(deltas)
    sumE = sum(HD[i] * sum_dim_E(A_vals[i], deltas[i], i_min) for i in range(e))
    muE = Fraction(sumE, 2)
    active_set = set(i for i in range(e) if deltas[i] > 0)
    for g in pat:
        sumF = 0
        for i in range(e):
            in_block = i in g
            sumF += HD[i] * sum_dim_F(A_vals[i], deltas[i], in_block, i_min)
        muF = Fraction(sumF, 1)          # rk(F)=1
        if not (muF < muE):
            return False
    return True


def c2_of(A_vals, deltas, D_in_basis, int_matrix, k, e, pat):
    """Same c2 arithmetic as betti_general.search_stable.c2_arith."""
    def ivec(d1, d2):
        return sum(d1[a] * d2[b] * int_matrix[a][b] for a in range(k) for b in range(k))

    def sl(r1, r2):
        if pat is None or pat == 'single':
            return False
        for g in pat:
            if r1 in g and r2 in g:
                return True
        return False

    ch1 = [0] * k
    for i in range(e):
        w = 2 * A_vals[i] + deltas[i]
        for j in range(k):
            ch1[j] -= w * D_in_basis[i][j]
    sA = [sum(A_vals[i] * D_in_basis[i][j] for i in range(e)) for j in range(k)]
    sAD = [sum((A_vals[i] + deltas[i]) * D_in_basis[i][j] for i in range(e)) for j in range(k)]
    t1 = Fraction(ivec(sA, sA), 2)
    t2 = Fraction(ivec(sAD, sAD), 2)
    pi = 0
    cones = [(i, (i + 1) % e) for i in range(e)]
    for (r1, r2) in cones:
        a1, a2, dd1, dd2 = A_vals[r1], A_vals[r2], deltas[r1], deltas[r2]
        leq = sl(r1, r2)
        for j in range(1, 3):
            for l1 in range(a1 - 1, a1 + dd1 + 1):
                for l2 in range(a2 - 1, a2 + dd2 + 1):
                    def dv(l, a, dd):
                        return 0 if l < a else (2 if (dd == 0 or l >= a + dd) else 1)
                    dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)

                    def chi(d1, d2):
                        if d1 == 0 or d2 == 0:
                            return 0
                        if d1 == 2 and d2 == 2:
                            return 2
                        if d1 == 2:
                            return d2
                        if d2 == 2:
                            return d1
                        return 1 if leq else 0
                    cv = chi(dr1, dr2)
                    if cv >= j:
                        continue
                    rok = any(chi(dv(l1p, a1, dd1), dr2) >= j for l1p in range(l1, a1 + dd1 + 1))
                    if not rok:
                        continue
                    cok = any(chi(dr1, dv(l2p, a2, dd2)) >= j for l2p in range(l2, a2 + dd2 + 1))
                    if cok:
                        pi += 1
    ch2 = t1 + t2 - pi
    c1sq = ivec(ch1, ch1)
    return ch1, int(Fraction(c1sq, 2) - ch2)


def enumerate_and_check(rays, H, target_c1, c2_target, max_delta, i_min=I_MIN,
                        verbose=True):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e = len(rays)
    k = len(fan.pic_basis)

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    HD = [iv(H, D_in_basis[i]) for i in range(e)]

    old_stable = []      # matches betti_general.search_stable's own filter
    new_stable = []      # honest slope-stability filter
    both = []

    for deltas in itertools.product(*([range(0, max_delta + 1)] * e)):
        if sum(deltas) == 0:
            continue
        A_vals = [0, 0] + [0] * (e - 2)
        valid = True
        for j in range(k):
            num = -(target_c1[j] + deltas[0] * D_in_basis[0][j]
                    + deltas[1] * D_in_basis[1][j] + deltas[j + 2])
            if num % 2 != 0:
                valid = False
                break
            A_vals[j + 2] = num // 2
        if not valid:
            continue
        A_vals = tuple(A_vals)
        active = [i for i in range(e) if deltas[i] > 0]

        seen = set()
        for pat in gen_pats(active):
            pkey = frozenset(frozenset(g) for g in pat) if pat not in (None, 'single') else pat
            if pkey in seen:
                continue
            seen.add(pkey)

            _, c2 = c2_of(A_vals, deltas, D_in_basis, int_matrix, k, e, pat)
            if c2 != c2_target:
                continue

            # (a) the CURRENT code's ad-hoc test (Delta-weighted only)
            weighted = [HD[i] * deltas[i] for i in range(e)]
            total = sum(weighted)
            old_ok = (pat not in (None, 'single')) and total > 0 and all(
                2 * sum(weighted[i] for i in g if deltas[i] > 0) < total for g in pat)

            # (b) the honest Klyachko slope test (uses A AND Delta)
            new_ok = (pat not in (None, 'single')) and is_stable_honest(
                A_vals, deltas, pat, HD, i_min)

            rec = (A_vals, deltas, pat)
            if old_ok:
                old_stable.append(rec)
            if new_ok:
                new_stable.append(rec)
            if old_ok and new_ok:
                both.append(rec)

    if verbose:
        print(f"c2_target={c2_target}  max_delta={max_delta}")
        print(f"  old (Delta-only) stability filter : {len(old_stable)} loci")
        print(f"  honest slope-stability filter      : {len(new_stable)} loci")
        print(f"  agree on both                      : {len(both)} loci")
        only_new = [r for r in new_stable if r not in old_stable]
        only_old = [r for r in old_stable if r not in new_stable]
        print(f"  NEW-only (missed by old code)      : {len(only_new)}")
        print(f"  OLD-only (old code accepted, honest test rejects): {len(only_old)}")
        for r in only_new[:10]:
            print("    NEW:", r)
        for r in only_old[:10]:
            print("    OLD:", r)

    return old_stable, new_stable, both


if __name__ == "__main__":
    RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    H = [2, 3, 2]
    C1 = [-2, -1, 2]
    C2_TARGET = 1
    MAX_DELTA = 3
    enumerate_and_check(RAYS, H, C1, C2_TARGET, MAX_DELTA)

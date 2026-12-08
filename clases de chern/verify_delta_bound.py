"""
verify_delta_bound.py — Verifica la identidad  Delta^2 = 4*pi - disc  y deriva
una cota rigurosa para los Delta dados c1, c2.

IDENTIDAD (derivada):
    L := sum_i A_i D_i,   M := sum_i (A_i+Delta_i) D_i,   Delta := sum_i Delta_i D_i
    c1 = -(L+M),  ch2 = L^2/2 + M^2/2 - pi   =>   c2 = L.M + pi
    con la gauge L = -(c1+Delta)/2  =>  L.M = (c1^2 - Delta^2)/4
    =>  Delta^2 = 4*pi - disc,     disc := 4c2 - c1^2

CLAIM sobre pi:  pi = sum_{sigma=(i,i+1)} eps_sigma * Delta_i * Delta_{i+1}
  donde eps_sigma = 1 si los dos rayos del cono tienen RECTAS DISTINTAS, 0 si
  comparten recta.  (En el nivel j=2 el loop de c2_arith nunca cuenta nada; en
  j=1 solo cuenta las celdas con ambas dims = 1 y rectas distintas.)

Este script:
  1. compara pi_claim contra el pi que calcula el codigo, sobre miles de casos
  2. verifica la identidad Delta^2 = 4*pi - disc
  3. usa la identidad para acotar los Delta y comprobar que la enumeracion
     con max_delta dado fue COMPLETA para c2 = 1
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
from fractions import Fraction
from itertools import product as iterproduct

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]   # dP7
C1 = [0, 0, -1]
C2 = 1

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)
cones_f = fan.cones


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


def pi_from_code(A_vals, deltas, pat):
    """El pi que calcula c2_arith en betti_general (copiado literal)."""
    def sl(r1, r2):
        if not isinstance(pat, tuple):
            return False
        return any(r1 in g and r2 in g for g in pat)
    pi = 0
    for ci, (r1, r2) in enumerate(cones_f):
        a1, a2, dd1, dd2 = A_vals[r1], A_vals[r2], deltas[r1], deltas[r2]
        leq = sl(r1, r2)
        for j in range(1, 3):
            for l1 in range(a1 - 1, a1 + dd1 + 1):
                for l2 in range(a2 - 1, a2 + dd2 + 1):
                    def dv(l, a, dd):
                        return 0 if l < a else (2 if (dd == 0 or l >= a + dd) else 1)
                    dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)
                    def chi_fn(d1, d2):
                        if d1 == 0 or d2 == 0: return 0
                        if d1 == 2 and d2 == 2: return 2
                        if d1 == 2: return d2
                        if d2 == 2: return d1
                        return 1 if leq else 0
                    if chi_fn(dr1, dr2) >= j: continue
                    if not any(chi_fn(dv(x, a1, dd1), dr2) >= j
                               for x in range(l1, a1 + dd1 + 1)):
                        continue
                    if any(chi_fn(dr1, dv(x, a2, dd2)) >= j
                           for x in range(l2, a2 + dd2 + 1)):
                        pi += 1
    return pi


def pi_claim(deltas, pat):
    """pi = sum_{conos con rectas distintas} Delta_i * Delta_{i+1}"""
    def same(r1, r2):
        if not isinstance(pat, tuple):
            return False
        return any(r1 in g and r2 in g for g in pat)
    tot = 0
    for (r1, r2) in cones_f:
        if not same(r1, r2):
            tot += deltas[r1] * deltas[r2]
    return tot


def c2_full(A_vals, deltas, pat):
    """c2 completo, como en betti_general."""
    sA = [sum(A_vals[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    sAD = [sum((A_vals[i]+deltas[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    t1 = Fraction(iv(sA, sA), 2)
    t2 = Fraction(iv(sAD, sAD), 2)
    pi = pi_from_code(A_vals, deltas, pat)
    ch1 = [0]*k
    for i in range(e):
        w = 2*A_vals[i] + deltas[i]
        for j in range(k):
            ch1[j] -= w*D_in_basis[i][j]
    return int(Fraction(iv(ch1, ch1), 2) - (t1 + t2 - pi)), ch1, pi


def gen_pats(active):
    n = len(active)
    if n < 2:
        return []
    def rgs(m):
        def h(c, mx):
            if len(c) == m:
                yield list(c); return
            for v in range(mx+1):
                c.append(v); yield from h(c, max(mx, v+1)); c.pop()
        yield from h([], 0)
    out, seen = [], set()
    for rg in rgs(n):
        gr = {}
        for idx, val in enumerate(rg):
            gr.setdefault(val, []).append(active[idx])
        pat = tuple(frozenset(g) for g in gr.values())
        pk = frozenset(pat)
        if pk not in seen:
            seen.add(pk)
            out.append(pat)
    return out


print("=" * 84)
print("VERIFICACION de la identidad  Delta^2 = 4*pi - disc")
print("=" * 84)
a_self = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
print(f"  superficie: dP7, autointersecciones a_i = {a_self}")
print(f"  c1 = {C1},  c1^2 = {iv(C1,C1)},  c2 = {C2}")
disc = 4*C2 - iv(C1, C1)
print(f"  disc = 4*c2 - c1^2 = {disc}")
print()

MD = 6
n_pi_ok = n_pi_bad = 0
n_id_ok = n_id_bad = 0
bad_examples = []
hits_c2 = []

for deltas in iterproduct(range(0, MD+1), repeat=e):
    if sum(deltas) == 0:
        continue
    A = [0, 0] + [0]*(e-2)
    ok = True
    for j in range(k):
        num = -(C1[j] + deltas[0]*D_in_basis[0][j] + deltas[1]*D_in_basis[1][j] + deltas[j+2])
        if num % 2:
            ok = False; break
        A[j+2] = num // 2
    if not ok:
        continue
    A = tuple(A)
    active = [i for i in range(e) if deltas[i] > 0]
    for pat in gen_pats(active):
        # 1) pi
        p_code = pi_from_code(A, deltas, pat)
        p_claim = pi_claim(deltas, pat)
        if p_code == p_claim:
            n_pi_ok += 1
        else:
            n_pi_bad += 1
            if len(bad_examples) < 5:
                bad_examples.append(('pi', deltas, pat, p_code, p_claim))
        # 2) identidad
        c2v, ch1, pi = c2_full(A, deltas, pat)
        if ch1 != list(C1):
            continue
        Dclass = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        D2 = iv(Dclass, Dclass)
        disc_here = 4*c2v - iv(ch1, ch1)
        lhs, rhs = D2, 4*pi - disc_here
        if lhs == rhs:
            n_id_ok += 1
        else:
            n_id_bad += 1
            if len(bad_examples) < 10:
                bad_examples.append(('id', deltas, pat, lhs, rhs))
        if c2v == C2:
            hits_c2.append((deltas, pat, pi, D2))

print(f"1) pi_claim vs pi_codigo:  {n_pi_ok} coinciden, {n_pi_bad} difieren")
print(f"2) identidad Delta^2 = 4pi - disc:  {n_id_ok} OK, {n_id_bad} fallan")
if bad_examples:
    print("   contraejemplos:")
    for tag, d, p, x, y in bad_examples:
        print(f"      [{tag}] Delta={d} pat={p}: {x} vs {y}")
print()

print(f"3) candidatos con c1={C1} y c2={C2} (Delta <= {MD}): {len(hits_c2)}")
if hits_c2:
    mx = max(max(d) for d, _, _, _ in hits_c2)
    print(f"   max Delta_i observado = {mx}")
    print(f"   suma Delta_i: min={min(sum(d) for d,_,_,_ in hits_c2)}, "
          f"max={max(sum(d) for d,_,_,_ in hits_c2)}")
print()

# ---- cota rigurosa desde la identidad ----
print("=" * 84)
print("COTA para c2 = 1")
print("=" * 84)
print("La identidad, expandiendo Delta^2 = sum a_i Delta_i^2 + 2 sum_{i~j} Delta_i Delta_j:")
print()
print("   sum_i a_i Delta_i^2  - 2 sum_{distintas} D_i D_j  + 2 sum_{iguales} D_i D_j  =  -disc")
print()
print(f"En dP7 (a = {a_self}, disc = {disc}):")
print()
print("   Delta_3^2 + Delta_4^2 + Delta_5^2 + 2*sum_{distintas} = 5 + 2*sum_{iguales}")
print()
print("Todos los terminos de la izquierda son >= 0.")
print("La estabilidad exige m >= 3 grupos (con m=2 un grupo tiene >= la mitad del peso),")
print("asi que a lo sumo (e_activos - m) <= 2 conos tienen rectas iguales.")
print()
print("Caso 'todas las rectas distintas' (sum_{iguales} = 0):")
print("   Delta_3^2+Delta_4^2+Delta_5^2 <= 5   =>   Delta_3,Delta_4,Delta_5 <= 2")
print("   2*Delta_i*Delta_j <= 5 para pares adyacentes  =>  Delta_1,Delta_2 <= 2")
print()

# comprobar empiricamente cuanto puede crecer sum_{iguales}
print("Chequeo: cuanto puede valer 2*sum_{iguales} para candidatos con c2=1?")
if hits_c2:
    same_vals = []
    for d, pat, pi, D2 in hits_c2:
        tot_same = 0
        for (r1, r2) in cones_f:
            if any(r1 in g and r2 in g for g in pat):
                tot_same += d[r1]*d[r2]
        same_vals.append(2*tot_same)
    print(f"   min={min(same_vals)}, max={max(same_vals)}")
    print(f"   => la cota efectiva es Delta_i^2 <= 5 + {max(same_vals)} = {5+max(same_vals)}")
    print(f"   => Delta_i <= {int((5+max(same_vals))**0.5)}")
print()

print("=" * 84)
print("CONCLUSION")
print("=" * 84)
print("Si la identidad y la formula de pi se verifican arriba, entonces para c2=1")
print("en dP7 los Delta_i estan acotados por una constante explicita, y la")
print("enumeracion con max_delta suficiente es COMPLETA: si no aparecen fibrados")
print("estables en una camara, el moduli de fibrados TORICOS es genuinamente vacio.")

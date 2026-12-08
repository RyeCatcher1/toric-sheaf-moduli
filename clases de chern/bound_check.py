"""
bound_check.py — Confirma las dos piezas de la cota y la enuncia con cuidado.

Piezas:
  (P1)  pi = sum_{conos con rectas distintas} Delta_i * Delta_{i+1}
  (P2)  Delta^2 = 4*pi - disc,   con Delta = sum_i Delta_i D_i, disc = 4c2 - c1^2

Si valen, entonces despejando:
      sum_i a_i Delta_i^2 + 2*S_dist  =  -disc + 2*S_same          (*)
donde  S_dist = sum_{conos rectas distintas} Delta_i Delta_j
       S_same = sum_{conos misma recta}     Delta_i Delta_j
y  a_i = D_i^2.  Notar que  S_dist  aparece tambien dentro de pi.

Reescribiendo con  sum_{todos los conos} = S_dist + S_same:
      sum_i a_i Delta_i^2 + 2*S_dist - 2*S_same = -disc

Este script imprime, para los candidatos con c1,c2 fijos:
  - si (P1) y (P2) se cumplen SIEMPRE
  - el maximo Delta_i efectivamente alcanzado ENTRE LOS ESTABLES
  - el maximo Delta_i entre todos los candidatos (estables o no)
para distinguir "cota sobre estables" de "cota sobre candidatos".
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

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1, C2 = [0, 0, -1], 1
MD = 4

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)
cones_f = fan.cones


def iv(a, b):
    return sum(a[i]*b[j]*int_matrix[i][j] for i in range(k) for j in range(k))


def pi_code(A, d, pat):
    def sl(r1, r2):
        return isinstance(pat, tuple) and any(r1 in g and r2 in g for g in pat)
    pi = 0
    for (r1, r2) in cones_f:
        a1, a2, dd1, dd2 = A[r1], A[r2], d[r1], d[r2]
        leq = sl(r1, r2)
        for j in (1, 2):
            for l1 in range(a1-1, a1+dd1+1):
                for l2 in range(a2-1, a2+dd2+1):
                    dv = lambda l, a, dd: 0 if l < a else (2 if (dd == 0 or l >= a+dd) else 1)
                    dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)
                    def ch(x, y):
                        if x == 0 or y == 0: return 0
                        if x == 2 and y == 2: return 2
                        if x == 2: return y
                        if y == 2: return x
                        return 1 if leq else 0
                    if ch(dr1, dr2) >= j: continue
                    if not any(ch(dv(t, a1, dd1), dr2) >= j for t in range(l1, a1+dd1+1)):
                        continue
                    if any(ch(dr1, dv(t, a2, dd2)) >= j for t in range(l2, a2+dd2+1)):
                        pi += 1
    return pi


def pi_formula(d, pat):
    same = lambda r1, r2: isinstance(pat, tuple) and any(r1 in g and r2 in g for g in pat)
    return sum(d[r1]*d[r2] for (r1, r2) in cones_f if not same(r1, r2))


def gen_pats(active):
    n = len(active)
    if n < 2: return []
    def rgs(m):
        def h(c, mx):
            if len(c) == m: yield list(c); return
            for v in range(mx+1): c.append(v); yield from h(c, max(mx, v+1)); c.pop()
        yield from h([], 0)
    out, seen = [], set()
    for rg in rgs(n):
        gr = {}
        for i, v in enumerate(rg): gr.setdefault(v, []).append(active[i])
        pat = tuple(frozenset(g) for g in gr.values())
        if frozenset(pat) not in seen:
            seen.add(frozenset(pat)); out.append(pat)
    return out


a_self = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
disc = 4*C2 - iv(C1, C1)
print(f"dP7  a_i={a_self}  c1={C1}  c1^2={iv(C1,C1)}  c2={C2}  disc={disc}")
print(f"chequeando Delta <= {MD}")
print()

p1_ok = p1_bad = p2_ok = p2_bad = 0
bad = []
cands_c2 = []

for d in iterproduct(range(MD+1), repeat=e):
    if sum(d) == 0: continue
    A = [0, 0, 0, 0, 0]
    ok = True
    for j in range(k):
        num = -(C1[j] + d[0]*D_in_basis[0][j] + d[1]*D_in_basis[1][j] + d[j+2])
        if num % 2: ok = False; break
        A[j+2] = num//2
    if not ok: continue
    A = tuple(A)
    for pat in gen_pats([i for i in range(e) if d[i] > 0]):
        pc, pf = pi_code(A, d, pat), pi_formula(d, pat)
        if pc == pf: p1_ok += 1
        else:
            p1_bad += 1
            if len(bad) < 4: bad.append(('P1', d, pat, pc, pf))
        # c2 y ch1
        sA = [sum(A[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        sAD = [sum((A[i]+d[i])*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        ch1 = [0]*k
        for i in range(e):
            w = 2*A[i] + d[i]
            for j in range(k): ch1[j] -= w*D_in_basis[i][j]
        c2v = int(Fraction(iv(ch1, ch1), 2)
                  - (Fraction(iv(sA, sA), 2) + Fraction(iv(sAD, sAD), 2) - pc))
        Dc = [sum(d[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        D2 = iv(Dc, Dc)
        dh = 4*c2v - iv(ch1, ch1)
        if D2 == 4*pc - dh: p2_ok += 1
        else:
            p2_bad += 1
            if len(bad) < 8: bad.append(('P2', d, pat, D2, 4*pc-dh))
        if ch1 == list(C1) and c2v == C2:
            cands_c2.append((d, pat, pc))

print(f"(P1) pi = sum_{{distintas}} Di*Dj :  {p1_ok} OK, {p1_bad} fallan")
print(f"(P2) Delta^2 = 4pi - disc       :  {p2_ok} OK, {p2_bad} fallan")
for t, d, p, x, y in bad:
    print(f"    [{t}] Delta={d}: {x} vs {y}")
print()

print(f"candidatos con c1={C1}, c2={C2}: {len(cands_c2)}")
if cands_c2:
    print(f"  max Delta_i entre TODOS los candidatos = {max(max(d) for d,_,_ in cands_c2)}")
    # cuantos grupos tiene cada uno
    by_m = {}
    for d, pat, pc in cands_c2:
        by_m.setdefault(len(pat), []).append((d, pat))
    for m in sorted(by_m):
        mx = max(max(d) for d, _ in by_m[m])
        print(f"  con m={m} grupos: {len(by_m[m])} candidatos, max Delta_i = {mx}")
    # los que tienen m>=3 son los unicos que pueden ser estables
    st = [x for m in by_m if m >= 3 for x in by_m[m]]
    if st:
        print(f"  con m>=3 (los unicos posiblemente estables): {len(st)}, "
              f"max Delta_i = {max(max(d) for d,_ in st)}")

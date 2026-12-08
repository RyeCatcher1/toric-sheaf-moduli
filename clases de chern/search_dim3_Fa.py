"""
search_dim3_Fa.py — Buscar moduli de dim 3 sobre F_a hechos de puros VBs,
con al menos 3 cámaras no triviales.

dim M = 4c2 - c1^2 - 3 = 3  =>  4c2 - c1^2 = 6

En F_a: c1 = c1_E * E + c1_F * F,  c1^2 = 2*c1_E*c1_F - a*c1_F^2
Entonces: 4*c2 = 6 + c1^2 = 6 + 2*c1_E*c1_F - a*c1_F^2
Necesitamos c2 entero: (6 + 2*c1_E*c1_F - a*c1_F^2) % 4 == 0

c1·H impar: c1·(alpha*E + beta*F) = c1_E*beta + c1_F*(alpha - a*beta)
  = c1_F*alpha + (c1_E - a*c1_F)*beta  impar para algún H amplio.

Estrategia: para cada (a, c1_E, c1_F) buscar con varios H,
contar cuántas paredes relevantes hay, y si hay >=3 cámaras no vacías reportar.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io
from math import gcd
from fractions import Fraction
from itertools import product as iterproduct

sys.path.insert(0, '.')
sys.path.insert(0, 'calculo_numeros_de_betti')

from search_kool_Fa import (fan_Fa, search_stable_Fa, is_stable_kool,
                             generate_patterns_4rays, get_effective_patterns,
                             compute_c1_c2_kool_Fa)

MAX_DELTA = 4


def find_cases():
    """Genera casos (a, c1_E, c1_F, c2) con dim=3 y c1·H impar posible."""
    cases = []
    for a in range(0, 6):
        for c1_E in range(-4, 5):
            for c1_F in range(-4, 5):
                if c1_E == 0 and c1_F == 0:
                    continue
                c1_sq = 2*c1_E*c1_F - a*c1_F**2
                num = 6 + c1_sq
                if num % 4 != 0:
                    continue
                c2 = num // 4
                if c2 < 1:
                    continue
                # c1·H = c1_F*alpha + (c1_E - a*c1_F)*beta
                # Para que exista H amplio con c1·H impar, necesitamos que
                # no sea el caso que c1_F y (c1_E - a*c1_F) sean ambos pares
                coeff_a = c1_F
                coeff_b = c1_E - a*c1_F
                if coeff_a % 2 == 0 and coeff_b % 2 == 0:
                    continue  # c1·H siempre par
                cases.append((a, c1_E, c1_F, c2, c1_sq))
    return cases


def count_walls_fast(a, c1_E, c1_F, c2):
    """Cuenta paredes relevantes enumerando candidatos y extrayendo V_g."""
    # D_classes en Pic {E,F}: D1=E=(1,0), D2=F=(0,1), D3=E=(1,0), D4=aE+F=(a,1)
    D_classes = [(1, 0), (0, 1), (1, 0), (a, 1)]

    def iv(d1, d2):
        return d1[0]*d2[1] + d1[1]*d2[0] - a*d1[1]*d2[1]

    patterns = generate_patterns_4rays()
    walls = set()
    n_cands = 0

    for d1 in range(0, MAX_DELTA+1):
        for d2 in range(0, MAX_DELTA+1):
            for d3 in range(0, MAX_DELTA+1):
                for d4 in range(0, MAX_DELTA+1):
                    if d1+d2+d3+d4 == 0:
                        continue
                    deltas = (d1, d2, d3, d4)
                    # Gauge A1=A2=0, solve for A3, A4
                    num_A4 = -(c1_F + d2 + d4)
                    if num_A4 % 2 != 0:
                        continue
                    A4 = num_A4 // 2
                    num_A3 = -c1_E - d1 - d3 + a*(c1_F + d2)
                    if num_A3 % 2 != 0:
                        continue
                    A3 = num_A3 // 2
                    A_vals = (0, 0, A3, A4)

                    active = [i for i in range(4) if deltas[i] > 0]
                    effective = get_effective_patterns(active, patterns)

                    for pattern in effective:
                        # Quick c2 check
                        c1e, c1f, c2v = compute_c1_c2_kool_Fa(a, A_vals, deltas, pattern)
                        if int(c1e) != c1_E or int(c1f) != c1_F or int(c2v) != c2:
                            continue
                        n_cands += 1

                        # Extract walls from this candidate
                        if pattern == 'all_distinct':
                            groups = [frozenset([i]) for i in active]
                        elif pattern == 'all_equal':
                            groups = [frozenset(active)]
                        else:
                            groups = list(pattern)

                        tot_E = sum(deltas[i]*D_classes[i][0] for i in range(4))
                        tot_F = sum(deltas[i]*D_classes[i][1] for i in range(4))

                        for g in groups:
                            gE = sum(deltas[i]*D_classes[i][0] for i in g)
                            gF = sum(deltas[i]*D_classes[i][1] for i in g)
                            Vg = (tot_E - 2*gE, tot_F - 2*gF)
                            if Vg == (0, 0):
                                continue
                            # Normalize
                            g_val = gcd(abs(Vg[0]), abs(Vg[1]))
                            if g_val > 1:
                                Vg = (Vg[0]//g_val, Vg[1]//g_val)
                            neg = (-Vg[0], -Vg[1])
                            walls.add(min(Vg, neg))

    # Filter relevant: wall f·H = 0 cuts the ample cone
    # H = (alpha, beta) ample on F_a iff beta > 0 and alpha - a*beta > 0
    # i.e., alpha > a*beta > 0
    # Functional: H·V = iv(H, V) = alpha*V[1] + beta*V[0] - a*beta*V[1]
    #           = V[1]*alpha + (V[0] - a*V[1])*beta
    # = 0 defines a line. Cuts ample cone if there exist alpha > a*beta, beta > 0 with f=0.
    # i.e., alpha/beta = -(V[0]-a*V[1])/V[1] and this ratio must be > a.
    relevant = []
    for V in walls:
        # f(alpha, beta) = V[1]*alpha + (V[0]-a*V[1])*beta
        c_alpha = V[1]
        c_beta = V[0] - a*V[1]
        # The wall f=0 cuts {alpha > a*beta, beta > 0} iff
        # we can find alpha, beta > 0 with alpha > a*beta and c_alpha*alpha + c_beta*beta = 0
        # => alpha = -c_beta/c_alpha * beta (need c_alpha != 0)
        if c_alpha == 0:
            # f = c_beta*beta = 0 => beta=0, which is boundary, not interior
            continue
        ratio = Fraction(-c_beta, c_alpha)  # alpha/beta on the wall
        # Need ratio > a (so alpha > a*beta) and beta > 0 requires alpha > 0
        # alpha > 0 iff ratio > 0
        if ratio > a and ratio > 0:
            relevant.append(V)

    return n_cands, len(walls), len(relevant)


def compute_chambers(a, c1_E, c1_F, c2):
    """Full chamber computation for a given case."""
    D_classes = [(1, 0), (0, 1), (1, 0), (a, 1)]

    def iv(d1, d2):
        return d1[0]*d2[1] + d1[1]*d2[0] - a*d1[1]*d2[1]

    patterns = generate_patterns_4rays()

    # Enumerate candidates
    cands = []
    for d1 in range(0, MAX_DELTA+1):
        for d2 in range(0, MAX_DELTA+1):
            for d3 in range(0, MAX_DELTA+1):
                for d4 in range(0, MAX_DELTA+1):
                    if d1+d2+d3+d4 == 0:
                        continue
                    deltas = (d1, d2, d3, d4)
                    num_A4 = -(c1_F + d2 + d4)
                    if num_A4 % 2 != 0:
                        continue
                    A4 = num_A4 // 2
                    num_A3 = -c1_E - d1 - d3 + a*(c1_F + d2)
                    if num_A3 % 2 != 0:
                        continue
                    A3 = num_A3 // 2
                    A_vals = (0, 0, A3, A4)
                    active = [i for i in range(4) if deltas[i] > 0]
                    effective = get_effective_patterns(active, patterns)
                    for pattern in effective:
                        c1e, c1f, c2v = compute_c1_c2_kool_Fa(a, A_vals, deltas, pattern)
                        if int(c1e) != c1_E or int(c1f) != c1_F or int(c2v) != c2:
                            continue
                        cands.append({'A': A_vals, 'deltas': deltas, 'pattern': pattern})

    # Extract walls
    walls = set()
    for cd in cands:
        deltas = cd['deltas']
        pattern = cd['pattern']
        if pattern == 'all_distinct':
            active = [i for i in range(4) if deltas[i] > 0]
            groups = [frozenset([i]) for i in active]
        elif pattern == 'all_equal':
            active = [i for i in range(4) if deltas[i] > 0]
            groups = [frozenset(active)]
        else:
            groups = list(pattern)

        tot_E = sum(deltas[i]*D_classes[i][0] for i in range(4))
        tot_F = sum(deltas[i]*D_classes[i][1] for i in range(4))
        for g in groups:
            gE = sum(deltas[i]*D_classes[i][0] for i in g)
            gF = sum(deltas[i]*D_classes[i][1] for i in g)
            Vg = (tot_E - 2*gE, tot_F - 2*gF)
            if Vg == (0, 0):
                continue
            g_val = gcd(abs(Vg[0]), abs(Vg[1]))
            if g_val > 1:
                Vg = (Vg[0]//g_val, Vg[1]//g_val)
            neg = (-Vg[0], -Vg[1])
            walls.add(min(Vg, neg))

    # Filter relevant
    relevant = []
    for V in walls:
        c_alpha = V[1]
        c_beta = V[0] - a*V[1]
        if c_alpha == 0:
            continue
        ratio = Fraction(-c_beta, c_alpha)
        if ratio > a and ratio > 0:
            relevant.append(V)

    # For each chamber, pick H and count stable bundles
    # Critical ratios: alpha/beta values where walls are
    ratios = sorted(set(Fraction(-(V[0]-a*V[1]), V[1]) for V in relevant if V[1] != 0))

    # Sample one H per interval
    chamber_Hs = []
    if not ratios:
        # Single chamber, pick H = (a+1, 1)
        chamber_Hs.append((a+1, 1))
    else:
        # Before first
        r0 = ratios[0]
        # Need alpha/beta > a and alpha/beta < r0
        mid = (Fraction(a) + r0) / 2
        chamber_Hs.append((int(mid.numerator), int(mid.denominator)))
        # Between consecutive
        for i in range(len(ratios)-1):
            mid = (ratios[i] + ratios[i+1]) / 2
            chamber_Hs.append((int(mid.numerator), int(mid.denominator)))
        # After last
        rn = ratios[-1]
        H = (int(rn) + 1, 1)
        chamber_Hs.append(H)

    # Ensure all H are ample with c1·H odd
    valid_chambers = []
    for H in chamber_Hs:
        alpha, beta = H
        if beta <= 0 or alpha - a*beta <= 0:
            continue
        # c1·H = c1_E*beta + c1_F*(alpha - a*beta)
        c1H = c1_E*beta + c1_F*(alpha - a*beta)
        if c1H % 2 == 0:
            # Try to nudge
            alpha = alpha*2 + 1
            beta = beta*2 + 1
            if beta <= 0 or alpha - a*beta <= 0:
                continue
            c1H = c1_E*beta + c1_F*(alpha - a*beta)
            if c1H % 2 == 0:
                continue
            H = (alpha, beta)

        # Count stable
        h_weights = [beta, alpha - a*beta, beta, alpha]  # H.D1, H.D2, H.D3, H.D4
        stable = []
        for cd in cands:
            if is_stable_kool(cd['deltas'], cd['pattern'], h_weights):
                stable.append(cd)
        valid_chambers.append({'H': H, 'n_stable': len(stable), 'c1H': c1H})

    n_nonempty = sum(1 for ch in valid_chambers if ch['n_stable'] > 0)
    return {
        'n_cands': len(cands),
        'n_walls': len(walls),
        'n_relevant': len(relevant),
        'ratios': [str(r) for r in ratios],
        'chambers': valid_chambers,
        'n_nonempty': n_nonempty,
    }


# =========================================================================
#  Main
# =========================================================================

print("Buscando moduli dim=3 sobre F_a con >=3 cámaras no vacías...")
print("="*70)
print()

cases = find_cases()
print(f"{len(cases)} casos (a, c1_E, c1_F, c2) con dim=3 y c1·H impar posible")
print()

# Quick filter: count relevant walls
print(f"{'a':>2} {'c1_E':>4} {'c1_F':>4} {'c2':>3} {'c1^2':>4} {'#cand':>6} "
      f"{'#walls':>6} {'#rel':>5}")
print("-"*50)

interesting = []
for (a_val, c1_E, c1_F, c2, c1_sq) in cases:
    n_cands, n_walls, n_rel = count_walls_fast(a_val, c1_E, c1_F, c2)
    if n_rel >= 3:
        print(f"{a_val:>2} {c1_E:>4} {c1_F:>4} {c2:>3} {c1_sq:>4} {n_cands:>6} "
              f"{n_walls:>6} {n_rel:>5}  <-- interesante")
        interesting.append((a_val, c1_E, c1_F, c2, c1_sq, n_rel))

print()
print(f"{len(interesting)} casos con >= 3 paredes relevantes")
print()

# Full analysis of interesting cases - look for >=3 non-empty chambers
for (a_val, c1_E, c1_F, c2, c1_sq, n_rel) in interesting[:15]:
    res = compute_chambers(a_val, c1_E, c1_F, c2)
    if res['n_nonempty'] >= 3:
        print("="*70)
        print(f"  *** ENCONTRADO: F_{a_val}, c1 = {c1_E}E + {c1_F}F, "
              f"c1^2 = {c1_sq}, c2 = {c2}")
        print(f"  *** {res['n_nonempty']} cámaras no vacías!")
        print("="*70)
        print(f"  {res['n_cands']} candidatos, {res['n_relevant']} paredes relevantes")
        print(f"  Ratios: {res['ratios']}")
        for ch in res['chambers']:
            print(f"    H={ch['H']}, c1·H={ch['c1H']}, #estables={ch['n_stable']}")
        print()
    else:
        print(f"  F_{a_val} c1={c1_E}E+{c1_F}F c2={c2}: "
              f"{res['n_relevant']} paredes, {res['n_nonempty']} no vacías (skip)")

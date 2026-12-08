"""
kool_reduced.py — Corolario 2.4.6, metodo reducido:

Paso 1: De (2) xi^2 = disc + 4(k-p) y xi^2 < 0:
   0 <= k-p < -disc/4.  Sea m = k-p.  Posibles m: 0, 1, ..., floor((-disc-1)/4).
   Para cada m:  xi^2 = disc + 4m  (valor fijo negativo).

Paso 2: De (1) xi^2 + xi.K + 2 + 2p = 0, con xi^2 conocido:
   xi.K = -(xi^2 + 2 + 2p)
   
   Ahora xi.K es LINEAL en los coeficientes a_i:
     xi.K = sum_i a_i (K.D_i) = sum_i a_i L_i
   
   Asi que:  sum_i a_i L_i = -(xi^2 + 2 + 2p)   ... ecuacion lineal (*)
   
   Si L_3 = K.D_3 != 0, podemos despejar a_3:
     a_3 = [-(xi^2 + 2 + 2p) - sum_{i>=4} a_i L_i] / L_3

Paso 3: Reemplazar en xi^2 = a^T Q a:
   xi^2 = (a_3 D_3 + sum_{i>=4} a_i D_i)^2
   
   Con a_3 = (c - sum_{i>=4} a_i L_i) / L_3  donde c = -(xi^2 + 2 + 2p),
   sustituimos en xi^2 = val_fijo para obtener una cuadratica en (a_4,...,a_N).

   Esa cuadratica, una vez simplificada, tiene una forma cuadratica asociada
   que queremos exhibir.

Implementacion general.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
import numpy as np
from fractions import Fraction
from itertools import product as iterproduct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                'calculo_numeros_de_betti'))
from betti_general import build_fan_from_rays


def kool_reduced(rays, c1, c2, max_p=6, verbose=True):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e, k = len(rays), len(fan.pic_basis)
    
    def iv(a, b):
        return sum(a[i] * b[j] * int_matrix[i][j]
                   for i in range(k) for j in range(k))
    
    K = [0] * k
    for i in range(e):
        for j in range(k):
            K[j] -= D_in_basis[i][j]
    
    c1sq = iv(c1, c1)
    disc = c1sq - 4 * c2
    si = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
    
    # Q[i][j] = int_matrix[i][j], indices 0..k-1 corresponden a D_3,...,D_e
    Q = [[Fraction(int_matrix[i][j]) for j in range(k)] for i in range(k)]
    # L[i] = K . e_i (base canonica de Pic)
    L = [iv(K, [1 if j == i else 0 for j in range(k)]) for i in range(k)]
    
    if verbose:
        print(f"Superficie: {e} rayos, Pic rank {k}")
        print(f"Rayos: {rays}")
        print(f"Autointersecciones: {si}")
        print(f"K_X = {K}")
        print(f"c1 = {c1},  c1^2 = {c1sq},  c2 = {c2}")
        print(f"disc = {disc},  dim M = {4*c2 - c1sq - 3}")
        print()
        print(f"Q = {[[int(Q[i][j]) for j in range(k)] for i in range(k)]}")
        print(f"L = (K.D3, ..., K.D{e}) = {L}")
        print()
    
    # Paso 1: valores posibles de m = k - p
    max_m = (-disc - 1) // 4  # floor((-disc-1)/4)
    possible_m = list(range(0, max_m + 1))
    
    if verbose:
        print(f"Paso 1: xi^2 < 0 y xi^2 = disc + 4m  =>  m = 0,...,{max_m}")
        print(f"  Valores posibles de xi^2: {[disc + 4*m for m in possible_m]}")
        print()
    
    # Paso 2: Para despejar a_3 necesitamos L[0] != 0 (L[0] = K.D_3)
    # Elegir el indice con L_i != 0 para despejar
    pivot = None
    for i in range(k):
        if L[i] != 0:
            pivot = i
            break
    if pivot is None:
        print("ERROR: K.D_i = 0 para todo i (K = 0?)")
        return
    
    if verbose:
        print(f"Paso 2: Despejamos a_{pivot+3} de la ecuacion lineal")
        print(f"  sum_i a_i L_i = -(xi^2 + 2 + 2p)")
        print(f"  L_{pivot+3} = {L[pivot]}")
        print()
    
    # Indices libres (los que NO son pivot)
    free = [i for i in range(k) if i != pivot]
    n_free = len(free)
    
    if verbose:
        print(f"  Variables libres: a_{[i+3 for i in free]}")
        print(f"  ({n_free} variables libres)")
        print()
    
    # Paso 3: Sustituir a_pivot en xi^2 = a^T Q a y obtener la cuadratica
    # a_pivot = (c - sum_{j in free} a_j L_j) / L_pivot
    # donde c = -(xi^2 + 2 + 2p)
    #
    # xi^2 = sum_{i,j} a_i Q_{ij} a_j
    #       = Q_{pp} a_p^2 + 2 a_p sum_{j in free} Q_{pj} a_j
    #         + sum_{i,j in free} Q_{ij} a_i a_j
    #
    # Sea a_p = (c - sum_j a_j L_j) / Lp.  Escribamos b_j = a_j (j in free).
    # Definamos S = sum_{j in free} b_j L_j,  asi a_p = (c - S) / Lp.
    # Y T = sum_{j in free} Q_{p,j} b_j.
    #
    # xi^2 = Q_pp (c-S)^2 / Lp^2  +  2(c-S)/Lp * T  +  sum_{ij free} Q_ij b_i b_j
    #
    # Multiplicando por Lp^2:
    #   xi^2 * Lp^2 = Q_pp (c-S)^2  +  2 Lp (c-S) T  +  Lp^2 * Qfree
    #
    # donde Qfree = sum_{i,j free} Q_ij b_i b_j
    #
    # Reorganizando: todo = xi^2 * Lp^2, una constante.
    # Expandamos (c-S)^2 = c^2 - 2cS + S^2,  y (c-S)T = cT - ST.
    #
    # = Q_pp(c^2 - 2cS + S^2) + 2Lp(cT - ST) + Lp^2 Qfree - xi^2 Lp^2 = 0
    #
    # Terminos cuadraticos en b: Q_pp S^2 - 2Lp S T + Lp^2 Qfree
    # Terminos lineales en b: -2c Q_pp S + 2Lp c T - 2Lp S T... wait
    # Mejor hagamoslo simbolicamente con Fraction.
    
    Lp = Fraction(L[pivot])
    
    for m in possible_m:
        xi_sq = disc + 4 * m
        
        if verbose:
            print(f"{'='*60}")
            print(f"m = {m}:  xi^2 = {xi_sq}")
            print()
        
        # Para cada p, c = -(xi_sq + 2 + 2p).
        # Pero p puede ser cualquier entero >= 0 con k = p + m >= p.
        # La cuadratica en b depende de p solo a traves de c = -(xi_sq + 2 + 2p).
        # Veamos la forma cuadratica (parte en b^2) que NO depende de p:
        
        # Forma cuadratica pura (coeficientes de b_i b_j):
        # Qred_{ij} = Lp^2 Q_{free_i, free_j} - Lp (L_{free_i} Q_{p, free_j} + L_{free_j} Q_{p, free_i}) + Q_pp L_{free_i} L_{free_j}
        #
        # Esto viene de expandir:
        #   Q_pp S^2 + Lp^2 Qfree - 2 Lp S T
        #   con S = sum b_j L_j,  T = sum b_j Q_{p,j}
        
        Qred = [[Fraction(0)] * n_free for _ in range(n_free)]
        for ii in range(n_free):
            for jj in range(n_free):
                i, j = free[ii], free[jj]
                Qred[ii][jj] = (Lp * Lp * Q[i][j]
                                - Lp * (Fraction(L[i]) * Q[pivot][j] + Fraction(L[j]) * Q[pivot][i])
                                + Q[pivot][pivot] * Fraction(L[i]) * Fraction(L[j]))
        
        # Simplificar: dividir por gcd comun si es posible
        from math import gcd
        from functools import reduce
        all_nums = [abs(int(Qred[i][j].numerator)) for i in range(n_free) for j in range(n_free)]
        all_dens = [abs(int(Qred[i][j].denominator)) for i in range(n_free) for j in range(n_free)]
        g_num = reduce(gcd, [x for x in all_nums if x > 0], 0)
        # Check all denominators are 1
        all_int = all(Qred[i][j].denominator == 1 for i in range(n_free) for j in range(n_free))
        
        Qred_int = [[int(Qred[i][j]) for j in range(n_free)] for i in range(n_free)]
        
        if verbose:
            print(f"  Forma cuadratica reducida en variables libres b = (a_{[i+3 for i in free]}):")
            print(f"  Qred = {Qred_int}")
            if n_free <= 3:
                vars_str = [f"a{i+3}" for i in free]
                terms = []
                for ii in range(n_free):
                    for jj in range(ii, n_free):
                        c_val = Qred_int[ii][jj] + (Qred_int[jj][ii] if jj != ii else 0)
                        if c_val == 0:
                            continue
                        if ii == jj:
                            c_val = Qred_int[ii][ii]
                            terms.append(f"{c_val}{vars_str[ii]}^2" if c_val != 1 else f"{vars_str[ii]}^2")
                        else:
                            terms.append(f"{c_val}{vars_str[ii]}{vars_str[jj]}")
                print(f"  = {' + '.join(terms)}".replace('+ -', '- '))
            
            # Eigenvalues
            Qred_np = np.array(Qred_int, dtype=float)
            eigs = np.linalg.eigvalsh(Qred_np)
            print(f"  Eigenvalues: {[f'{v:.4f}' for v in sorted(eigs)]}")
            pos = sum(1 for v in eigs if v > 1e-10)
            neg = sum(1 for v in eigs if v < -1e-10)
            print(f"  Signatura: ({pos}, {neg})")
            if pos == n_free and neg == 0:
                print(f"  => DEFINIDA POSITIVA => soluciones finitas para cada p")
            elif neg == n_free and pos == 0:
                print(f"  => DEFINIDA NEGATIVA")
            else:
                print(f"  => INDEFINIDA => potencialmente infinitas soluciones")
            print()
        
        # Ahora para p concretos, la ecuacion completa es:
        # Lp^2 * xi_sq = Q_pp c^2 + (-2 Q_pp S + 2 Lp T) c + [parte cuadratica]
        # Forma:  b^T Qred b  +  lineal(c) . b  +  constante(c) - Lp^2 xi_sq = 0
        # con c = -(xi_sq + 2 + 2p)
        
        # Parte lineal en b (depende de c = -(xi_sq + 2 + 2p)):
        # coeff de b_j = -2 c Q_pp L_j + 2 Lp c Q_{p,j}
        #              = 2c (Lp Q_{p,j} - Q_pp L_j)
        # Parte constante: Q_pp c^2 - Lp^2 xi_sq
        
        if verbose and n_free <= 2:
            for p in range(0, min(max_p + 1, 8)):
                c_val = -(xi_sq + 2 + 2 * p)
                # Lineal
                lin = [int(2 * c_val * (Lp * Q[pivot][free[jj]] - Q[pivot][pivot] * Fraction(L[free[jj]])))
                       for jj in range(n_free)]
                # Constante
                const = int(Q[pivot][pivot] * Fraction(c_val)**2 - Lp**2 * xi_sq)
                
                print(f"    p={p} (c={c_val}):  b^T Qred b + {lin} . b + {const} = 0")
                # Buscar soluciones
                sols = []
                for coeffs in iterproduct(range(-12, 13), repeat=n_free):
                    b = list(coeffs)
                    val = sum(Qred_int[i][j] * b[i] * b[j] for i in range(n_free) for j in range(n_free))
                    val += sum(lin[j] * b[j] for j in range(n_free))
                    val += const
                    if val != 0:
                        continue
                    # Reconstruir a_pivot
                    S = sum(b[jj] * L[free[jj]] for jj in range(n_free))
                    a_p_num = c_val - S
                    if a_p_num % L[pivot] != 0:
                        continue
                    a_p = a_p_num // L[pivot]
                    # xi^2 check
                    a_full = [0] * k
                    a_full[pivot] = a_p
                    for jj in range(n_free):
                        a_full[free[jj]] = b[jj]
                    xi2_check = iv(a_full, a_full)
                    if xi2_check != xi_sq:
                        continue
                    sols.append(a_full)
                if sols:
                    print(f"      {len(sols)} soluciones: {sols[:6]}{'...' if len(sols)>6 else ''}")
                else:
                    print(f"      0 soluciones")


if __name__ == "__main__":
    print("=" * 60)
    print("F_1,  c1 = D1 = [1,0],  c2 = 2")
    print("=" * 60)
    kool_reduced([(1, 0), (0, 1), (-1, 1), (0, -1)], [1, 0], 2, max_p=6)
    
    print("\n\n")
    print("=" * 60)
    print("S5a,  c1 = D1 = [1,1,0],  c2 = 1")
    print("=" * 60)
    kool_reduced([(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1)], [1, 1, 0], 1, max_p=4)
    
    print("\n\n")
    print("=" * 60)
    print("dP7,  c1 = [0,0,-1],  c2 = 1")
    print("=" * 60)
    kool_reduced([(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 0, -1], 1, max_p=3)

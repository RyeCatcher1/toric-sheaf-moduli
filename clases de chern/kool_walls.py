"""
kool_walls.py — Corolario 2.4.6 de Kool para superficie torica arbitraria.

Dado (X, c1, c2) con X lisa completa (rayos en orden ciclico, D1=(1,0), D2=(0,1)),
encuentra todos los xi en Pic(X) con xi^2 < 0 satisfaciendo:

  d(xi) = -k  donde:
    p = -(xi^2 + xi.K_X + 2) / 2       (entero >= 0)
    k = p + (xi^2 - disc) / 4           (entero >= p)
    disc = c1^2 - 4*c2

La forma cuadratica xi^2 tiene finitas soluciones con xi^2 < 0 (si la forma
no es definida negativa; en superficies toricas lisas completas la signatura
es (1, k-1) por el teorema del indice de Hodge, asi que el cono negativo es
acotado en cada nivel).

Uso:
  python kool_walls.py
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
from itertools import product as iterproduct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                'calculo_numeros_de_betti'))
from betti_general import build_fan_from_rays


def kool_walls(rays, c1, c2, max_coeff=12, verbose=True):
    """
    Encuentra las paredes de Kool (Cor. 2.4.6) para la superficie dada.
    
    Params:
      rays: lista de rayos en orden ciclico, rays[0]=(1,0), rays[1]=(0,1)
      c1: primera clase de Chern en base de Pic (lista de k enteros)
      c2: segunda clase de Chern (entero)
      max_coeff: cota para busqueda de coeficientes de xi
      
    Returns:
      lista de dicts con las soluciones {xi, xi_sq, xi_K, p, k, d}
    """
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e, k = len(rays), len(fan.pic_basis)
    
    def iv(a, b):
        return sum(a[i] * b[j] * int_matrix[i][j]
                   for i in range(k) for j in range(k))
    
    # Canonico K_X = -sum D_i
    K = [0] * k
    for i in range(e):
        for j in range(k):
            K[j] -= D_in_basis[i][j]
    
    c1sq = iv(c1, c1)
    disc = c1sq - 4 * c2
    dim_M = 4 * c2 - c1sq - 3
    Ksq = iv(K, K)
    
    # Matriz de la forma cuadratica Q(xi) = xi^2 en la base D3,...,De
    # Q[i][j] = D_{i+3} . D_{j+3} = int_matrix[i][j]
    Q = np.array(int_matrix, dtype=int)
    
    # Vector lineal L: xi.K = sum_j L[j] * xi_j  donde L[j] = K . D_{j+3}
    L = [iv(K, [1 if j == i else 0 for j in range(k)]) for i in range(k)]
    
    if verbose:
        print(f"Superficie: {e} rayos, Pic rank {k}")
        print(f"Rayos: {rays}")
        si = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
        print(f"Autointersecciones: {si}")
        print(f"D_i en base Pic:")
        for i in range(e):
            print(f"  D{i+1} = {D_in_basis[i]}")
        print(f"\nK_X = {K},  K^2 = {Ksq}")
        print(f"c1 = {c1},  c1^2 = {c1sq},  c2 = {c2}")
        print(f"disc = c1^2 - 4c2 = {disc}")
        print(f"dim M = {dim_M}")
        print(f"\nMatriz de interseccion Q (= forma cuadratica xi^2):")
        print(f"  Q = {Q.tolist()}")
        print(f"  (en base D3,...,D{e})")
        print(f"\nVector K.D_j (forma lineal xi.K):")
        print(f"  L = {L}")
        
        # La ECUACION CUADRATICA combinada:
        # Sustituyendo (2) en (1):  xi^2 + 2 xi.K + (disc + 4 + 4k) = 0
        # Es decir:  a^T Q a  +  2 L^T a  +  (disc + 4 + 4k) = 0
        # Matriz asociada a la forma cuadratica-afin (homogeneizando):
        # [ Q    L  ]   con la ecuacion  [a^T, 1] M [a; 1] = 0
        # [ L^T  c_k]   donde c_k = disc + 4 + 4k
        print(f"\n{'='*50}")
        print(f"ECUACION CUADRATICA COMBINADA (sust. (2) en (1)):")
        print(f"  a^T Q a  +  2 L^T a  +  (disc + 4 + 4k) = 0")
        print(f"  es decir:")
        print(f"  a^T Q a  +  2 L^T a  +  ({disc} + 4 + 4k) = 0")
        print(f"  a^T Q a  +  2 L^T a  +  ({disc + 4} + 4k) = 0")
        print()
        print(f"  Q = {Q.tolist()}")
        print(f"  L = {L}")
        print(f"  termino constante = {disc + 4} + 4k")
        print()
        # Matriz extendida (k+1) x (k+1) de la forma cuadratica afin
        # Para k=0:
        c0 = disc + 4
        M_ext = np.zeros((k+1, k+1), dtype=int)
        M_ext[:k, :k] = Q
        for j in range(k):
            M_ext[j, k] = L[j]
            M_ext[k, j] = L[j]
        M_ext[k, k] = c0
        print(f"  Matriz extendida (para k=0, i.e. d(xi)=0):")
        print(f"  M = {M_ext.tolist()}")
        print(f"  con [a^T, 1] M [a; 1] = 0")
        print(f"  (para k general: reemplazar M[{k},{k}] = {c0} + 4k)")
        print(f"{'='*50}")
        
        print(f"\nxi = sum a_j D_{{j+3}},  xi^2 = a^T Q a,  xi.K = L . a")
        print(f"\nCondiciones:")
        print(f"  xi^2 < 0")
        print(f"  p = -(xi^2 + xi.K + 2)/2 >= 0, entero")
        print(f"  k = p + (xi^2 - disc)/4 >= p >= 0, entero")
        print(f"  (xi^2 - disc) divisible por 4")
        print()
    
    # Eigenvalues de Q para estimar la region de busqueda
    eigvals = np.linalg.eigvalsh(Q.astype(float))
    if verbose:
        print(f"Eigenvalues de Q: {[f'{v:.3f}' for v in sorted(eigvals)]}")
        neg_eig = [v for v in eigvals if v < -1e-10]
        print(f"  ({len(neg_eig)} negativos => el cono xi^2<0 es acotado en "
              f"las direcciones positivas)")
        print()
    
    # Busqueda
    results = []
    for coeffs in iterproduct(range(-max_coeff, max_coeff + 1), repeat=k):
        a = list(coeffs)
        # xi^2 = a^T Q a
        xi_sq = sum(a[i] * a[j] * int_matrix[i][j]
                    for i in range(k) for j in range(k))
        if xi_sq >= 0:
            continue
        
        # xi.K = L . a
        xi_K = sum(L[j] * a[j] for j in range(k))
        
        # p = -(xi^2 + xi.K + 2) / 2
        num_p = -(xi_sq + xi_K + 2)
        if num_p < 0 or num_p % 2 != 0:
            continue
        p = num_p // 2
        
        # k = p + (xi^2 - disc) / 4
        diff = xi_sq - disc
        if diff % 4 != 0:
            continue
        k_val = p + diff // 4
        if k_val < p or k_val < 0:
            continue
        
        results.append({
            'xi': list(a), 'xi_sq': xi_sq, 'xi_K': xi_K,
            'p': p, 'k': k_val, 'd': -k_val
        })
    
    results.sort(key=lambda r: (r['k'], r['xi_sq']))
    
    if verbose:
        print(f"{len(results)} soluciones con xi^2 < 0  (|coeff| <= {max_coeff}):\n")
        print(f"{'xi':<20} {'xi^2':<6} {'xi.K':<6} {'p':<4} {'k':<4} {'d(xi)'}")
        print("-" * 52)
        for r in results:
            print(f"{str(r['xi']):<20} {r['xi_sq']:<6} {r['xi_K']:<6} "
                  f"{r['p']:<4} {r['k']:<4} {r['d']}")
        
        # Agrupado por k
        from collections import defaultdict
        by_k = defaultdict(list)
        for r in results:
            by_k[r['k']].append(r)
        print(f"\nAgrupado por k:")
        for kk in sorted(by_k):
            entries = by_k[kk]
            print(f"  k={kk} (d={-kk}): {len(entries)} paredes")
            for r in entries:
                print(f"    xi={r['xi']}  xi^2={r['xi_sq']}  p={r['p']}")
    
    return results


# ============ Ejemplos ============
if __name__ == "__main__":
    print("=" * 70)
    print("EJEMPLO 1: F_1,  c1 = D1 = [1,0],  c2 = 2")
    print("=" * 70)
    rays_F1 = [(1, 0), (0, 1), (-1, 1), (0, -1)]
    kool_walls(rays_F1, c1=[1, 0], c2=2)
    
    print("\n\n")
    print("=" * 70)
    print("EJEMPLO 2: dP7,  c1 = [0,0,-1],  c2 = 1")
    print("=" * 70)
    rays_dP7 = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    kool_walls(rays_dP7, c1=[0, 0, -1], c2=1)
    
    print("\n\n")
    print("=" * 70)
    print("EJEMPLO 3: P^2,  c1 = [1],  c2 = 2")
    print("=" * 70)
    rays_P2 = [(1, 0), (0, 1), (-1, -1)]
    kool_walls(rays_P2, c1=[1], c2=2)
    
    print("\n\n")
    print("=" * 70)
    print("EJEMPLO 4: F_0,  c1 = [1,0],  c2 = 2")
    print("=" * 70)
    rays_F0 = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    kool_walls(rays_F0, c1=[1, 0], c2=2)

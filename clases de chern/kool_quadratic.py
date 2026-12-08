"""
kool_quadratic.py — Corolario 2.4.6: ecuaciones cuadraticas por nivel p.

Logica:
  (2)  xi^2 = disc + 4(k - p)
  Como xi^2 < 0:  disc + 4(k-p) < 0  =>  k - p < -disc/4
  Y como k >= p >= 0:  k - p >= 0
  Entonces:  0 <= k - p < -disc/4
  
  Sea m = k - p >= 0.  Entonces xi^2 = disc + 4m, y necesitamos disc + 4m < 0,
  es decir m < -disc/4.  Los valores posibles de m son 0, 1, ..., floor((-disc-1)/4).

  Para cada m, la ecuacion (1) dice:
    xi^2 + xi.K + 2 + 2p = 0
  Pero xi^2 = disc + 4m (fijo), asi que:
    (disc + 4m) + xi.K + 2 + 2p = 0
    xi.K = -(disc + 4m + 2 + 2p)

  Mmm, eso no da una cuadratica en xi... La cuadratica viene de que xi^2
  TAMBIEN depende de los coeficientes de xi.  Reformulemos:

  Para cada p fijo, la ecuacion (1) es:
    xi^2 + xi.K + 2 + 2p = 0

  Esa ES la ecuacion cuadratica en los coeficientes de xi = sum a_j D_{j+3}:
    a^T Q a  +  L^T a  +  (2 + 2p) = 0

  donde Q = matriz de interseccion y L_j = K.D_{j+3}.

  Restricciones adicionales:
    xi^2 < 0  (se verifica a posteriori)
    k = p + (xi^2 - disc)/4 >= p  (automatico si xi^2 >= disc, que es
      xi^2 >= disc = c1^2 - 4c2 < 0, trivialmente cierto)
    (xi^2 - disc) divisible por 4

  Pero la cuadratica por si sola es:
    a^T Q a  +  L^T a  +  (2 + 2p) = 0

  Para ver si tiene soluciones enteras: completar cuadrado.  Si Q es
  no-singular:
    a^T Q a + L^T a + c = 0
    (a + Q^{-1}L/2)^T Q (a + Q^{-1}L/2) = L^T Q^{-1} L / 4 - c

  El lado derecho es fijo.  Si Q tiene signatura (r, s) con r >= 1 (siempre
  para superficies toricas: signatura (1, k-1) por indice de Hodge), entonces
  la cuadratica NO es definida (ni positiva ni negativa), pero la ecuacion
  define un ELIPSOIDE, HIPERBOLOIDE, etc. segun el signo del lado derecho
  y la signatura.

  Lo que SI es definida positiva es -Q (en las direcciones negativas).
  La pregunta practica: para p grande la constante 2+2p crece, y si la forma
  cuadratica es "mayoritariamente negativa" (signatura (1,k-1)), las soluciones
  con xi^2 < 0 estan en una region acotada para cada p.

Uso:
  python kool_quadratic.py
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


def analyze_quadratics(rays, c1, c2, max_p=8, max_coeff=12, verbose=True):
    """Para cada p = 0, 1, ..., max_p, escribe la ecuacion cuadratica
       a^T Q a + L^T a + (2+2p) = 0
    y busca soluciones enteras con xi^2 < 0."""
    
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
    
    Q = np.array(int_matrix, dtype=int)
    L = np.array([iv(K, [1 if j == i else 0 for j in range(k)]) for i in range(k)])
    
    si = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
    eigvals = np.linalg.eigvalsh(Q.astype(float))
    
    if verbose:
        print(f"Superficie: {e} rayos, Pic rank {k}")
        print(f"Rayos: {rays}")
        print(f"Autointersecciones: {si}")
        print(f"K_X = {K},  K^2 = {iv(K,K)}")
        print(f"c1 = {c1},  c1^2 = {c1sq},  c2 = {c2}")
        print(f"disc = c1^2 - 4c2 = {disc}")
        print(f"dim M = {4*c2 - c1sq - 3}")
        print()
        print(f"Q = {Q.tolist()}")
        print(f"L = {L.tolist()}")
        print(f"Eigenvalues de Q: {[f'{v:.4f}' for v in sorted(eigvals)]}")
        sig_pos = sum(1 for v in eigvals if v > 1e-10)
        sig_neg = sum(1 for v in eigvals if v < -1e-10)
        print(f"Signatura de Q: ({sig_pos}, {sig_neg})")
        print()
        print(f"Ecuacion (1) para cada p:")
        print(f"  a^T Q a  +  L^T a  +  (2 + 2p) = 0")
        print(f"  con xi^2 = a^T Q a < 0")
        print(f"  y (xi^2 - disc) divisible por 4")
        print()
    
    # Para cada p, la cuadratica es:
    #   a^T Q a + L^T a + c_p = 0,  con c_p = 2 + 2p
    # Completando cuadrado (si Q invertible):
    #   (a + Q^{-1}L/2)^T Q (a + Q^{-1}L/2) = L^T Q^{-1} L / 4 - c_p
    
    Q_inv = None
    if abs(np.linalg.det(Q)) > 0.5:
        Q_inv = np.linalg.inv(Q.astype(float))
        LtQinvL = float(L @ Q_inv @ L)
        center = -0.5 * Q_inv @ L
    
    all_results = {}
    
    for p in range(0, max_p + 1):
        c_p = 2 + 2 * p
        
        if verbose:
            print(f"{'='*60}")
            print(f"p = {p}:   a^T Q a  +  L^T a  +  {c_p} = 0")
            if Q_inv is not None:
                rhs = LtQinvL / 4.0 - c_p
                print(f"  Completando cuadrado: (a - center)^T Q (a - center) = {rhs:.4f}")
                print(f"  centro = {[f'{x:.3f}' for x in center]}")
                print(f"  RHS = {rhs:.4f}")
                if rhs < 0 and sig_pos == 0:
                    print(f"  => Q neg. definida y RHS < 0: NO HAY SOLUCIONES")
                elif rhs < 0 and sig_neg == 0:
                    print(f"  => Q pos. definida y RHS < 0: NO HAY SOLUCIONES")
        
        # Buscar soluciones enteras
        sols = []
        for coeffs in iterproduct(range(-max_coeff, max_coeff + 1), repeat=k):
            a = np.array(coeffs, dtype=int)
            xi_sq = int(a @ Q @ a)
            xi_K = int(L @ a)
            
            # Ecuacion (1): xi^2 + xi.K + 2 + 2p = 0
            if xi_sq + xi_K + c_p != 0:
                continue
            # xi^2 < 0
            if xi_sq >= 0:
                continue
            # (xi^2 - disc) % 4 == 0
            if (xi_sq - disc) % 4 != 0:
                continue
            
            k_val = p + (xi_sq - disc) // 4
            if k_val < p:
                continue
            
            sols.append({
                'xi': list(coeffs), 'xi_sq': xi_sq, 'xi_K': xi_K,
                'p': p, 'k': k_val
            })
        
        all_results[p] = sols
        
        if verbose:
            if sols:
                print(f"  {len(sols)} soluciones:")
                for s in sols:
                    print(f"    xi={s['xi']}  xi^2={s['xi_sq']}  xi.K={s['xi_K']}  "
                          f"k={s['k']}  d(xi)={-s['k']}")
            else:
                print(f"  0 soluciones")
            print()
    
    return all_results


if __name__ == "__main__":
    print("=" * 60)
    print("EJEMPLO 1: F_1,  c1 = [1,0],  c2 = 2")
    print("=" * 60)
    analyze_quadratics(
        rays=[(1, 0), (0, 1), (-1, 1), (0, -1)],
        c1=[1, 0], c2=2, max_p=8)
    
    print("\n\n")
    print("=" * 60)
    print("EJEMPLO 2: dP7,  c1 = [0,0,-1],  c2 = 1")
    print("=" * 60)
    analyze_quadratics(
        rays=[(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
        c1=[0, 0, -1], c2=1, max_p=5)
    
    print("\n\n")
    print("=" * 60)
    print("EJEMPLO 3: F_0,  c1 = [1,0],  c2 = 2")
    print("=" * 60)
    analyze_quadratics(
        rays=[(1, 0), (0, 1), (-1, 0), (0, -1)],
        c1=[1, 0], c2=2, max_p=8)

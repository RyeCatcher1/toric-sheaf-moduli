"""s*(S) = max over nef H with -K.H = 1 of min over toric rulings f of H.(K+f).
s* < 0  <=>  every ample H satisfies Walter's condition for some ruling
(H.(K+f) = width_f(P_H) - perimeter(P_H) in lattice lengths)."""
import sys
import numpy as np
from scipy.optimize import linprog
from rigid_walls import Surface, enumerate_surfaces

def margin(S):
    n, k = S.n, S.k
    M = np.zeros((n, k))
    for i in range(2, n):
        M[0, i-2] = -S.rays[i][0]; M[1, i-2] = -S.rays[i][1]; M[i, i-2] = 1
    Kf = np.array([(S.K + f) for _, f in S.fibrations], float)
    # vars (ell_tail, s): max s ; Kf ell >= s ; M ell >= 0 ; sum(M ell) = 1
    A_ub = np.vstack([np.hstack([-Kf, np.ones((len(Kf), 1))]),
                      np.hstack([-M, np.zeros((n, 1))])])
    b_ub = np.zeros(A_ub.shape[0])
    A_eq = np.hstack([M.sum(axis=0)[None, :], [[0]]])
    r = linprog(np.r_[np.zeros(k), -1], A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1],
                bounds=[(None, None)] * (k + 1), method="highs")
    assert r.status == 0
    return r.x[-1], M @ r.x[:k]

if __name__ == "__main__":
    B = int(sys.argv[1]); nmax = int(sys.argv[2])
    by = enumerate_surfaces(nmax, B)
    for n in sorted(by):
        best = (-9, None, None)
        for s in by[n]:
            S = Surface(s)
            m, ell = margin(S)
            if m > best[0]:
                best = (m, S.label(), np.round(ell / ell[ell > 1e-12].min(), 3))
        print(f"B={B} n={n:2d} #={len(by[n]):5d}  max s* = {best[0]:+.4f}  at {best[1]}  ell={best[2]}")
        sys.stdout.flush()

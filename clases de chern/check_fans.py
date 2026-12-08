"""check_fans.py — valida que los abanicos candidatos sean lisos y completos."""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                'calculo_numeros_de_betti'))
from betti_general import build_fan_from_rays

CANDS = {
    'dP7': [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],
    'S5a': [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)],
    'S5b': [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1)],
    'S5c': [(1, 0), (0, 1), (-1, 2), (-1, 1), (0, -1)],
    'S5d': [(1, 0), (0, 1), (-1, 1), (-2, 1), (-1, 0), (-1, -1)],
}

for nm, rays in CANDS.items():
    e = len(rays)
    dets = [rays[i][0]*rays[(i+1) % e][1] - rays[i][1]*rays[(i+1) % e][0]
            for i in range(e)]
    ok = all(d == 1 for d in dets)
    print(f"{nm}: e={e} dets={dets} {'OK' if ok else 'INVALIDO'}", end='')
    if ok:
        try:
            fan, D, M = build_fan_from_rays(rays)
            k = len(fan.pic_basis)
            def iv(a, b):
                return sum(a[i]*b[j]*M[i][j] for i in range(k) for j in range(k))
            si = [iv(D[i], D[i]) for i in range(e)]
            print(f"  Pic rank {k}  si={si}")
        except AssertionError as ex:
            print(f"  build fallo: {ex}")
    else:
        print()

"""
verify_F2_fan.py — Verificacion a mano del abanico del modulo para
  rayos=(1,0),(0,1),(-1,1),(-1,0),(-1,-1)   c1=[-1,0,1]   c2=1   H=[1,3,6]
Antes dije que era artefacto; hay que comprobarlo paso a paso.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io
from math import atan2

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from moduli_viewer_general import precompute_all_loci

RAYS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)]
C1, C2, H, MD = [-1, 0, 1], 1, [1, 3, 6], 3

told = sys.stdout
sys.stdout = io.StringIO()
layers, betti, _, total = precompute_all_loci(RAYS, H, C1, C2, max_delta=MD)
sys.stdout = told
loci = [en for L in layers for en in L['entries']]

print("pesos de Ext^1 por punto fijo:")
allw = []
for i, en in enumerate(loci):
    ws = []
    for w, c in sorted((en['ext1_weights'] or {}).items()):
        if c > 0:
            ws.extend([tuple(w)] * c)
    allw.append(ws)
    print(f"  P{i+1}: {ws}   n_i={en['n_i']}")
print()

print("dualizacion (rayos = columnas de W^-1) con verificacion <w_i,n_j>=delta_ij:")
cones = []
for i, ws in enumerate(allw):
    (a, b), (c, d) = ws[0], ws[1]
    det = a * d - b * c
    n1 = (d // det, (-c) // det)
    n2 = ((-b) // det, a // det)
    chk = (a*n1[0]+b*n1[1], a*n2[0]+b*n2[1], c*n1[0]+d*n1[1], c*n2[0]+d*n2[1])
    print(f"  P{i+1}: W=[[{a},{b}],[{c},{d}]] det={det} -> n1={n1} n2={n2}  "
          f"<w,n>={chk} {'OK' if chk==(1,0,0,1) else '*** FALLA'}")
    cones.append((n1, n2))
print()

rays_m = sorted({r for cn in cones for r in cn}, key=lambda v: atan2(v[1], v[0]))
n = len(rays_m)
print(f"rayos del modulo ordenados por angulo: {rays_m}")
import math
for r in rays_m:
    print(f"   {r}  angulo = {math.degrees(atan2(r[1], r[0])) % 360:.1f} grados")
print()

print("pares consecutivos (ciclicos) y sus determinantes:")
allok = True
for i in range(n):
    p, q = rays_m[i], rays_m[(i + 1) % n]
    dd = p[0]*q[1] - p[1]*q[0]
    ok = abs(dd) == 1
    allok &= ok
    print(f"   {p},{q}: det={dd}  {'OK' if ok else '*** NO'}")
print(f"abanico completo y liso: {'SI' if allok else 'NO'}")
print()

print("los conos reconstruidos coinciden con los pares consecutivos?")
cs = {frozenset(c) for c in cones}
ad = {frozenset((rays_m[i], rays_m[(i+1) % n])) for i in range(n)}
print(f"   conos    = {sorted(tuple(sorted(x)) for x in cs)}")
print(f"   adyacentes = {sorted(tuple(sorted(x)) for x in ad)}")
print(f"   coinciden: {cs == ad}")
print()

print("autointersecciones  n_(i-1) + n_(i+1) = -a_i n_i :")
si = []
for i in range(n):
    pr, cu, nx = rays_m[(i-1) % n], rays_m[i], rays_m[(i+1) % n]
    sx, sy = pr[0]+nx[0], pr[1]+nx[1]
    a = -sx // cu[0] if cu[0] != 0 else -sy // cu[1]
    consistent = (sx == -a*cu[0] and sy == -a*cu[1])
    si.append(a)
    print(f"   D_{i}: {pr} + {nx} = ({sx},{sy}) = {-a}*{cu}  -> D^2 = {a}"
          f"   {'OK' if consistent else '*** INCONSISTENTE'}")
print()
print(f"si = {si}")
neg = [s for s in si if s < 0]
if n == 4 and len(neg) == 1:
    print(f"==> una sola curva negativa ({neg[0]}) => F_{-neg[0]}")
elif n == 4 and all(s == 0 for s in si):
    print("==> F_0")
else:
    print(f"==> {n} rayos, si={si}")

print()
print("comparacion con el abanico estandar de F_2: (1,0),(0,1),(-1,2),(0,-1)")
std = [(1, 0), (0, 1), (-1, 2), (0, -1)]
ssi = []
for i in range(4):
    pr, cu, nx = std[(i-1) % 4], std[i], std[(i+1) % 4]
    sx, sy = pr[0]+nx[0], pr[1]+nx[1]
    a = -sx // cu[0] if cu[0] != 0 else -sy // cu[1]
    ssi.append(a)
print(f"  si(F_2 estandar) = {ssi}")
print(f"  multiconjuntos iguales: {sorted(si) == sorted(ssi)}")

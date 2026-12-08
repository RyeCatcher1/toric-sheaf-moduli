"""
reproduce_F2_neg_e5.py — Reproduccion completa y autocontenida del caso que
da modulo F_2, con TODOS los datos explicitos y verificaciones independientes.

CASO
  base:  neg_e5,  e=5 rayos,  autointersecciones [1,-1,-1,-2,0]
  c1 = [-1,0,1]  (base de Pic {D3,D4,D5}),  c2 = 1,  H = [1,3,6],  max_delta=3
  resultado esperado: P_t = 1 + 2t^2 + t^4, modulo = F_2

Este script NO depende de hunt_Fa_v2: los rayos estan escritos a mano.
Verifica en orden:
  1. el abanico es liso, completo, orientado, con rays[0]=(1,0), rays[1]=(0,1)
  2. int_matrix de build_fan_from_rays coincide con la geometria (D_i^2)
  3. H es amplio y c1.H impar; dim = 2
  4. los puntos fijos, con Kool (A, Delta, patron) y pesos de Ext^1
  5. reconstruccion del abanico del modulo y sus autointersecciones -> F_2
  6. convergencia: P_t palindromico, y que con max_delta menor NO converge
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

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

# ---------------- datos del caso ----------------
# La superficie sale de P2 por blowups en conos i>=1 con la estrategia 'neg'
# (maximizar la negatividad). Rayos explicitos:
RAYS = [(1, 0), (0, 1), (-1, 1), (-2, 1), (-1, 0)]
C1 = [-1, 0, 1]
C2 = 1
HS = [[1, 3, 6], [5, 6, 12]]
MAXD = 3

print("=" * 88)
print("REPRODUCCION: modulo = F_2")
print("=" * 88)
print(f"  rayos = {RAYS}")
print(f"  c1 = {C1}   c2 = {C2}   H candidatos = {HS}   max_delta = {MAXD}")
print()


# ---------------- 1) abanico ----------------
def selfints(rays):
    n = len(rays)
    out = []
    for i in range(n):
        pr, cu, nx = rays[(i - 1) % n], rays[i], rays[(i + 1) % n]
        sx, sy = pr[0] + nx[0], pr[1] + nx[1]
        if cu[0] != 0:
            if sx % cu[0]:
                return None
            a = -sx // cu[0]
            if sy != -a * cu[1]:
                return None
        else:
            if sy % cu[1]:
                return None
            a = -sy // cu[1]
            if sx != -a * cu[0]:
                return None
        out.append(a)
    return out


e = len(RAYS)
print("1) ABANICO DE LA BASE")
dets = [RAYS[i][0] * RAYS[(i + 1) % e][1] - RAYS[i][1] * RAYS[(i + 1) % e][0]
        for i in range(e)]
print(f"   det de rayos consecutivos = {dets}   "
      f"{'OK (liso, orientado)' if all(d == 1 for d in dets) else '*** FALLA'}")
print(f"   rays[0] = {RAYS[0]}, rays[1] = {RAYS[1]}   "
      f"{'OK (requisito de build_fan_from_rays)' if RAYS[0]==(1,0) and RAYS[1]==(0,1) else '*** FALLA'}")
geo = selfints(RAYS)
print(f"   D_i^2 geometrico (de n_(i-1)+n_(i+1) = -a_i n_i) = {geo}")
print()

# ---------------- 2) matriz de interseccion ----------------
fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
k = len(fan.pic_basis)


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


alg = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
print("2) MATRIZ DE INTERSECCION")
print(f"   base de Pic: {fan.pic_basis}  (rango {k})")
print(f"   int_matrix = {int_matrix}")
print(f"   D_in_basis = {D_in_basis}")
print(f"   D_i^2 algebraico = {alg}")
print(f"   coincide con geometrico: {'SI' if alg == geo else '*** NO, int_matrix corrupta'}")
relok = True
for c in (0, 1):
    tot = [sum(RAYS[i][c] * D_in_basis[i][j] for i in range(e)) for j in range(k)]
    if any(t != 0 for t in tot):
        relok = False
print(f"   relaciones lineales sum_i n_i[c] D_i = 0: {'OK' if relok else '*** FALLAN'}")
print()

# ---------------- 3) invariantes ----------------
print("3) INVARIANTES")
c1sq = iv(C1, C1)
print(f"   c1 = {C1},  c1^2 = {c1sq}")
print(f"   dim = 4*c2 - c1^2 - 3 = {4*C2 - c1sq - 3}   "
      f"{'OK' if 4*C2 - c1sq - 3 == 2 else '*** no es 2'}")
for H in HS:
    hd = [iv(H, D_in_basis[i]) for i in range(e)]
    print(f"   H = {H}:  H^2 = {iv(H,H)},  H.D_i = {hd},  "
          f"amplio = {all(x > 0 for x in hd)},  c1.H = {iv(C1,H)} "
          f"({'impar OK' if iv(C1,H) % 2 else '*** PAR'})")
print()


# ---------------- utilidades para 4 y 5 ----------------
def weights_of(ext1):
    ws = []
    for w, c in sorted((ext1 or {}).items()):
        if c > 0:
            ws.extend([tuple(w)] * c)
    return ws


def dual_rays(w1, w2):
    a, b = w1
    c, d = w2
    det = a * d - b * c
    if det not in (1, -1):
        return None, det
    return ((d // det, (-c) // det), ((-b) // det, a // det)), det


def fmt_pt(b):
    if not b:
        return "0"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


def is_pal(b):
    if not b:
        return True
    ks = sorted(b); mx = ks[-1]
    return all(b.get(d, 0) == b.get(mx - d, 0) for d in ks)


def run(H, md):
    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        return precompute_all_loci(RAYS, H, C1, C2, max_delta=md)
    finally:
        sys.stdout = told


# ---------------- 4) puntos fijos ----------------
H = HS[0]
print("=" * 88)
print(f"4) PUNTOS FIJOS  (H = {H}, max_delta = {MAXD})")
print("=" * 88)
layers, betti, expdim, total = run(H, MAXD)
loci = [en for L in layers for en in L['entries']]
print(f"   P_t = {fmt_pt(betti)}   palindromico = {is_pal(betti)}   "
      f"chi = {sum(betti.values())}   {total} loci")
print()
for i, en in enumerate(loci):
    ws = weights_of(en['ext1_weights'])
    print(f"   P{i+1}:  A = {tuple(en['A'])}   Delta = {tuple(en['deltas'])}")
    print(f"        patron = {en['pattern']}")
    print(f"        pesos Ext^1 = {ws}")
    print(f"        n_i = {en['n_i']}  n+ = {en['n_plus']}  n- = {en['n_minus']}"
          f"  n0 = {en['n_zero']}   -> aporta t^{2*en['n_i']}")
print()

# ---------------- 5) reconstruccion ----------------
print("=" * 88)
print("5) RECONSTRUCCION DEL ABANICO DEL MODULO")
print("   (pesos = generadores de sigma^dual  =>  rayos = columnas de W^-1)")
print("=" * 88)
cones = []
for i, en in enumerate(loci):
    ws = weights_of(en['ext1_weights'])
    rr, det = dual_rays(ws[0], ws[1])
    chk = None
    if rr:
        n1, n2 = rr
        chk = (ws[0][0]*n1[0]+ws[0][1]*n1[1], ws[0][0]*n2[0]+ws[0][1]*n2[1],
               ws[1][0]*n1[0]+ws[1][1]*n1[1], ws[1][0]*n2[0]+ws[1][1]*n2[1])
        cones.append(rr)
    print(f"   P{i+1}: pesos {ws[0]}, {ws[1]}   det = {det}")
    if rr:
        print(f"        cono = {rr[0]}, {rr[1]}   "
              f"base dual <w_i,n_j> = {chk} {'OK' if chk == (1,0,0,1) else '*** FALLA'}")
print()
rays_m = sorted({r for c in cones for r in c}, key=lambda v: atan2(v[1], v[0]))
print(f"   rayos del modulo = {rays_m}  ({len(rays_m)} rayos, {len(loci)} puntos fijos)")
n = len(rays_m)
sm = all(abs(rays_m[i][0]*rays_m[(i+1) % n][1]
             - rays_m[i][1]*rays_m[(i+1) % n][0]) == 1 for i in range(n))
print(f"   abanico completo y liso: {'SI' if sm else 'NO'}")
si_m = selfints(rays_m)
print(f"   autointersecciones del modulo = {si_m}")
if si_m:
    neg = [s for s in si_m if s < 0]
    if n == 4 and len(neg) == 1:
        print(f"   ===> UNA sola curva negativa, de autointerseccion {neg[0]}")
        print(f"   ===> EL MODULO ES F_{-neg[0]}")
    elif n == 4 and all(s == 0 for s in si_m):
        print("   ===> EL MODULO ES F_0")
    else:
        print(f"   ===> {n} rayos, si={si_m}")
print()

# ---------------- 6) convergencia ----------------
print("=" * 88)
print("6) CONVERGENCIA en max_delta")
print("   (si P_t no es palindromico o falta b_0, la busqueda NO convergio)")
print("=" * 88)
for md in (1, 2, 3, 4):
    try:
        L_, b_, _, tot_ = run(H, md)
    except Exception as ex:
        print(f"   max_delta={md}: ERROR {ex}")
        continue
    lo = [en for L in L_ for en in L['entries']]
    nis = sorted(en['n_i'] for en in lo)
    ok = is_pal(b_) and b_ and 0 in b_
    print(f"   max_delta={md}: {tot_} loci, n_i={nis}, P_t = {fmt_pt(b_)}, "
          f"{'CONVERGIO' if ok else 'no convergio'}")
print()

# ---------------- 7) la otra polarizacion ----------------
print("=" * 88)
print("7) VERIFICACION con la otra polarizacion y con -c1")
print("=" * 88)
for Halt in HS:
    L_, b_, _, tot_ = run(Halt, MAXD)
    lo = [en for L in L_ for en in L['entries']]
    cs = []
    for en in lo:
        ws = weights_of(en['ext1_weights'])
        rr, _ = dual_rays(ws[0], ws[1])
        if rr:
            cs.append(rr)
    rm = sorted({r for c in cs for r in c}, key=lambda v: atan2(v[1], v[0]))
    sm2 = selfints(rm) if len(rm) >= 3 else None
    ident = "?"
    if sm2 and len(rm) == 4:
        ng = [s for s in sm2 if s < 0]
        ident = f"F_{-ng[0]}" if len(ng) == 1 else ("F_0" if all(s == 0 for s in sm2) else str(sm2))
    print(f"   H={Halt}: P_t = {fmt_pt(b_)}, rayos={rm}, si={sm2} -> {ident}")

C1neg = [-c for c in C1]
print(f"   con c1 = {C1neg}:")
for Halt in HS:
    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        L_, b_, _, tot_ = precompute_all_loci(RAYS, Halt, C1neg, C2, max_delta=MAXD)
    except Exception as ex:
        sys.stdout = told
        print(f"     H={Halt}: ERROR {ex}")
        continue
    finally:
        sys.stdout = told
    lo = [en for L in L_ for en in L['entries']]
    cs = []
    for en in lo:
        ws = weights_of(en['ext1_weights'])
        rr, _ = dual_rays(ws[0], ws[1])
        if rr:
            cs.append(rr)
    rm = sorted({r for c in cs for r in c}, key=lambda v: atan2(v[1], v[0]))
    sm2 = selfints(rm) if len(rm) >= 3 else None
    ident = "?"
    if sm2 and len(rm) == 4:
        ng = [s for s in sm2 if s < 0]
        ident = f"F_{-ng[0]}" if len(ng) == 1 else ("F_0" if all(s == 0 for s in sm2) else str(sm2))
    print(f"     H={Halt}: P_t = {fmt_pt(b_)}, si={sm2} -> {ident}")

print()
print("=" * 88)
print("COMANDO EQUIVALENTE (calculo de Betti solo):")
print(f'  python betti_general.py --rays "{",".join(str(r) for r in RAYS)}" '
      f'--H "{",".join(map(str,HS[0]))}" --c1="{",".join(map(str,C1))}" '
      f'--c2 {C2} --max-delta {MAXD}')
print("=" * 88)

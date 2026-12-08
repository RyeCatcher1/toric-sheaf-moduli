"""
diag_missing_b0.py — Por que sale P_t = 2t^2 + t^4 (sin termino constante)?

Caso: neg_e6, c1 = [-1,-1,0,1], c2 = 1, dim 2, 3 loci, no palindromico.
b_0 = 0 significa que NINGUN locus tiene n_i = 0, o sea falta la celda densa.

Hipotesis a distinguir:
  (H1) max_delta demasiado chico: falta un fibrado estable con Delta grande,
       justamente el de n_i = 0.
  (H2) la convencion de signo de los pesos (lex con t2 dominante) no es
       generica para esta superficie: algun peso cae en el "borde" y se
       clasifica mal, corriendo los n_i.
  (H3) c1.H par disfrazado / semiestables estrictos.

Test: recalcular con max_delta creciente y ver si aparece el locus de n_i=0,
y listar los pesos de Ext^1 de cada locus para inspeccionar la clasificacion.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io
from math import gcd, atan2

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci
import hunt_Fa_v2 as H2

# reconstruir la superficie neg_e6
surfs = {d['tag']: d for d in H2.gen_surfaces()}
tag = 'neg_e6'
if tag not in surfs:
    print(f"no encontre {tag}; disponibles: {sorted(surfs)}")
    raise SystemExit
d = surfs[tag]
rays = d['rays']
e = len(rays)
fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
k = len(fan.pic_basis)


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


print(f"superficie {tag}: e={e}, rayos={rays}")
print(f"  autointersecciones = {d['si']}")
print(f"  int_matrix = {int_matrix}")
print(f"  D_in_basis = {D_in_basis}")
print()

c1 = [-1, -1, 0, 1]
c2 = 1
print(f"c1 = {c1},  c1^2 = {iv(c1,c1)},  dim = {4*c2 - iv(c1,c1) - 3}")

# H amplio con c1.H impar
H0 = d['a']
Hpic = H2.a_to_pic(H0, D_in_basis, k)
Hs = H2.amples_with_odd(c1, Hpic, D_in_basis, iv, k, e, 3)
print(f"  H0 (de la construccion) = {Hpic}, H.D_i = {[iv(Hpic, D_in_basis[i]) for i in range(e)]}")
print(f"  H amplios con c1.H impar: {Hs}")
print()

if not Hs:
    print("sin H con c1.H impar")
    raise SystemExit
H = Hs[0]
print(f"usando H = {H},  c1.H = {iv(c1,H)},  H.D_i = {[iv(H, D_in_basis[i]) for i in range(e)]}")
print()

print("=" * 84)
print("TEST H1: variar max_delta")
print("=" * 84)
for md in (1, 2, 3, 4, 5):
    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        layers, betti, expdim, total = precompute_all_loci(rays, H, c1, c2, max_delta=md)
    except Exception as ex:
        sys.stdout = told
        print(f"  max_delta={md}: ERROR {ex}")
        continue
    finally:
        sys.stdout = told
    loci = [en for L in layers for en in L['entries']]
    nis = sorted(en['n_i'] for en in loci)
    ks = sorted(betti)
    pt = " + ".join(str(betti[x]) if x == 0 else (f"t^{x}" if betti[x] == 1 else f"{betti[x]}t^{x}")
                    for x in ks)
    mx = ks[-1] if ks else -1
    pal = all(betti.get(x, 0) == betti.get(mx - x, 0) for x in ks)
    print(f"  max_delta={md}: {total} loci, n_i={nis}, P_t = {pt}, pal={pal}")

print()
print("=" * 84)
print("TEST H2: pesos de Ext^1 de cada locus (max_delta=3)")
print("=" * 84)
told = sys.stdout
sys.stdout = io.StringIO()
layers, betti, expdim, total = precompute_all_loci(rays, H, c1, c2, max_delta=3)
sys.stdout = told
loci = [en for L in layers for en in L['entries']]
for i, en in enumerate(loci):
    ws = []
    for w, c in sorted((en['ext1_weights'] or {}).items()):
        if c > 0:
            ws.extend([tuple(w)] * c)
    print(f"  locus {i+1}: A={tuple(en['A'])} D={tuple(en['deltas'])}")
    print(f"     patron={en['pattern']}")
    print(f"     pesos = {ws}")
    print(f"     n_i={en['n_i']} n+={en['n_plus']} n-={en['n_minus']} n0={en['n_zero']}")
    # clasificacion manual con lex (e2 domina, e1 desempata)
    manual_pos = sum(1 for (a, b) in ws if (b > 0 or (b == 0 and a > 0)))
    manual_neg = sum(1 for (a, b) in ws if (b < 0 or (b == 0 and a < 0)))
    manual_zero = sum(1 for (a, b) in ws if a == 0 and b == 0)
    print(f"     manual lex: n+={manual_pos} n-={manual_neg} n0={manual_zero}"
          f"   {'coincide' if manual_pos == en['n_i'] else '*** DIFIERE'}")
print()
print(f"  n_i observados: {sorted(en['n_i'] for en in loci)}")
print(f"  para dim 2 con 3 loci se esperaria n_i = [0, 1, 2]")

print()
print("=" * 84)
print("TEST: probar OTRAS polarizaciones del mismo caso")
print("=" * 84)
for Halt in Hs:
    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        layers, betti, expdim, total = precompute_all_loci(rays, Halt, c1, c2, max_delta=3)
    except Exception:
        sys.stdout = told
        continue
    finally:
        sys.stdout = told
    loci = [en for L in layers for en in L['entries']]
    nis = sorted(en['n_i'] for en in loci)
    ks = sorted(betti)
    pt = " + ".join(str(betti[x]) if x == 0 else (f"t^{x}" if betti[x] == 1 else f"{betti[x]}t^{x}")
                    for x in ks)
    print(f"  H={Halt} c1.H={iv(c1,Halt)} H.D={[iv(Halt, D_in_basis[i]) for i in range(e)]}")
    print(f"     {total} loci, n_i={nis}, P_t = {pt}")

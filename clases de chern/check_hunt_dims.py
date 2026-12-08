"""
check_hunt_dims.py — Verifica que los casos registrados por hunt_Fa_bigbase
tengan realmente dimension 2 (grado maximo de P_t igual a 4).

Si aparecen grados 16 u otros, el filtro dim=2 no esta funcionando y hay que
revisar el calculo de c1^2 / la dimension esperada.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import json, os
from collections import Counter

p = 'hunt_Fa_bigbase.json'
if not os.path.exists(p):
    print("todavia no hay hunt_Fa_bigbase.json")
    raise SystemExit

d = json.load(open(p))
rows = d.get('rows', [])
print(f"filas registradas: {len(rows)}")
print()

if not rows:
    print("sin filas todavia")
    raise SystemExit


def degmax(r):
    ks = [int(k) for k in r.get('betti', {})]
    return max(ks) if ks else -1


print("grado maximo de P_t  (dim del moduli = grado/2):")
c = Counter(degmax(r) for r in rows)
for g, n in sorted(c.items()):
    dim = g // 2 if g >= 0 else '?'
    flag = "  <-- OK, dim 2" if g == 4 else ("  <-- vacio" if g < 0 else "  *** NO es dim 2 ***")
    print(f"   grado {g:>3}  ->  dim {dim:<3}  x{n}{flag}")
print()

print("b2 observados:", dict(sorted(Counter(r['b2'] for r in rows).items())))
print()

bad = [r for r in rows if degmax(r) not in (-1, 4)]
if bad:
    print("=" * 84)
    print(f"CASOS QUE NO SON dim 2  ({len(bad)})")
    print("=" * 84)
    for r in bad[:15]:
        print(f"  {r['surface']} e={r['e']} c1={r['c1']} c2={r['c2']} "
              f"H={r['H']} b2={r['b2']} grado={degmax(r)}")
        print(f"     P_t = {r['P_t']}")
else:
    print("todos los casos registrados tienen grado 4 (dim 2) o estan vacios: OK")

print()
print("=" * 84)
print("primeras filas")
print("=" * 84)
for r in rows[:15]:
    print(f"  {r['surface']:<20} e={r['e']} c1={str(r['c1']):<20} c2={r['c2']} "
          f"b2={r['b2']} grado={degmax(r)} {r['moduli']}")
    print(f"      P_t = {r['P_t']}")

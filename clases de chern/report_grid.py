"""report_grid.py — resumen del JSON incremental de grid_chambers.py"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import json, os
from collections import Counter, defaultdict

p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plots',
                 'grid_chambers.json')
if not os.path.exists(p):
    print("aun no hay resultados"); raise SystemExit
data = json.load(open(p))

print(f"{len(data)} camaras calculadas\n")

print("moduli por camara:")
for k, v in Counter(r['moduli'] for r in data).most_common():
    print(f"   {k:<28} {v}")

bad = [r for r in data if not r['conv']]
print(f"\nno convergidas (subir max_delta): {len(bad)}")
for r in bad[:15]:
    print(f"   {r['case']} c1={r['c1']} c2={r['c2']} H={r['H']} "
          f"P_t={r['P_t']} maxd={r['maxd']}")

par = [r for r in data if r.get('c1H', 1) % 2 == 0]
print(f"\ncon c1.H PAR (deberia ser 0): {len(par)}")
for r in par[:10]:
    print(f"   {r['case']} c1={r['c1']} H={r['H']} c1H={r['c1H']}")

nc = [r for r in data if not r['cert_ok'] and r['moduli'] != 'vacio']
print(f"\nsin certificado (y no vacias): {len(nc)}")
for r in nc[:20]:
    print(f"   {r['case']} c1={r['c1']} c2={r['c2']} H={r['H']} "
          f"-> {r['moduli']}  ({r.get('cert_reason','')})")

print("\npatrones de camaras por caso:")
by = defaultdict(list)
for r in data:
    by[(r['case'], tuple(r['c1']), r['c2'])].append(r['moduli'])
pats = Counter(tuple(v) for v in by.values())
for k, v in pats.most_common():
    print(f"   {v:3d} x  {' -> '.join(k)}")

"""
report_chambers_neg_e5.py — Resumen de camaras del barrido neg_e5.
Solo lee el JSON, no calcula.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import json, os
from collections import Counter, defaultdict

p = 'chamber_neg_e5.json'
if not os.path.exists(p):
    print("todavia no hay chamber_neg_e5.json")
    raise SystemExit

d = json.load(open(p))
rows = d.get('rows', [])
print(f"rayos = {d.get('rays')}   c1 = {d.get('c1')}   c2 = {d.get('c2')}")
print(f"polarizaciones evaluadas: {len(rows)}")
if not rows:
    raise SystemExit

conv = [r for r in rows if r['converged']]
noconv = [r for r in rows if not r['converged']]
print(f"  convergidos: {len(conv)}   no convergidos: {len(noconv)}")
print(f"  max_delta necesario: {dict(sorted(Counter(r['maxd'] for r in conv).items()))}")
print()

print("=" * 96)
print("CAMARAS  (agrupadas por P_t y tipo de modulo)")
print("=" * 96)
by = defaultdict(list)
for r in conv:
    by[(r['P_t'], r['moduli'])].append(r)

e = len(rows[0]['hw'])
for (pt, mod), ms in sorted(by.items(), key=lambda kv: -len(kv[1])):
    print()
    print(f"  P_t = {pt}")
    print(f"  modulo = {mod}    b2 = {ms[0]['b2']}    #H = {len(ms)}    "
          f"#loci = {sorted({m['n_loci'] for m in ms})}")
    if ms[0]['fan'].get('ok'):
        print(f"     rayos del modulo = {ms[0]['fan']['rays']}")
        print(f"     autointersecciones = {ms[0]['fan']['self_intersections']}")
    elif ms[0].get('reason'):
        print(f"     no reconstruible: {ms[0]['reason']}")
    print(f"     rangos de H.D_i:")
    for i in range(e):
        vals = [m['hw'][i] for m in ms]
        print(f"        D{i+1}: {min(vals)} .. {max(vals)}")
    print(f"     c1.H observados: {sorted({m['c1H'] for m in ms})[:10]}")
    print(f"     ejemplos:")
    for m in ms[:5]:
        print(f"        H={str(m['H']):<16} H.D={m['hw']}  c1.H={m['c1H']}  md={m['maxd']}")
    if len(ms) > 5:
        print(f"        ... (+{len(ms)-5})")

print()
print("=" * 96)
print(f"TOTAL: {len(by)} camara(s)")
print("=" * 96)
print()
print("  resumen:")
for (pt, mod), ms in sorted(by.items(), key=lambda kv: -len(kv[1])):
    print(f"     {mod:<20} {pt:<24} {len(ms):>4} polarizaciones")

avals = sorted({r['a'] for r in conv if r.get('a') is not None})
print()
print(f"  valores de a en modulos F_a: {avals}")
if any(a >= 2 for a in avals):
    print(f"  ==> confirmado F_a con a>=2: {[a for a in avals if a>=2]}")

if noconv:
    print()
    print("  NO convergidos (max_delta insuficiente):")
    for r in noconv[:10]:
        print(f"     H={r['H']} H.D={r['hw']} md probado={r['maxd']} P_t={r['P_t']}")

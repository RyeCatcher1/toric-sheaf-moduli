"""
report_hirzebruch.py — Que Hirzebruch F_a aparecen como modulo?
Busca en los dos JSON todos los abanicos reconstruidos de 4 rayos y reporta
el valor de 'a'. Tambien lista los de 3 rayos (P^2) y los de >=5 rayos.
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

rows = []
if os.path.exists('scan_dim2_b2ge2.json'):
    d = json.load(open('scan_dim2_b2ge2.json'))
    for h in d.get('hits_b2_ge_2', []):
        fr = h.get('fan_reconstruction', {})
        rows.append({'src': 'scan', 'surface': h['surface'], 'c1': h['c1'],
                     'c2': h['c2'], 'H': h['H'], 'P_t': h['P_t'],
                     'b2': h['b2'], 'fan': fr,
                     'mod': h.get('moduli', '?')})
if os.path.exists('chamber_scan_interesting.json'):
    d = json.load(open('chamber_scan_interesting.json'))
    for r in d.get('rows', []):
        rows.append({'src': 'chamber', 'surface': r['surface'], 'c1': r['c1'],
                     'c2': r['c2'], 'H': r['H'], 'P_t': r['P_t'],
                     'b2': r['b2'], 'fan': r.get('fan', {}),
                     'mod': r['moduli']})

print(f"registros totales: {len(rows)}")
print()

print("=" * 88)
print("TIPOS DE MODULO ENCONTRADOS")
print("=" * 88)
c = Counter(r['mod'] for r in rows)
for k, v in c.most_common():
    print(f"  {k:<42} {v}")
print()

# ---- solo los de 4 rayos: que Hirzebruch son? ----
print("=" * 88)
print("ABANICOS DE 4 RAYOS  ->  que F_a?")
print("=" * 88)
four = [r for r in rows if r['fan'].get('ok') and len(r['fan'].get('rays', [])) == 4]
print(f"  {len(four)} registros con abanico de 4 rayos")
print()
bya = defaultdict(list)
for r in four:
    si = r['fan']['self_intersections']
    neg = sorted(s for s in si if s < 0)
    if all(s == 0 for s in si):
        a = 0
    elif len(neg) == 1:
        a = -neg[0]
    else:
        a = None
    bya[a].append(r)

for a, ms in sorted(bya.items(), key=lambda kv: (kv[0] is None, kv[0])):
    label = f"F_{a}" if a is not None else "4 rayos, NO Hirzebruch estandar"
    print(f"  {label}: {len(ms)} registros")
    sis = Counter(tuple(m['fan']['self_intersections']) for m in ms)
    for s, n in sis.most_common(5):
        print(f"      autointersecciones {list(s)}  x{n}")
    seen = set()
    for m in ms:
        key = (m['surface'], tuple(m['c1']), m['c2'])
        if key in seen:
            continue
        seen.add(key)
        print(f"      {m['surface']} c1={m['c1']} c2={m['c2']} "
              f"(ej H={m['H']}) {m['P_t']}")
        if len(seen) >= 8:
            print(f"      ...")
            break
    print()

print("=" * 88)
print("RESPUESTA: valores de 'a' observados en modulos F_a")
print("=" * 88)
avals = sorted(a for a in bya if a is not None)
print(f"  a in {avals}")
if avals and max(avals) <= 1:
    print("  => SOLO F_0 y F_1. Ninguna F_a con a >= 2.")
else:
    print(f"  => aparecen tambien a >= 2: {[a for a in avals if a >= 2]}")

# ---- 3 rayos ----
three = [r for r in rows if r['fan'].get('ok') and len(r['fan'].get('rays', [])) == 3]
print()
print(f"  abanicos de 3 rayos (P^2): {len(three)} registros")
seen = set()
for m in three:
    key = (m['surface'], tuple(m['c1']), m['c2'])
    if key not in seen:
        seen.add(key)
        print(f"      {m['surface']} c1={m['c1']} c2={m['c2']} "
              f"(ej H={m['H']}) {m['P_t']}")

# ---- 5+ rayos ----
big = [r for r in rows if r['fan'].get('ok') and len(r['fan'].get('rays', [])) >= 5]
print()
print(f"  abanicos de 5+ rayos: {len(big)} registros")
byn = defaultdict(list)
for r in big:
    byn[len(r['fan']['rays'])].append(r)
for n, ms in sorted(byn.items()):
    sis = Counter(tuple(m['fan']['self_intersections']) for m in ms)
    print(f"      {n} rayos: {len(ms)} registros, "
          f"{len(sis)} patrones de autointerseccion distintos")
    for s, cnt in sis.most_common(6):
        neg = sum(1 for x in s if x < 0)
        print(f"         si={list(s)}  x{cnt}   ({neg} curvas negativas)")

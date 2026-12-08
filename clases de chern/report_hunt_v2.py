"""
report_hunt_v2.py — Estado del hunt con max_delta adaptativo.
Solo lee el JSON.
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

p = 'hunt_Fa_v2.json'
if not os.path.exists(p):
    print("todavia no hay hunt_Fa_v2.json")
    raise SystemExit

rows = json.load(open(p)).get('rows', [])
print(f"filas: {len(rows)}")
if not rows:
    raise SystemExit

conv = [r for r in rows if r.get('converged')]
noconv = [r for r in rows if not r.get('converged')]
print(f"  convergidos: {len(conv)}   no convergidos: {len(noconv)}")
print()

print("=" * 88)
print("SANIDAD de los convergidos")
print("=" * 88)


def deg(r):
    ks = [int(x) for x in r['betti']]
    return max(ks) if ks else -1


print(f"  grados de P_t: {dict(sorted(Counter(deg(r) for r in conv).items()))}"
      f"   (4 = dim 2 correcto)")
print(f"  todos palindromicos: {all(r['pal'] for r in conv)}")
print(f"  max_delta usado: {dict(sorted(Counter(r['max_delta_used'] for r in conv).items()))}")
print()

print("=" * 88)
print("TIPOS DE MODULO (solo convergidos)")
print("=" * 88)
for k, v in Counter(r['moduli'] for r in conv).most_common(15):
    print(f"  {k:<40} {v}")
print()

avals = sorted({r['a'] for r in conv if r.get('a') is not None})
print("=" * 88)
print(f"VALORES DE a EN MODULOS F_a: {avals}")
print("=" * 88)
big = [r for r in conv if r.get('a') is not None and r['a'] >= 2]
if big:
    print(f"  *** {len(big)} casos con a >= 2 ***")
    for r in big:
        print(f"    {r['surface']} e={r['e']} base_si={r['base_si']}")
        print(f"      c1={r['c1']} c2={r['c2']} H={r['H']} maxd={r['max_delta_used']}")
        print(f"      -> F_{r['a']}   P_t={r['P_t']}")
else:
    print("  NO hay a >= 2. Solo F_0 y F_1.")
print()

print("=" * 88)
print("POR NUMERO DE RAYOS DE LA BASE (convergidos)")
print("=" * 88)
bye = defaultdict(list)
for r in conv:
    bye[r['e']].append(r)
for e, ms in sorted(bye.items()):
    mods = Counter(m['moduli'] for m in ms)
    print(f"  e={e}: {len(ms)} casos")
    print(f"     b2: {dict(sorted(Counter(m['b2'] for m in ms).items()))}")
    print(f"     modulos: {dict(mods.most_common(6))}")
print()

print("=" * 88)
print("SUPERFICIES BASE con curvas muy negativas (candidatas a dar F_a grande)")
print("=" * 88)
byS = defaultdict(list)
for r in conv:
    byS[r['surface']].append(r)
for s, ms in sorted(byS.items(), key=lambda kv: min(kv[1][0]['base_si'])):
    si = ms[0]['base_si']
    mods = sorted({m['moduli'] for m in ms})
    print(f"  {s:<16} si={si}  min={min(si)}  -> {mods[:5]}")
print()

if noconv:
    print("=" * 88)
    print(f"NO CONVERGIDOS ({len(noconv)}) — max_delta insuficiente, no concluyentes")
    print("=" * 88)
    for s, v in Counter(r['surface'] for r in noconv).most_common(12):
        ex = next(r for r in noconv if r['surface'] == s)
        print(f"  {s:<16} x{v}  (si={ex['base_si']}, maxd probado={ex['max_delta_used']})")

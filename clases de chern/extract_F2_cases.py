"""
extract_F2_cases.py — Extrae del JSON los datos EXACTOS de los casos que dieron F_2,
para poder reproducirlos.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import json, os

p = 'hunt_Fa_v2.json'
if not os.path.exists(p):
    print("falta hunt_Fa_v2.json")
    raise SystemExit

rows = json.load(open(p)).get('rows', [])
f2 = [r for r in rows if r.get('a') is not None and r['a'] >= 2 and r.get('converged')]

print(f"casos con a >= 2 convergidos: {len(f2)}")
print()

bysurf = {}
for r in f2:
    bysurf.setdefault(r['surface'], []).append(r)

for s, ms in bysurf.items():
    r0 = ms[0]
    print("=" * 84)
    print(f"SUPERFICIE {s}   e={r0['e']}")
    print("=" * 84)
    print(f"  rayos = {[tuple(x) for x in r0['rays']]}")
    print(f"  autointersecciones de la base = {r0['base_si']}")
    print()
    print(f"  {len(ms)} casos que dan F_2:")
    for r in ms:
        print(f"    c1 = {r['c1']}   c2 = {r['c2']}   H = {r['H']}   "
              f"c1.H = {r['c1H']}   max_delta = {r['max_delta_used']}")
        print(f"       P_t = {r['P_t']}   modulo = {r['moduli']}")
        fan = r.get('fan', {})
        if fan.get('ok'):
            print(f"       rayos del modulo = {fan['rays']}   "
                  f"si = {fan['self_intersections']}")
    print()
    print(f"  COMANDO para reproducir el primero:")
    rr = ",".join(f"({x[0]},{x[1]})" for x in r0['rays'])
    print(f'    python betti_general.py --rays "{rr}" '
          f'--H "{",".join(map(str, r0["H"]))}" '
          f'--c1="{",".join(map(str, r0["c1"]))}" '
          f'--c2 {r0["c2"]} --max-delta {r0["max_delta_used"]}')
    print()

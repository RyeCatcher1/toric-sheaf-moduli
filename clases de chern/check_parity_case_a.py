"""
check_parity_case_a.py — Cruza la paridad de c1.H contra el resultado
(P_t, #loci, tipo de modulo) en el barrido del caso (a).

Pregunta: los casos anomalos (P_t = 1 + t^4, 2 loci, abanico no reconstruible)
son exactamente los de c1.H par?
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import json, os, sys
from collections import Counter

if not os.path.exists('chamber_case_a.json'):
    sys.exit("falta chamber_case_a.json (corre chamber_case_a.py primero)")

rows = json.load(open('chamber_case_a.json'))


def fmt(b):
    if not b:
        return "0"
    ks = sorted(int(d) for d in b)
    return " + ".join(str(b[str(d)]) if d == 0
                      else (f"t^{d}" if b[str(d)] == 1 else f"{b[str(d)]}t^{d}")
                      for d in ks)


print(f"total polarizaciones: {len(rows)}")
print()

# tabla cruzada: P_t  x  paridad
print("=" * 78)
print("TABLA CRUZADA:  P_t  vs  paridad de c1.H")
print("=" * 78)
print(f"  {'P_t':<22} {'#loci':>6} {'modulo':<12} {'impar':>7} {'par':>5} {'total':>6}")
print("  " + "-" * 64)

groups = {}
for r in rows:
    key = (fmt(r['betti']), r['n_loci'],
           r['rec']['ident'] if r['rec'].get('ok') else 'no recon')
    groups.setdefault(key, []).append(r)

for key, ms in sorted(groups.items(), key=lambda kv: -len(kv[1])):
    pt, nl, ident = key
    odd = sum(1 for m in ms if m['c1H'] % 2 != 0)
    even = len(ms) - odd
    print(f"  {pt:<22} {nl:>6} {ident:<12} {odd:>7} {even:>5} {len(ms):>6}")

print()
print("=" * 78)
print("LOS ANOMALOS (P_t = 1 + t^4, o abanico no reconstruible con loci > 0)")
print("=" * 78)
anom = [r for r in rows
        if r['n_loci'] > 0 and not r['rec'].get('ok')]
if not anom:
    print("  ninguno")
else:
    print(f"  {'H':>20} {'H.D_i':>30} {'c1.H':>7} {'par?':>5} {'#loci':>6}  P_t")
    print("  " + "-" * 88)
    for r in anom:
        par = "PAR" if r['c1H'] % 2 == 0 else "impar"
        print(f"  {str(r['H']):>20} {str(r['hw']):>30} {r['c1H']:>7} {par:>5} "
              f"{r['n_loci']:>6}  {fmt(r['betti'])}")
    n_par = sum(1 for r in anom if r['c1H'] % 2 == 0)
    print()
    print(f"  de {len(anom)} anomalos, {n_par} tienen c1.H PAR "
          f"({100*n_par//max(1,len(anom))}%)")

print()
print("=" * 78)
print("CONTRAEJEMPLOS a 'par => anomalo'  (c1.H par pero resultado normal)")
print("=" * 78)
ok_par = [r for r in rows if r['c1H'] % 2 == 0 and r['rec'].get('ok')]
print(f"  {len(ok_par)} polarizaciones con c1.H par y abanico reconstruible OK:")
for r in ok_par[:12]:
    print(f"     H={r['H']}  H.D={r['hw']}  c1.H={r['c1H']}  "
          f"{fmt(r['betti'])}  -> {r['rec']['ident']}")
if len(ok_par) > 12:
    print(f"     ... (+{len(ok_par)-12})")

print()
print("=" * 78)
print("CONTRAEJEMPLOS a 'anomalo => par'  (c1.H impar pero anomalo)")
print("=" * 78)
odd_anom = [r for r in rows if r['c1H'] % 2 != 0 and r['n_loci'] > 0
            and not r['rec'].get('ok')]
if not odd_anom:
    print("  ninguno: TODOS los anomalos con loci>0 tienen c1.H par")
else:
    for r in odd_anom:
        print(f"     H={r['H']}  H.D={r['hw']}  c1.H={r['c1H']}  "
              f"{fmt(r['betti'])}  #loci={r['n_loci']}")

print()
print("=" * 78)
print("RESUMEN por paridad")
print("=" * 78)
for lbl, sub in (("c1.H impar", [r for r in rows if r['c1H'] % 2 != 0]),
                 ("c1.H PAR  ", [r for r in rows if r['c1H'] % 2 == 0])):
    c = Counter((fmt(r['betti']), r['n_loci']) for r in sub)
    print(f"  {lbl}: {len(sub)} polarizaciones")
    for (pt, nl), n in sorted(c.items(), key=lambda kv: -kv[1]):
        print(f"      {pt:<22} #loci={nl:<3} -> {n}")

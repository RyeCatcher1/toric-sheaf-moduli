"""
report_status.py — Resumen de lo acumulado por los dos scans en curso.
Solo lee los JSON, no calcula nada.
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

# ---------------- scan de casos dim 2 ----------------
print("=" * 92)
print("A) BUSQUEDA dim 2 con b_2 >= 2   (scan_dim2_b2ge2.json)")
print("=" * 92)
if not os.path.exists('scan_dim2_b2ge2.json'):
    print("  todavia no hay archivo")
else:
    d = json.load(open('scan_dim2_b2ge2.json'))
    allr = d.get('all_dim2', [])
    hits = d.get('hits_b2_ge_2', [])
    print(f"  casos dim2 calculados: {len(allr)}   con b2>=2: {len(hits)}")
    print()
    bysurf = defaultdict(list)
    for r in allr:
        bysurf[r['surface']].append(r)
    print(f"  {'superficie':<8} {'casos':>6} {'b2>=2':>6}  P_t observados")
    print("  " + "-" * 78)
    for s, ms in bysurf.items():
        n2 = sum(1 for m in ms if m['b2'] >= 2)
        pts = Counter(m['P_t'] for m in ms)
        top = ", ".join(f"{k} x{v}" for k, v in pts.most_common(4))
        print(f"  {s:<8} {len(ms):>6} {n2:>6}  {top}")
    print()
    if hits:
        print("  CASOS CON b_2 >= 2  (agrupados por superficie, c1, c2):")
        print(f"  {'surf':<6} {'c1':<14} {'c2':>2} {'b2':>3} {'chi':>4} "
              f"{'P_t':<20} {'modulo':<10} {'#H':>3}")
        print("  " + "-" * 74)
        g = defaultdict(list)
        for h in hits:
            g[(h['surface'], tuple(h['c1']), h['c2'], h['P_t'],
               h.get('moduli', '?'))].append(h)
        for (s, c1, c2, pt, mod), ms in sorted(g.items()):
            print(f"  {s:<6} {str(list(c1)):<14} {c2:>2} {ms[0]['b2']:>3} "
                  f"{ms[0]['chi']:>4} {pt:<20} {mod:<10} {len(ms):>3}")
        print()
        print("  tipos de modulo encontrados:")
        for k, v in Counter(h.get('moduli', '?') for h in hits).most_common():
            print(f"     {k}: {v}")

# ---------------- scan de camaras ----------------
print()
print("=" * 92)
print("B) ANALISIS DE CAMARAS   (chamber_scan_interesting.json)")
print("=" * 92)
if not os.path.exists('chamber_scan_interesting.json'):
    print("  todavia no hay archivo")
else:
    d = json.load(open('chamber_scan_interesting.json'))
    rows = d.get('rows', [])
    print(f"  polarizaciones evaluadas: {len(rows)}")
    print()
    bycase = defaultdict(list)
    for r in rows:
        bycase[(r['surface'], tuple(r['c1']), r['c2'])].append(r)
    for (s, c1, c2), ms in sorted(bycase.items()):
        cham = defaultdict(list)
        for m in ms:
            cham[(m['P_t'], m['moduli'])].append(m)
        print(f"  --- {s}  c1={list(c1)}  c2={c2}   "
              f"({len(ms)} polarizaciones, {len(cham)} camara(s)) ---")
        for (pt, mod), g in sorted(cham.items(), key=lambda kv: -len(kv[1])):
            b2 = g[0]['b2']
            nl = sorted({x['n_loci'] for x in g})
            c1hs = sorted({x['c1H'] for x in g})
            print(f"      P_t = {pt:<20} modulo={mod:<10} b2={b2}  "
                  f"#H={len(g):<4} #loci={nl}")
            print(f"          c1.H observados: {c1hs[:8]}"
                  f"{' ...' if len(c1hs) > 8 else ''}")
            ej = g[0]
            print(f"          ej: H={ej['H']}  H.D={ej['h_weights']}")
        print()

    # que separa las camaras: mirar H.D_i
    print("  " + "=" * 88)
    print("  PISTA sobre las paredes: rango de cada H.D_i por camara")
    print("  " + "=" * 88)
    for (s, c1, c2), ms in sorted(bycase.items()):
        cham = defaultdict(list)
        for m in ms:
            cham[(m['P_t'], m['moduli'])].append(m)
        if len(cham) < 2:
            continue
        print(f"  --- {s} c1={list(c1)} c2={c2} ---")
        e = len(ms[0]['h_weights'])
        for (pt, mod), g in sorted(cham.items(), key=lambda kv: -len(kv[1])):
            rng = []
            for i in range(e):
                vals = [x['h_weights'][i] for x in g]
                rng.append(f"D{i+1}:{min(vals)}-{max(vals)}")
            print(f"      {mod:<10} {pt:<20} {'  '.join(rng)}")
        print()

"""
find_dim2_toric.py — ETAPA 1: busca casos con dim(moduli) = 2, aplica el
certificado de toricidad y reporta que superficie torica es el moduli.

dim = 4*c2 - c1^2 - 3 = 2  <=>  c1^2 = 4*c2 - 5

Guardado incremental en find_dim2_toric.json / .csv (reanudable, Ctrl-C limpio).
Solo c1.H impar (moduli fino, sin semiestables estrictos).
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, json, time, signal
from itertools import product as iterproduct

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from toric_cert import surface_data, run_case, ample_odd_Hs

OUT_JSON = 'find_dim2_toric.json'
OUT_CSV = 'find_dim2_toric.csv'

# (nombre, rayos, rango de coefs de c1)
SURFACES = [
    ("F_1",  [(1, 0), (0, 1), (-1, 1), (0, -1)],                   3),
    ("F_2",  [(1, 0), (0, 1), (-1, 2), (0, -1)],                   3),
    ("F_3",  [(1, 0), (0, 1), (-1, 3), (0, -1)],                   3),
    ("dP7",  [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],         2),
    ("S5a",  [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)],         2),
    ("dP6",  [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], 2),
    ("S6a",  [(1, 0), (0, 1), (-1, 1), (-2, 1), (-1, 0), (-1, -1)], 2),
]

C2_RANGE = (1, 2, 3)
N_H = 3
MD_MIN, MD_MAX = 3, 6

state = {'rows': []}
done = set()
if os.path.exists(OUT_JSON):
    try:
        old = json.load(open(OUT_JSON))
        state['rows'] = old.get('rows', [])
        for r in state['rows']:
            done.add((r['surface'], tuple(r['c1']), r['c2'], tuple(r['H'])))
        print(f"reanudando: {len(done)} casos hechos")
    except Exception as ex:
        print(f"no pude leer {OUT_JSON}: {ex}")


def save():
    tmp = OUT_JSON + '.tmp'
    with open(tmp, 'w') as f:
        json.dump({'n': len(state['rows']), **state}, f, indent=2)
    os.replace(tmp, OUT_JSON)
    with open(OUT_CSV, 'w') as f:
        f.write("surface,base_si,c1,c1sq,c2,H,c1H,n_loci,b2,chi,P_t,pal,maxd,"
                "conv,cert_ok,moduli,reason\n")
        for r in state['rows']:
            f.write(f"{r['surface']},\"{r['base_si']}\",\"{r['c1']}\",{r['c1sq']},"
                    f"{r['c2']},\"{r['H']}\",{r['c1H']},{r['n_loci']},{r['b2']},"
                    f"{r['chi']},\"{r['P_t']}\",{r['pal']},{r['maxd']},"
                    f"{r['converged']},{r['cert_ok']},{r['moduli']},"
                    f"\"{r.get('reason','')}\"\n")


_stop = {'f': False}


def _sig(s, fr):
    _stop['f'] = True
    print("\n  [Ctrl-C: guardo y salgo]")


try:
    signal.signal(signal.SIGINT, _sig)
except Exception:
    pass


def main():
    print("=" * 96)
    print("ETAPA 1 — casos con dim(moduli) = 2 y certificado de toricidad")
    print("=" * 96)
    print("  dim = 4c2 - c1^2 - 3 = 2  <=>  c1^2 = 4c2 - 5")
    print("  certificado: todos los puntos fijos aislados (n0=0) y det(w1,w2)=+-1")
    print(f"  solo c1.H impar; max_delta adaptativo en [{MD_MIN},{MD_MAX}]")
    print()

    tasks = []
    for sname, rays, c1lim in SURFACES:
        sd = surface_data(rays)
        e, k, iv = sd['e'], sd['k'], sd['iv']
        for c1t in iterproduct(range(-c1lim, c1lim + 1), repeat=k):
            if all(v == 0 for v in c1t):
                continue
            c1 = list(c1t)
            c1sq = iv(c1, c1)
            for c2 in C2_RANGE:
                if 4 * c2 - c1sq - 3 != 2:
                    continue
                for H in ample_odd_Hs(sd, c1, want=N_H):
                    tasks.append((c2, sum(abs(v) for v in c1), e,
                                  sname, sd, c1, c1sq, c2, H))
    tasks.sort(key=lambda t: (t[0], t[2], t[1]))
    print(f"  {len(tasks)} casos (dim 2, c1.H impar)")
    print()
    print(f"  {'surf':<6} {'c1':<16} {'c2':>2} {'H':<12} {'c1H':>4} {'#l':>3} "
          f"{'b2':>3} {'md':>3} {'P_t':<20} moduli")
    print("  " + "-" * 94)

    n_new = 0
    t0 = time.time()
    for (_, _, _, sname, sd, c1, c1sq, c2, H) in tasks:
        if _stop['f']:
            break
        key = (sname, tuple(c1), c2, tuple(H))
        if key in done:
            continue
        res = run_case(sd['rays'], H, c1, c2, MD_MIN, MD_MAX)
        done.add(key)
        if res is None:
            continue
        cert = res['cert']
        row = {'surface': sname, 'base_si': sd['si'],
               'rays': [list(r) for r in sd['rays']],
               'c1': c1, 'c1sq': c1sq, 'c2': c2, 'H': H,
               'c1H': sd['iv'](c1, H), 'n_loci': res['n_loci'],
               'b2': res['b2'], 'chi': res['chi'], 'P_t': res['P_t'],
               'pal': res['pal'], 'maxd': res['maxd'],
               'converged': res['converged'], 'cert_ok': cert['ok'],
               'moduli': res['ident'], 'reason': cert.get('reason', ''),
               'fan': cert.get('rays'), 'si_moduli': cert.get('si'),
               'a': cert.get('a'), 'loci': res['loci']}
        state['rows'].append(row)
        n_new += 1
        flag = "" if res['converged'] else "  *NO conv*"
        print(f"  {sname:<6} {str(c1):<16} {c2:>2} {str(H):<12} {row['c1H']:>4} "
              f"{res['n_loci']:>3} {res['b2']:>3} {res['maxd']:>3} "
              f"{res['P_t']:<20} {res['ident']}{flag}")
        save()

    print()
    print("=" * 96)
    print(f"{n_new} casos nuevos, total {len(state['rows'])}, {time.time()-t0:.1f}s")
    print("=" * 96)
    from collections import Counter
    rows = state['rows']
    if rows:
        print()
        print("  moduli encontrados:")
        for kk, v in Counter(r['moduli'] for r in rows).most_common():
            print(f"     {kk:<24} {v}")
        print()
        cert_ok = [r for r in rows if r['cert_ok']]
        print(f"  con certificado de toricidad OK: {len(cert_ok)}/{len(rows)}")
        avals = sorted({r['a'] for r in cert_ok if r.get('a') is not None})
        print(f"  valores de a en F_a: {avals}")
        print()
        print("  por superficie base:")
        for s in dict.fromkeys(r['surface'] for r in rows):
            ms = [r for r in rows if r['surface'] == s]
            print(f"     {s:<6} si={ms[0]['base_si']}  "
                  f"moduli={sorted({m['moduli'] for m in ms})}")
    save()
    print()
    print(f"  guardado en {OUT_JSON} / {OUT_CSV}")


if __name__ == "__main__":
    main()

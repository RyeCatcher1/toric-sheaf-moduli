"""
chamber_scan_interesting.py — Analisis de camaras para los casos INTERESANTES
(dim 2, b_2 >= 2), barriendo el cono amplio con enfasis en los EXTREMOS.

Toma los casos de scan_dim2_b2ge2.json si existe (los que tienen b2 >= 2),
mas una lista semilla por si el scan todavia no llego.

Para cada (superficie, c1, c2) barre muchas polarizaciones H amplias:
  - familias pegadas a cada pared del cono (H.D_i -> 1)
  - esquinas donde dos paredes se juntan
  - coordenadas de 3 digitos con proporciones extremas
  - muestreo aleatorio
SOLO c1.H impar (modulos finos; con c1.H par la enumeracion da espurios).

Para cada H registra P_t, #loci y el TIPO de superficie del modulo
(reconstruyendo el abanico), y al final agrupa en camaras.

GUARDADO INCREMENTAL en chamber_scan_interesting.json / .csv tras cada H.
Reanudable: saltea (superficie, c1, c2, H) ya calculados.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, json, time, random, signal
from math import gcd, atan2
from fractions import Fraction

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

OUT_JSON = 'chamber_scan_interesting.json'
OUT_CSV = 'chamber_scan_interesting.csv'
SCAN_JSON = 'scan_dim2_b2ge2.json'
MAXD = 3

# casos semilla (los que ya sabemos interesantes)
SEED_CASES = [
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 0, -1], 1),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, -1, 0], 1),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [-1, 0, 0], 1),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, -2, -1], 1),
]


def make_iv(int_matrix, k):
    def iv(d1, d2):
        return sum(d1[a] * d2[b] * int_matrix[a][b]
                   for a in range(k) for b in range(k))
    return iv


def prim(H):
    g = 0
    for c in H:
        g = gcd(g, abs(c))
    return [c // g for c in H] if g > 1 else list(H)


def fmt_pt(b):
    if not b:
        return "0"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


def is_pal(b):
    if not b:
        return True
    ks = sorted(b); mx = ks[-1]
    return all(b.get(d, 0) == b.get(mx - d, 0) for d in ks)


def weights_of(ext1):
    ws = []
    for w, c in sorted((ext1 or {}).items()):
        if c > 0:
            ws.extend([tuple(w)] * c)
    return ws


def dual_rays(w1, w2):
    a, b = w1
    c, d = w2
    det = a * d - b * c
    if det not in (1, -1):
        return None
    return (d // det, (-c) // det), ((-b) // det, a // det)


def reconstruct_fan(loci):
    if not loci:
        return {'ok': False, 'reason': 'sin loci'}
    if any(l['n_zero'] != 0 for l in loci):
        return {'ok': False, 'reason': 'loci con n0>0'}
    cones = []
    for l in loci:
        ws = weights_of(l['ext1_weights'])
        if len(ws) != 2:
            return {'ok': False, 'reason': f'{len(ws)} pesos'}
        rr = dual_rays(ws[0], ws[1])
        if rr is None:
            return {'ok': False, 'reason': 'det no unimodular'}
        cones.append(rr)
    rays = sorted({r for c in cones for r in c}, key=lambda v: atan2(v[1], v[0]))
    n = len(rays)
    if n != len(loci):
        return {'ok': False, 'reason': f'{n} rayos vs {len(loci)} puntos'}
    for i in range(n):
        p, q = rays[i], rays[(i + 1) % n]
        if abs(p[0] * q[1] - p[1] * q[0]) != 1:
            return {'ok': False, 'reason': 'cono no liso'}
    si = []
    for i in range(n):
        pr, cu, nx = rays[(i - 1) % n], rays[i], rays[(i + 1) % n]
        sx, sy = pr[0] + nx[0], pr[1] + nx[1]
        if cu[0] != 0:
            if sx % cu[0]:
                return {'ok': False, 'reason': 'si no entera'}
            si.append(-sx // cu[0])
        else:
            if sy % cu[1]:
                return {'ok': False, 'reason': 'si no entera'}
            si.append(-sy // cu[1])
    if n == 3:
        ident = "P^2"
    elif n == 4:
        if all(s == 0 for s in si):
            ident = "F_0"
        else:
            neg = [s for s in si if s < 0]
            ident = f"F_{-neg[0]}" if len(neg) == 1 else f"4rayos si={si}"
    else:
        ident = f"{n}rayos si={si}"
    return {'ok': True, 'rays': [list(r) for r in rays],
            'self_intersections': si, 'identification': ident}


def gen_polarizations(D_in_basis, iv, k, e, c1, n_random=30):
    """Genera polarizaciones amplias con c1.H impar, priorizando extremos."""
    def hw(H):
        return [iv(H, D_in_basis[i]) for i in range(e)]

    def ok(H):
        return all(w > 0 for w in hw(H)) and iv(c1, H) % 2 != 0

    out, seen = [], set()

    def add(H, tag):
        H = prim(H)
        t = tuple(H)
        if t in seen:
            return
        if ok(H):
            seen.add(t)
            out.append((H, tag))

    # chicos exhaustivos
    from itertools import product as ip
    for s in range(1, 7):
        for co in ip(range(1, s + 1), repeat=k):
            if max(co) == s:
                add(list(co), "chico")

    # extremos: una coordenada grande, el resto chica, y viceversa
    BIG = (50, 200, 700, 999)
    for i in range(k):
        for b in BIG:
            H = [1] * k
            H[i] = b
            add(H, f"coord{i} grande")
            H = [b] * k
            H[i] = 1
            add(H, f"coord{i} chica")
            H = [b] * k
            H[i] = 2
            add(H, f"coord{i}=2")
    # pares de coordenadas extremas
    for i in range(k):
        for j in range(k):
            if i == j:
                continue
            for b in (200, 999):
                H = [1] * k
                H[i] = b
                H[j] = b // 2 or 1
                add(H, f"coord{i},{j} extremos")
    # gradientes lineales y escalonados
    for b in (10, 100, 999):
        add([b - i * (b // max(1, k)) or 1 for i in range(k)], "gradiente")
        add([1 + i * (b // max(1, k)) for i in range(k)], "gradiente inv")

    # aleatorio 3 digitos
    rnd = random.Random(2024)
    tries = 0
    while tries < n_random * 40 and len(out) < 400:
        H = [rnd.randint(1, 999) for _ in range(k)]
        add(H, "aleatorio")
        tries += 1

    out.sort(key=lambda ht: (max(ht[0]), sum(ht[0])))
    return out


# ------------- estado -------------
state = {'rows': []}
done = set()
if os.path.exists(OUT_JSON):
    try:
        old = json.load(open(OUT_JSON))
        state['rows'] = old.get('rows', [])
        for r in state['rows']:
            done.add((r['surface'], tuple(r['c1']), r['c2'], tuple(r['H'])))
        print(f"reanudando: {len(done)} (caso,H) ya hechos")
    except Exception as ex:
        print(f"no pude leer {OUT_JSON}: {ex}")


def save():
    tmp = OUT_JSON + '.tmp'
    with open(tmp, 'w') as f:
        json.dump({'note': 'camaras, solo c1.H impar', 'n': len(state['rows']),
                   **state}, f, indent=2)
    os.replace(tmp, OUT_JSON)
    with open(OUT_CSV, 'w') as f:
        f.write("surface,c1,c2,H,h_weights,c1H,n_loci,b2,chi,P_t,moduli,tag\n")
        for r in state['rows']:
            f.write(f"{r['surface']},\"{r['c1']}\",{r['c2']},\"{r['H']}\","
                    f"\"{r['h_weights']}\",{r['c1H']},{r['n_loci']},{r['b2']},"
                    f"{r['chi']},\"{r['P_t']}\",{r['moduli']},{r['tag']}\n")


_stop = {'f': False}


def _sig(s, fr):
    _stop['f'] = True
    print("\n  [Ctrl-C: guardo y salgo tras el caso actual]")


try:
    signal.signal(signal.SIGINT, _sig)
except Exception:
    pass


def main():
    # armar lista de casos
    cases = []
    if os.path.exists(SCAN_JSON):
        try:
            sc = json.load(open(SCAN_JSON))
            seen = set()
            for h in sc.get('hits_b2_ge_2', []):
                key = (h['surface'], tuple(h['c1']), h['c2'])
                if key in seen:
                    continue
                seen.add(key)
                cases.append((h['surface'], [tuple(r) for r in h['rays']],
                              h['c1'], h['c2']))
            print(f"  {len(cases)} casos interesantes leidos de {SCAN_JSON}")
        except Exception as ex:
            print(f"  no pude leer {SCAN_JSON}: {ex}")
    if not cases:
        cases = SEED_CASES
        print(f"  usando {len(cases)} casos semilla")

    print("=" * 104)
    print("ANALISIS DE CAMARAS de casos dim 2 con b_2 >= 2   (solo c1.H impar)")
    print("=" * 104)
    print(f"  guardado incremental en {OUT_JSON} / {OUT_CSV}")
    print()

    t_all = time.time()
    for sname, rays, c1, c2 in cases:
        if _stop['f']:
            break
        fan, D_in_basis, int_matrix = build_fan_from_rays(list(rays))
        e, k = len(rays), len(fan.pic_basis)
        iv = make_iv(int_matrix, k)
        pols = gen_polarizations(D_in_basis, iv, k, e, c1)

        print("=" * 104)
        print(f"CASO {sname}  c1={c1}  c2={c2}   c1^2={iv(c1,c1)}   "
              f"dim={4*c2 - iv(c1,c1) - 3}")
        print(f"  {len(pols)} polarizaciones amplias con c1.H impar")
        print("=" * 104)
        print(f"  {'H':>16} {'H.D_i':>26} {'c1H':>6} {'#loci':>6} "
              f"{'P_t':<20} {'modulo':<12} tag")
        print("  " + "-" * 102)

        local = []
        for H, tag in pols:
            if _stop['f']:
                break
            key = (sname, tuple(c1), c2, tuple(H))
            if key in done:
                local.append(next(r for r in state['rows']
                                  if (r['surface'], tuple(r['c1']), r['c2'],
                                      tuple(r['H'])) == key))
                continue
            told = sys.stdout
            sys.stdout = io.StringIO()
            try:
                layers, betti, expdim, total = precompute_all_loci(
                    list(rays), H, c1, c2, max_delta=MAXD)
            except Exception as ex:
                sys.stdout = told
                print(f"  {str(H):>16} ERROR {ex}")
                done.add(key)
                continue
            finally:
                sys.stdout = told

            loci = [en for L in layers for en in L['entries']]
            rec = reconstruct_fan(loci)
            mod = rec['identification'] if rec['ok'] else f"no recon"
            row = {
                'surface': sname, 'rays': [list(r) for r in rays],
                'c1': c1, 'c2': c2, 'H': H,
                'h_weights': [iv(H, D_in_basis[i]) for i in range(e)],
                'c1H': iv(c1, H), 'n_loci': total,
                'betti': {str(d): v for d, v in betti.items()},
                'P_t': fmt_pt(betti), 'b2': betti.get(2, 0),
                'chi': sum(betti.values()), 'palindromic': is_pal(betti),
                'moduli': mod, 'fan': rec, 'tag': tag,
            }
            state['rows'].append(row)
            local.append(row)
            done.add(key)
            print(f"  {str(H):>16} {str(row['h_weights']):>26} {row['c1H']:>6} "
                  f"{total:>6} {row['P_t']:<20} {mod:<12} {tag}")
            save()

        # resumen de camaras del caso
        print()
        print(f"  --- camaras de {sname} c1={c1} c2={c2} ---")
        by = {}
        for r in local:
            by.setdefault((r['P_t'], r['moduli']), []).append(r)
        for (pt, mod), ms in sorted(by.items(), key=lambda kv: -len(kv[1])):
            print(f"    P_t = {pt:<20} modulo = {mod:<12} "
                  f"#H = {len(ms):<4} b2 = {ms[0]['b2']}")
            for m in ms[:4]:
                print(f"        H={m['H']} H.D={m['h_weights']} ({m['tag']})")
            if len(ms) > 4:
                print(f"        ... (+{len(ms)-4})")
        print(f"    -> {len(by)} camara(s) distintas")
        print()

    print("=" * 104)
    print(f"total filas: {len(state['rows'])}   tiempo {time.time()-t_all:.1f}s")
    print("=" * 104)
    by = {}
    for r in state['rows']:
        by.setdefault((r['surface'], tuple(r['c1']), r['c2'], r['P_t'], r['moduli']), []).append(r)
    print()
    print(f"  {'surf':<6} {'c1':<14} {'c2':>2} {'P_t':<20} {'modulo':<12} {'#H':>4}")
    print("  " + "-" * 68)
    for (s, c1t, c2, pt, mod), ms in sorted(by.items(), key=lambda kv: (kv[0][0], kv[0][1], -len(kv[1]))):
        print(f"  {s:<6} {str(list(c1t)):<14} {c2:>2} {pt:<20} {mod:<12} {len(ms):>4}")
    save()
    print()
    print(f"  guardado en {OUT_JSON} / {OUT_CSV}")


if __name__ == "__main__":
    main()

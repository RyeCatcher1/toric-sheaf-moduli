"""
scan_dim2_b2ge2.py — Busca modulos M(r=2, c1, c2) de DIMENSION 2 con b_2 >= 2
sobre superficies toricas, y registra los puntos fijos con sus pesos y el
abanico reconstruido del modulo.

CAMBIOS respecto a la version anterior:
  * SOLO c1.H IMPAR. Con c1.H par hay semiestables estrictos, el modulo no es
    fino, y la enumeracion de puntos fijos da resultados espurios (lo vimos:
    los 9 casos anomalos del caso (a) eran todos c1.H par).
  * GUARDADO INCREMENTAL: escribe scan_dim2_b2ge2.json (y un .csv de resumen)
    despues de CADA caso, asi se puede cortar en cualquier momento.
  * Orden de barato a caro (c2 chico, |c1| chico, superficies con pocos rayos
    primero) para que lo util aparezca temprano.
  * Reanudable: si el JSON ya existe, saltea los casos ya hechos.

dim = 4*c2 - c1^2 - 3 = 2  <=>  c1^2 = 4*c2 - 5  (impar, = 3 mod 4)
  P^2 y F_0 nunca lo cumplen (c1^2 es 0,1 mod 4 y par respectivamente).

Reconstruccion del abanico: los pesos tangentes en un punto fijo son los
generadores de sigma^dual (base dual de los rayos), asi que
    rayos del cono = COLUMNAS de W^{-1},  W = pesos como filas.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, json, time, signal
from math import gcd, atan2
from itertools import product as iterproduct

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

OUT_JSON = 'scan_dim2_b2ge2.json'
OUT_CSV = 'scan_dim2_b2ge2.csv'


def fan_Fa(a):
    return [(1, 0), (0, 1), (-1, a), (0, -1)]


# (nombre, rayos, rango de coefs de c1, max_delta)  — de menos a mas rayos
SURFACES = [
    ("F_1",  fan_Fa(1),                                                      3, 3),
    ("F_3",  fan_Fa(3),                                                      3, 3),
    ("F_5",  fan_Fa(5),                                                      3, 3),
    ("dP7",  [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)],                   2, 3),
    ("dP6",  [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)],           2, 3),
    ("dP5",  [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)], 1, 3),
]

C2_RANGE = (1, 2, 3)
N_H = 4          # polarizaciones amplias por (c1,c2)


# ---------------- utilidades ----------------
def make_iv(int_matrix, k):
    def iv(d1, d2):
        return sum(d1[a] * d2[b] * int_matrix[a][b]
                   for a in range(k) for b in range(k))
    return iv


def ample_Hs(D_in_basis, iv, k, e, want, limit=6):
    out = []
    for s in range(1, limit + 1):
        for co in iterproduct(range(1, s + 1), repeat=k):
            if max(co) != s:
                continue
            g = 0
            for c in co:
                g = gcd(g, c)
            if g != 1:
                continue
            H = list(co)
            if all(iv(H, D_in_basis[i]) > 0 for i in range(e)):
                out.append(H)
                if len(out) >= want:
                    return out
    return out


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
        return None, det
    return ((d // det, (-c) // det), ((-b) // det, a // det)), det


def reconstruct_fan(loci):
    if not loci:
        return {'ok': False, 'reason': 'sin loci'}
    if any(l['n_zero'] != 0 for l in loci):
        return {'ok': False, 'reason': 'hay loci con n_0 > 0'}
    cones = []
    for l in loci:
        ws = weights_of(l['ext1_weights'])
        if len(ws) != 2:
            return {'ok': False, 'reason': f'un locus tiene {len(ws)} pesos'}
        rr, det = dual_rays(ws[0], ws[1])
        if rr is None:
            return {'ok': False, 'reason': f'det={det} no unimodular en {ws}'}
        cones.append(rr)
    rays = sorted({r for c in cones for r in c}, key=lambda v: atan2(v[1], v[0]))
    n = len(rays)
    if n != len(loci):
        return {'ok': False, 'reason': f'{n} rayos vs {len(loci)} puntos fijos'}
    for i in range(n):
        p, q = rays[i], rays[(i + 1) % n]
        if abs(p[0] * q[1] - p[1] * q[0]) != 1:
            return {'ok': False, 'reason': f'conos consecutivos {p},{q} no lisos'}
    si = []
    for i in range(n):
        pr, cu, nx = rays[(i - 1) % n], rays[i], rays[(i + 1) % n]
        sx, sy = pr[0] + nx[0], pr[1] + nx[1]
        if cu[0] != 0:
            if sx % cu[0]:
                return {'ok': False, 'reason': 'autointerseccion no entera'}
            si.append(-sx // cu[0])
        else:
            if sy % cu[1]:
                return {'ok': False, 'reason': 'autointerseccion no entera'}
            si.append(-sy // cu[1])
    if n == 3:
        ident = "P^2"
    elif n == 4:
        if all(s == 0 for s in si):
            ident = "F_0"
        else:
            neg = [s for s in si if s < 0]
            ident = f"F_{-neg[0]}" if len(neg) == 1 else f"4 rayos si={si}"
    else:
        ident = f"{n} rayos si={si}"
    return {'ok': True, 'rays': [list(r) for r in rays],
            'self_intersections': si, 'identification': ident,
            'cones': [[list(a), list(b)] for a, b in cones]}


# ---------------- estado persistente ----------------
state = {'hits_b2_ge_2': [], 'all_dim2': []}
done = set()
if os.path.exists(OUT_JSON):
    try:
        old = json.load(open(OUT_JSON))
        state['hits_b2_ge_2'] = old.get('hits_b2_ge_2', [])
        state['all_dim2'] = old.get('all_dim2', [])
        for r in state['all_dim2']:
            done.add((r['surface'], tuple(r['c1']), r['c2'], tuple(r['H'])))
        print(f"reanudando: {len(done)} casos ya hechos en {OUT_JSON}")
    except Exception as ex:
        print(f"no pude leer {OUT_JSON} ({ex}), empiezo de cero")


def save():
    tmp = OUT_JSON + '.tmp'
    with open(tmp, 'w') as f:
        json.dump({'note': 'solo c1.H impar (modulos finos)',
                   'n_checked': len(state['all_dim2']),
                   'n_hits': len(state['hits_b2_ge_2']),
                   **state}, f, indent=2)
    os.replace(tmp, OUT_JSON)
    with open(OUT_CSV, 'w') as f:
        f.write("surface,c1,c2,H,c1H,c1sq,b2,chi,n_loci,P_t,palindromic,moduli\n")
        for r in state['all_dim2']:
            mod = r.get('moduli', '')
            f.write(f"{r['surface']},\"{r['c1']}\",{r['c2']},\"{r['H']}\","
                    f"{r['c1H']},{r['c1sq']},{r['b2']},{r['chi']},{r['n_loci']},"
                    f"\"{r['P_t']}\",{r['palindromic']},{mod}\n")


_stop = {'flag': False}


def _sigint(sig, frm):
    _stop['flag'] = True
    print("\n  [Ctrl-C recibido: guardo y salgo despues del caso actual]")


try:
    signal.signal(signal.SIGINT, _sigint)
except Exception:
    pass


# ---------------- barrido ----------------
def main():
    print("=" * 100)
    print("dim 2 con b_2 >= 2   —   SOLO c1.H IMPAR   —   guardado incremental")
    print("=" * 100)
    print(f"  dim = 4*c2 - c1^2 - 3 = 2  <=>  c1^2 = 4*c2 - 5")
    print(f"  c2 en {C2_RANGE}, hasta {N_H} polarizaciones por (c1,c2)")
    print(f"  salida: {OUT_JSON} + {OUT_CSV} (se reescriben tras cada caso)")
    print()

    tasks = []
    for sname, rays, c1lim, maxd in SURFACES:
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        e, k = len(rays), len(fan.pic_basis)
        iv = make_iv(int_matrix, k)
        Hs = ample_Hs(D_in_basis, iv, k, e, N_H)
        if not Hs:
            print(f"  {sname}: sin H amplio chico, salteo")
            continue
        for c1t in iterproduct(range(-c1lim, c1lim + 1), repeat=k):
            if all(v == 0 for v in c1t):
                continue
            c1 = list(c1t)
            c1sq = iv(c1, c1)
            for c2 in C2_RANGE:
                if 4 * c2 - c1sq - 3 != 2:
                    continue
                for H in Hs:
                    c1H = iv(c1, H)
                    if c1H % 2 == 0:
                        continue          # <-- filtro: solo impar
                    tasks.append((c2, sum(abs(v) for v in c1), e,
                                  sname, rays, maxd, c1, c1sq, c2, H,
                                  D_in_basis, int_matrix, iv, e, k))
    tasks.sort(key=lambda t: (t[0], t[2], t[1]))
    print(f"  {len(tasks)} casos (dim 2, c1.H impar)")
    print()
    print(f"  {'surf':<6} {'c1':<14} {'c2':>2} {'H':<12} {'c1H':>4} {'b2':>3} "
          f"{'chi':>4} {'#loci':>5}  {'P_t':<22} modulo")
    print("  " + "-" * 100)

    n_new = 0
    t0 = time.time()
    for (_, _, _, sname, rays, maxd, c1, c1sq, c2, H,
         D_in_basis, int_matrix, iv, e, k) in tasks:
        if _stop['flag']:
            break
        key = (sname, tuple(c1), c2, tuple(H))
        if key in done:
            continue

        told = sys.stdout
        sys.stdout = io.StringIO()
        try:
            layers, betti, expdim, total = precompute_all_loci(
                rays, H, c1, c2, max_delta=maxd)
        except Exception as ex:
            sys.stdout = told
            print(f"  {sname:<6} {str(c1):<14} {c2:>2} {str(H):<12} ERROR {ex}")
            done.add(key)
            continue
        finally:
            sys.stdout = told

        loci = [en for L in layers for en in L['entries']]
        rec = reconstruct_fan(loci)
        b2 = betti.get(2, 0)
        chi = sum(betti.values())
        mod = rec['identification'] if rec['ok'] else 'no recon'

        base = {
            'surface': sname, 'rays': [list(r) for r in rays],
            'int_matrix': int_matrix, 'H': H, 'h_weights': [iv(H, D_in_basis[i]) for i in range(e)],
            'Hsq': iv(H, H), 'c1': c1, 'c1sq': c1sq, 'c2': c2, 'c1H': iv(c1, H),
            'dim': expdim, 'betti': {str(d): v for d, v in betti.items()},
            'P_t': fmt_pt(betti), 'b2': b2, 'chi': chi,
            'palindromic': is_pal(betti), 'n_loci': total,
            'max_delta': maxd, 'moduli': mod,
        }
        state['all_dim2'].append(base)

        flag = ""
        if b2 >= 2:
            pts = []
            for L in layers:
                for en in L['entries']:
                    pat = str(en['pattern'])
                    pts.append({
                        'layer_d': L['d'], 'c2_base': L['c2_base'],
                        'A': list(en['A']), 'deltas': list(en['deltas']),
                        'pattern': pat,
                        'n_lines': pat.count('frozenset') if 'frozenset' in pat else 1,
                        'ext1_weights': [list(w) for w in weights_of(en['ext1_weights'])],
                        'n_i': en['n_i'], 'n_zero': en['n_zero'],
                        'n_plus': en['n_plus'], 'n_minus': en['n_minus'],
                        'locus_type': 'punto' if en['n_zero'] == 0 else f"(P^1)^{en['n_zero']}",
                    })
            hit = dict(base)
            hit['fixed_points'] = pts
            hit['fan_reconstruction'] = rec
            state['hits_b2_ge_2'].append(hit)
            flag = "  <== b2>=2"

        print(f"  {sname:<6} {str(c1):<14} {c2:>2} {str(H):<12} {iv(c1,H):>4} "
              f"{b2:>3} {chi:>4} {total:>5}  {fmt_pt(betti):<22} {mod}{flag}")

        done.add(key)
        n_new += 1
        save()

    print()
    print("=" * 100)
    print(f"{n_new} casos nuevos en {time.time()-t0:.1f}s   "
          f"(total acumulado {len(state['all_dim2'])})")
    print(f"casos con b_2 >= 2: {len(state['hits_b2_ge_2'])}")
    print("=" * 100)

    if state['hits_b2_ge_2']:
        print()
        print(f"  {'surf':<6} {'c1':<14} {'c2':>2} {'H':<12} {'b2':>3} "
              f"{'chi':>4} {'P_t':<22} modulo")
        print("  " + "-" * 92)
        for r in state['hits_b2_ge_2']:
            print(f"  {r['surface']:<6} {str(r['c1']):<14} {r['c2']:>2} "
                  f"{str(r['H']):<12} {r['b2']:>3} {r['chi']:>4} "
                  f"{r['P_t']:<22} {r.get('moduli','?')}")
        byid = {}
        for r in state['hits_b2_ge_2']:
            byid.setdefault(r.get('moduli', '?'), []).append(r)
        print()
        print("  agrupado por tipo de modulo:")
        for kk, ms in sorted(byid.items(), key=lambda kv: -len(kv[1])):
            print(f"    {kk}: {len(ms)}")
    save()
    print()
    print(f"  guardado en {OUT_JSON} y {OUT_CSV}")


if __name__ == "__main__":
    main()

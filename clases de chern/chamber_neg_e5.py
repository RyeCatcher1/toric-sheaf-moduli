"""
chamber_neg_e5.py — Camaras de M(r=2, c1=[-1,0,1], c2=1) sobre la superficie
    rayos = (1,0),(0,1),(-1,1),(-1,0),(-1,-1),   autointersecciones [1,-1,-1,-2,0]
que es la base donde aparecio el candidato a F_2.

Notas:
  * Esta base tiene una curva -2, asi que -K NO es amplio (-K.D_i = a_i + 2 = 0
    en esa curva). Hay que construir H amplio resolviendo a_{i-1}+a_i*s_i+a_{i+1}>0.
  * SOLO c1.H impar (modulos finos).
  * max_delta ADAPTATIVO: se sube hasta que P_t sea palindromico con b_0 >= 1.
    En esta superficie hace falta max_delta >= 3 para que aparezca el locus de
    n_i = 0; con menos, P_t sale truncado y no palindromico.
  * La reconstruccion del abanico del modulo AHORA verifica completitud
    (det = +-1 entre rayos consecutivos ordenados por angulo). Sin ese chequeo
    se reportaba un falso "F_2".

Guardado incremental en chamber_neg_e5.json / .csv
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, json, time, signal, random
from math import gcd, atan2
from fractions import Fraction
from itertools import product as iterproduct, combinations

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

OUT_JSON = 'chamber_neg_e5.json'
OUT_CSV = 'chamber_neg_e5.csv'

RAYS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)]
C1 = [-1, 0, 1]
C2 = 1
MD_MIN, MD_MAX = 3, 6

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


def hw(H):
    return [iv(H, D_in_basis[i]) for i in range(e)]


def ample(H):
    return all(x > 0 for x in hw(H))


def prim(H):
    g = 0
    for c in H:
        g = gcd(g, abs(c))
    return [c // g for c in H] if g > 1 else list(H)


def selfints(rays):
    n = len(rays)
    out = []
    for i in range(n):
        pr, cu, nx = rays[(i - 1) % n], rays[i], rays[(i + 1) % n]
        sx, sy = pr[0] + nx[0], pr[1] + nx[1]
        if cu[0] != 0:
            if sx % cu[0]:
                return None
            a = -sx // cu[0]
            if sy != -a * cu[1]:
                return None
        else:
            if sy % cu[1]:
                return None
            a = -sy // cu[1]
            if sx != -a * cu[0]:
                return None
        out.append(a)
    return out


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


def reconstruct(loci):
    """Reconstruye el abanico del modulo. VERIFICA COMPLETITUD (esto faltaba
    en hunt_Fa_v2 y producia un falso F_2)."""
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
    # COMPLETITUD Y LISURA: cada par consecutivo (ciclico) debe tener det = +-1
    for i in range(n):
        p, q = rays[i], rays[(i + 1) % n]
        d = p[0] * q[1] - p[1] * q[0]
        if abs(d) != 1:
            return {'ok': False,
                    'reason': f'no completo: rayos consecutivos {p},{q} det={d}'}
    # los conos reconstruidos deben ser exactamente los pares consecutivos
    conset = {frozenset(c) for c in cones}
    adjset = {frozenset((rays[i], rays[(i + 1) % n])) for i in range(n)}
    if conset != adjset:
        return {'ok': False, 'reason': 'los conos no son los pares consecutivos'}
    si = selfints(rays)
    if si is None:
        return {'ok': False, 'reason': 'autointersecciones no enteras'}
    a_val = None
    if n == 3:
        ident = "P^2"
    elif n == 4:
        if all(s == 0 for s in si):
            ident, a_val = "F_0", 0
        else:
            neg = [s for s in si if s < 0]
            if len(neg) == 1:
                a_val = -neg[0]
                ident = f"F_{a_val}"
            else:
                ident = f"4rayos si={si}"
    else:
        ident = f"{n}rayos si={si}"
    return {'ok': True, 'rays': [list(r) for r in rays], 'self_intersections': si,
            'identification': ident, 'a': a_val, 'n_rays': n}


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


# ---------- polarizaciones ----------
def gen_pols():
    out, seen = [], set()

    def add(H, tag):
        H = prim(H)
        t = tuple(H)
        if t in seen:
            return
        if ample(H) and iv(C1, H) % 2 != 0:
            seen.add(t)
            out.append((H, tag))

    # exhaustivo chico
    for s in range(1, 9):
        for co in iterproduct(range(1, s + 1), repeat=k):
            if max(co) == s:
                add(list(co), "chico")
    # una coordenada extrema
    for i in range(k):
        for b in (20, 100, 400, 999):
            H = [1] * k; H[i] = b; add(H, f"c{i} grande")
            H = [b] * k; H[i] = 1; add(H, f"c{i} chica")
            H = [b] * k; H[i] = 2; add(H, f"c{i}=2")
    # pares extremos
    for i, j in combinations(range(k), 2):
        for b in (50, 300, 999):
            H = [1] * k; H[i] = b; H[j] = max(1, b // 3); add(H, f"c{i},{j} ext")
            H = [b] * k; H[i] = 1; H[j] = 2; add(H, f"c{i},{j} chicas")
    # gradientes
    for b in (10, 60, 300, 900):
        add([1 + i * b for i in range(k)], "gradiente")
        add([1 + (k - 1 - i) * b for i in range(k)], "gradiente inv")
    # aleatorio
    rnd = random.Random(99)
    for _ in range(1200):
        add([rnd.randint(1, 999) for _ in range(k)], "aleatorio")
        if len(out) > 260:
            break
    out.sort(key=lambda ht: (max(ht[0]), sum(ht[0])))
    return out


# ---------- estado ----------
state = {'rows': []}
done = set()
if os.path.exists(OUT_JSON):
    try:
        old = json.load(open(OUT_JSON))
        state['rows'] = old.get('rows', [])
        for r in state['rows']:
            done.add(tuple(r['H']))
        print(f"reanudando: {len(done)} H hechos")
    except Exception as ex:
        print(f"no pude leer: {ex}")


def save():
    tmp = OUT_JSON + '.tmp'
    with open(tmp, 'w') as f:
        json.dump({'n': len(state['rows']), 'rays': [list(r) for r in RAYS],
                   'c1': C1, 'c2': C2, **state}, f, indent=2)
    os.replace(tmp, OUT_JSON)
    with open(OUT_CSV, 'w') as f:
        f.write("H,h_weights,c1H,Hsq,n_loci,b2,P_t,pal,maxd,converged,moduli,reason,tag\n")
        for r in state['rows']:
            f.write(f"\"{r['H']}\",\"{r['hw']}\",{r['c1H']},{r['Hsq']},{r['n_loci']},"
                    f"{r['b2']},\"{r['P_t']}\",{r['pal']},{r['maxd']},{r['converged']},"
                    f"{r['moduli']},\"{r.get('reason','')}\",{r['tag']}\n")


_stop = {'f': False}


def _sig(s, fr):
    _stop['f'] = True
    print("\n  [Ctrl-C: guardo y salgo]")


try:
    signal.signal(signal.SIGINT, _sig)
except Exception:
    pass


def main():
    si_base = selfints(RAYS)
    negK = [sum(D_in_basis[i][j] for i in range(e)) for j in range(k)]
    print("=" * 104)
    print("CAMARAS   rayos=(1,0),(0,1),(-1,1),(-1,0),(-1,-1)   c1=[-1,0,1]   c2=1")
    print("=" * 104)
    print(f"  autointersecciones de la base = {si_base}")
    print(f"  -K = {negK},  -K.D_i = {hw(negK)}")
    print(f"  -K amplio: {ample(negK)}   "
          f"(regla: -K.D_i = D_i^2 + 2, asi que -K amplio <=> todo D_i^2 >= -1;"
          f" aca hay un {min(si_base)})")
    print(f"  c1 = {C1},  c1^2 = {iv(C1,C1)},  dim = {4*C2 - iv(C1,C1) - 3}")
    print()

    pols = gen_pols()
    print(f"  {len(pols)} polarizaciones amplias con c1.H impar")
    print(f"  max_delta adaptativo en [{MD_MIN},{MD_MAX}]")
    print()
    print(f"  {'H':>16} {'H.D_i':>22} {'c1H':>5} {'#loci':>5} {'b2':>3} "
          f"{'md':>3} {'P_t':<20} {'modulo':<16} tag")
    print("  " + "-" * 112)

    t0 = time.time()
    for H, tag in pols:
        if _stop['f']:
            break
        if tuple(H) in done:
            continue
        layers = betti = None
        conv, mdu = False, None
        for md in range(MD_MIN, MD_MAX + 1):
            told = sys.stdout
            sys.stdout = io.StringIO()
            try:
                L_, b_, expdim, total = precompute_all_loci(RAYS, H, C1, C2, max_delta=md)
            except Exception:
                sys.stdout = told
                break
            finally:
                sys.stdout = told
            layers, betti, mdu = L_, b_, md
            if is_pal(b_) and b_ and 0 in b_:
                conv = True
                break
        if layers is None:
            done.add(tuple(H))
            continue
        loci = [en for L in layers for en in L['entries']]
        rec = reconstruct(loci)
        mod = rec['identification'] if rec['ok'] else 'no recon'
        row = {'H': H, 'hw': hw(H), 'c1H': iv(C1, H), 'Hsq': iv(H, H),
               'n_loci': len(loci), 'betti': {str(x): v for x, v in betti.items()},
               'P_t': fmt_pt(betti), 'b2': betti.get(2, 0), 'pal': is_pal(betti),
               'maxd': mdu, 'converged': conv, 'moduli': mod,
               'reason': rec.get('reason', ''), 'a': rec.get('a'),
               'fan': rec, 'tag': tag}
        state['rows'].append(row)
        done.add(tuple(H))
        flag = "" if conv else "  *** no convergio"
        print(f"  {str(H):>16} {str(hw(H)):>22} {row['c1H']:>5} {len(loci):>5} "
              f"{row['b2']:>3} {mdu:>3} {fmt_pt(betti):<20} {mod:<16} {tag}{flag}")
        save()

    print()
    print("=" * 104)
    print(f"CAMARAS   ({len(state['rows'])} polarizaciones, {time.time()-t0:.1f}s)")
    print("=" * 104)
    rows = [r for r in state['rows'] if r['converged']]
    noconv = [r for r in state['rows'] if not r['converged']]
    print(f"  convergidos {len(rows)}, no convergidos {len(noconv)}")
    print()
    from collections import Counter, defaultdict
    by = defaultdict(list)
    for r in rows:
        by[(r['P_t'], r['moduli'])].append(r)
    for (pt, mod), ms in sorted(by.items(), key=lambda kv: -len(kv[1])):
        print(f"  P_t = {pt:<22} modulo = {mod:<18} #H = {len(ms):<4} "
              f"b2 = {ms[0]['b2']}  #loci = {sorted({m['n_loci'] for m in ms})}")
        print(f"      rangos de H.D_i: ", end="")
        for i in range(e):
            vals = [m['hw'][i] for m in ms]
            print(f"D{i+1}:{min(vals)}-{max(vals)}  ", end="")
        print()
        if ms[0]['fan'].get('ok'):
            print(f"      rayos modulo = {ms[0]['fan']['rays']}  "
                  f"si = {ms[0]['fan']['self_intersections']}")
        elif ms[0].get('reason'):
            print(f"      motivo no recon: {ms[0]['reason']}")
        for m in ms[:3]:
            print(f"      ej H={m['H']} H.D={m['hw']} c1.H={m['c1H']} ({m['tag']})")
        print()
    print(f"  => {len(by)} camara(s)")
    print()
    print(f"  max_delta necesario: {dict(sorted(Counter(r['maxd'] for r in rows).items()))}")
    avals = sorted({r['a'] for r in rows if r.get('a') is not None})
    print(f"  valores de a en F_a: {avals}")
    save()
    print(f"  guardado en {OUT_JSON} / {OUT_CSV}")


if __name__ == "__main__":
    main()

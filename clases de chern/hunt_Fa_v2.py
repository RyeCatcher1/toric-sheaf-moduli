"""
hunt_Fa_v2.py — Busca modulos F_a con a >= 2 sobre bases de muchos rayos,
con superficies construidas CORRECTAMENTE.

EL BUG ANTERIOR
---------------
build_fan_from_rays despeja D1, D2 de las relaciones lineales
    sum_i <e_c, n_i> D_i = 0
asumiendo rays[0] = (1,0) y rays[1] = (0,1), y que los conos son (i, i+1).
Si se reordenan los rayos por angulo (poniendo p.ej. (-1,-1) primero), esa
hipotesis se rompe y la matriz de interseccion sale CORRUPTA: c1^2, la
dimension esperada y la estabilidad quedan todos mal. Sintoma observado:
P_t con huecos, sin termino constante, no palindromicos, grados 16-20 cuando
el filtro pedia grado 4.

LA SOLUCION
-----------
Partir de P2 = [(1,0),(0,1),(-1,-1)] (ya en orden antihorario con los dos
primeros rayos correctos) y hacer blowups SOLO en conos i >= 1. Insertar
n_i + n_{i+1} entre las posiciones i e i+1 preserva:
  - rays[0] = (1,0), rays[1] = (0,1)   (nunca se subdivide ese cono)
  - el orden ciclico antihorario
  - la lisura (det de rayos consecutivos = 1)

DIVISOR AMPLIO
--------------
Siempre existe. Se arrastra por el blowup con la funcion soporte:
psi(n_i) = -a_i, lineal en cada cono, asi que psi(n_i + n_{i+1}) = -a_i - a_{i+1},
o sea pi^*D tiene a_new = a_i + a_{i+1}. Luego D' = m*pi^*D - E, es decir
a_new = m(a_i + a_{i+1}) - 1, y se busca el menor m que lo haga amplio
(condicion D.D_i = a_{i-1} + a_i*s_i + a_{i+1} > 0, con s_i = D_i^2).

LIMITE DE COMPUTO
-----------------
search_stable enumera todas las particiones de rayos activos; el costo va como
sum_j C(e,j)*Bell(j) = Bell(e+1). Bell(10)=115975 (ok), Bell(11)=678570 (lento),
Bell(13)=27e6 (imposible). Por eso: e<=8 con max_delta=2, e=9 con max_delta=1,
e>=10 se saltea. Un negativo en e=9 es menos concluyente que en dP7.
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
from itertools import product as iterproduct, combinations
from collections import Counter

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

OUT_JSON = 'hunt_Fa_v2.json'
OUT_CSV = 'hunt_Fa_v2.csv'
MAX_E = 9
C2_RANGE = (1, 2)
N_H = 2
MAX_CASES_PER_SURFACE = 10


# ============ construccion de superficies ============
def selfints(rays):
    """D_i^2 desde el abanico: n_{i-1} + n_{i+1} = -a_i n_i."""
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


def smooth_oriented(rays):
    n = len(rays)
    if n < 3:
        return False
    return all(rays[i][0] * rays[(i + 1) % n][1]
               - rays[i][1] * rays[(i + 1) % n][0] == 1 for i in range(n))


def ample_a_vector(rays, a=None):
    """Busca a=(a_1..a_e) con D.D_i > 0 para todo i, partiendo de una semilla."""
    e = len(rays)
    s = selfints(rays)
    if s is None:
        return None

    def ok(av):
        return all(av[(i - 1) % e] + av[i] * s[i] + av[(i + 1) % e] > 0
                   for i in range(e))

    if a is not None and ok(a):
        return list(a)
    # escalar la semilla
    if a is not None:
        for m in range(2, 400):
            av = [m * x for x in a]
            # re-restar E en las posiciones que quedaron cortas no aplica aca;
            # simplemente probamos el escalado
            if ok(av):
                return av
    # semillas genericas: a_i = c constante, y a_i crecientes
    for c in range(1, 60):
        av = [c] * e
        if ok(av):
            return av
    # greedy: subir donde falla
    av = [1] * e
    for _ in range(3000):
        bad = [i for i in range(e)
               if av[(i - 1) % e] + av[i] * s[i] + av[(i + 1) % e] <= 0]
        if not bad:
            return av
        for i in bad:
            # subir los vecinos (coeficientes que entran con signo +)
            av[(i - 1) % e] += 1
            av[(i + 1) % e] += 1
    return None


def gen_surfaces(max_e=MAX_E):
    """Blowups desde P2, SOLO en conos i>=1, arrastrando un divisor amplio."""
    P2 = [(1, 0), (0, 1), (-1, -1)]
    a0 = ample_a_vector(P2, [1, 1, 1])
    out = []
    seen = set()

    def rec(rays, a, tag):
        key = tuple(rays)
        if key in seen:
            return
        seen.add(key)
        out.append({'tag': f"{tag}_e{len(rays)}", 'rays': list(rays),
                    'a': list(a), 'si': selfints(rays)})

    def grow(rays, a, tag, mode):
        """mode: 'bal' minimiza lo negativo; 'neg' busca curvas muy negativas."""
        r, av = list(rays), list(a)
        while len(r) < max_e:
            best = None
            for i in range(1, len(r)):          # <-- NUNCA i=0
                cand = r[:i + 1] + [(r[i][0] + r[(i + 1) % len(r)][0],
                                     r[i][1] + r[(i + 1) % len(r)][1])] + r[i + 1:]
                if not smooth_oriented(cand):
                    continue
                s = selfints(cand)
                if s is None:
                    continue
                # divisor: pi^*D tiene a_new = a_i + a_{i+1}, luego -E
                cav = av[:i + 1] + [av[i] + av[(i + 1) % len(av)] - 1] + av[i + 1:]
                cav = ample_a_vector(cand, cav)
                if cav is None:
                    continue
                score = min(s) if mode == 'bal' else -min(s)
                if best is None or score > best[0]:
                    best = (score, cand, cav, s)
            if best is None:
                break
            _, r, av, s = best
            rec(r, av, tag)
        return

    grow(P2, a0, "bal", 'bal')
    grow(P2, a0, "neg", 'neg')
    # tambien desde F_1 y dP5, que ya tienen los dos primeros rayos correctos
    F1 = [(1, 0), (0, 1), (-1, 1), (0, -1)]
    aF1 = ample_a_vector(F1, [1, 1, 1, 1])
    if aF1:
        grow(F1, aF1, "deF1", 'bal')
        grow(F1, aF1, "deF1neg", 'neg')
    dP5 = [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]
    adP5 = ample_a_vector(dP5, [1] * 7)
    if adP5:
        grow(dP5, adP5, "dedP5", 'bal')

    out.sort(key=lambda d: (len(d['rays']), d['tag']))
    return out


# ============ utilidades ============
def make_iv(int_matrix, k):
    def iv(d1, d2):
        return sum(d1[a] * d2[b] * int_matrix[a][b]
                   for a in range(k) for b in range(k))
    return iv


def a_to_pic(a, D_in_basis, k):
    """H = sum a_i D_i  ->  coeficientes en la base de Pic."""
    H = [0] * k
    for i, ai in enumerate(a):
        for j in range(k):
            H[j] += ai * D_in_basis[i][j]
    g = 0
    for c in H:
        g = gcd(g, abs(c))
    return [c // g for c in H] if g > 1 else H


def amples_with_odd(c1, H0, D_in_basis, iv, k, e, want):
    """H amplios con c1.H impar, partiendo de H0 amplio."""
    out = []

    def ample(H):
        return all(iv(H, D_in_basis[i]) > 0 for i in range(e))

    cands = [H0]
    for m in (2, 3):
        cands.append([m * c for c in H0])
    for i in range(k):
        for d in (1, 2, 3, -1):
            h = list(H0); h[i] += d
            cands.append(h)
        for m in (2, 3):
            h = [m * c for c in H0]; h[i] += 1
            cands.append(h)
    for i, j in combinations(range(k), 2):
        for d in (1, 2):
            h = list(H0); h[i] += d; h[j] += d
            cands.append(h)
    for H in cands:
        if any(c <= 0 for c in H):
            continue
        g = 0
        for c in H:
            g = gcd(g, c)
        Hp = [c // g for c in H] if g > 1 else list(H)
        if not ample(Hp) or iv(c1, Hp) % 2 == 0:
            continue
        if Hp not in out:
            out.append(Hp)
        if len(out) >= want:
            break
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
    si = selfints(rays)
    if si is None:
        return {'ok': False, 'reason': 'no es abanico valido'}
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


# ============ estado ============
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
        f.write("surface,e,base_si,c1,c2,H,c1H,n_loci,b2,degmax,P_t,pal,a,moduli\n")
        for r in state['rows']:
            ks = [int(x) for x in r['betti']]
            f.write(f"{r['surface']},{r['e']},\"{r['base_si']}\",\"{r['c1']}\","
                    f"{r['c2']},\"{r['H']}\",{r['c1H']},{r['n_loci']},{r['b2']},"
                    f"{max(ks) if ks else -1},\"{r['P_t']}\",{r['pal']},"
                    f"{r.get('a','')},{r['moduli']}\n")


_stop = {'f': False}


def _sig(s, fr):
    _stop['f'] = True
    print("\n  [Ctrl-C: guardo y salgo]")


try:
    signal.signal(signal.SIGINT, _sig)
except Exception:
    pass


# ============ main ============
def main():
    print("=" * 100)
    print("CAZA de F_a con a>=2  —  superficies construidas y VALIDADAS")
    print("=" * 100)
    surfs = gen_surfaces()
    print(f"  {len(surfs)} superficies generadas (blowups solo en conos i>=1)")
    print(f"  por e: {dict(sorted(Counter(len(d['rays']) for d in surfs).items()))}")
    print()

    # ---- validacion: int_matrix vs geometria ----
    print("  VALIDACION (D_i^2 algebraico vs geometrico):")
    valid = []
    for d in surfs:
        rays, e = d['rays'], len(d['rays'])
        try:
            fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        except AssertionError:
            continue
        k = len(fan.pic_basis)
        iv = make_iv(int_matrix, k)
        alg = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]
        if alg != d['si']:
            print(f"    {d['tag']:<14} *** CORRUPTA: alg={alg} vs geo={d['si']}")
            continue
        # relaciones lineales
        relok = True
        for c in (0, 1):
            tot = [sum(rays[i][c] * D_in_basis[i][j] for i in range(e)) for j in range(k)]
            if any(t != 0 for t in tot):
                relok = False
        if not relok:
            print(f"    {d['tag']:<14} *** relaciones lineales fallan")
            continue
        H0 = a_to_pic(d['a'], D_in_basis, k)
        if not all(iv(H0, D_in_basis[i]) > 0 for i in range(e)):
            H0 = None
        d.update({'D_in_basis': D_in_basis, 'int_matrix': int_matrix,
                  'k': k, 'iv': iv, 'H0': H0, 'fan': fan})
        valid.append(d)
        print(f"    {d['tag']:<14} e={e} k={k} si={d['si']} OK   "
              f"H0={H0}" + ("" if H0 else "  (sin H amplio!)"))
    print()
    print(f"  {len(valid)}/{len(surfs)} superficies validas")
    print()

    # ---- casos ----
    print(f"  {'superficie':<16} {'e':>2} {'c1':<20} {'c2':>2} {'#loci':>5} "
          f"{'b2':>3} {'deg':>3} {'pal':>4} {'P_t':<20} modulo")
    print("  " + "-" * 106)

    found = []
    t0 = time.time()
    for d in valid:
        if _stop['f']:
            break
        rays, e, k = d['rays'], len(d['rays']), d['k']
        iv, D_in_basis = d['iv'], d['D_in_basis']
        if d['H0'] is None:
            continue
        maxd = 2 if e <= 8 else 1

        c1s = []
        for i in range(e):
            c1s.append(list(D_in_basis[i]))
            c1s.append([-c for c in D_in_basis[i]])
        for i in range(k):
            for s in (1, -1):
                v = [0] * k; v[i] = s; c1s.append(v)

        cases = []
        for c1 in c1s:
            sq = iv(c1, c1)
            for c2 in C2_RANGE:
                if 4 * c2 - sq - 3 != 2:
                    continue
                for H in amples_with_odd(c1, d['H0'], D_in_basis, iv, k, e, N_H):
                    cases.append((c1, c2, H))
        # dedup
        seen_c, uc = set(), []
        for c1, c2, H in cases:
            kk = (tuple(c1), c2, tuple(H))
            if kk not in seen_c:
                seen_c.add(kk)
                uc.append((c1, c2, H))
        uc = uc[:MAX_CASES_PER_SURFACE]

        for c1, c2, H in uc:
            if _stop['f']:
                break
            key = (d['tag'], tuple(c1), c2, tuple(H))
            if key in done:
                continue

            # max_delta ADAPTATIVO: subir hasta que P_t sea palindromico.
            # Si P_t no es palindromico o le falta b_0, la busqueda no
            # convergio (falta un fibrado con Delta grande, tipicamente el de
            # n_i=0 que da la celda densa). Techo segun e para no explotar:
            # el costo de search_stable va como (maxd+1)^e * particiones.
            cap = {4: 8, 5: 8, 6: 7, 7: 5, 8: 4, 9: 2}.get(e, 2)
            layers = betti = None
            converged = False
            md_used = None
            for md in range(maxd, cap + 1):
                told = sys.stdout
                sys.stdout = io.StringIO()
                try:
                    L_, b_, expdim, total = precompute_all_loci(
                        rays, H, c1, c2, max_delta=md)
                except Exception:
                    sys.stdout = told
                    break
                finally:
                    sys.stdout = told
                layers, betti, md_used = L_, b_, md
                if is_pal(b_) and b_ and 0 in b_:
                    converged = True
                    break
            if layers is None:
                done.add(key)
                continue

            loci = [en for L in layers for en in L['entries']]
            rec = reconstruct(loci)
            mod = rec['identification'] if rec['ok'] else 'no recon'
            ks = sorted(betti)
            deg = ks[-1] if ks else -1
            row = {'surface': d['tag'], 'e': e, 'base_si': d['si'],
                   'rays': [list(x) for x in rays], 'c1': c1, 'c2': c2, 'H': H,
                   'c1H': iv(c1, H), 'n_loci': len(loci),
                   'betti': {str(x): v for x, v in betti.items()},
                   'P_t': fmt_pt(betti), 'b2': betti.get(2, 0),
                   'pal': is_pal(betti), 'moduli': mod, 'a': rec.get('a'),
                   'max_delta_used': md_used, 'converged': converged,
                   'fan': rec}
            state['rows'].append(row)
            done.add(key)

            mark = ""
            if rec.get('a') is not None and rec['a'] >= 2:
                mark = "   <<<<<< F_a a>=2 !!!"
                found.append(row)
            if not converged:
                mark += f"  *** NO convergio (maxd<={md_used}), descartar ***"
            elif deg != 4:
                mark += f"  *** deg={deg} ***"
            if row['b2'] == 2 or mark:
                print(f"  {d['tag']:<16} {e:>2} {str(c1):<20} {c2:>2} "
                      f"{len(loci):>5} {row['b2']:>3} {deg:>3} "
                      f"{'md' + str(md_used):>4} {fmt_pt(betti):<20} {mod}{mark}")
            save()

    print()
    print("=" * 100)
    print(f"RESULTADO  ({len(state['rows'])} casos, {time.time()-t0:.1f}s)")
    print("=" * 100)
    rows = state['rows']
    if rows:
        degs = Counter(max((int(x) for x in r['betti']), default=-1) for r in rows)
        print(f"  grados de P_t: {dict(sorted(degs.items()))}  "
              f"(deg 4 = dim 2 correcto)")
        print(f"  palindromicos: {Counter(r['pal'] for r in rows)}")
        print()
        print("  tipos de modulo:")
        for kk, v in Counter(r['moduli'] for r in rows).most_common(12):
            print(f"     {kk:<38} {v}")
        print()
        conv = [r for r in rows if r.get('converged')]
        noconv = [r for r in rows if not r.get('converged')]
        print(f"  convergidos (P_t palindromico): {len(conv)}")
        print(f"  NO convergidos (descartar, max_delta insuficiente): {len(noconv)}")
        if noconv:
            print("     no convergidos por superficie:")
            for kk, v in Counter(r['surface'] for r in noconv).most_common(8):
                print(f"        {kk}: {v}")
        print()
        avals = sorted({r['a'] for r in conv if r.get('a') is not None})
        print(f"  valores de a en F_a (SOLO convergidos): {avals}")
        if any(a >= 2 for a in avals):
            print(f"  ==> HAY F_a con a>=2: {[a for a in avals if a >= 2]}")
            for r in conv:
                if r.get('a') is not None and r['a'] >= 2:
                    print(f"      {r['surface']} e={r['e']} si={r['base_si']}")
                    print(f"        c1={r['c1']} c2={r['c2']} H={r['H']} "
                          f"maxd={r['max_delta_used']} -> F_{r['a']}")
        else:
            print("  ==> NO: solo F_0 y F_1.")
        print()
        print("  por numero de rayos de la base:")
        bye = {}
        for r in rows:
            bye.setdefault(r['e'], []).append(r)
        for ee, ms in sorted(bye.items()):
            print(f"     e={ee}: {len(ms)} casos, b2 in {sorted({m['b2'] for m in ms})}, "
                  f"modulos {sorted({m['moduli'] for m in ms})[:5]}")
    save()
    print()
    print(f"  guardado en {OUT_JSON} / {OUT_CSV}")


if __name__ == "__main__":
    main()

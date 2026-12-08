"""
hunt_Fa_bigbase.py — Busca modulos que sean F_a con a >= 2, usando superficies
base de 7..12 rayos.

Idea: el modulo es una Hirzebruch solo si tiene 4 puntos fijos (b_2 = 2).
Empiricamente b_2(modulo) = e - 3, asi que con e grande lo normal es b_2 grande;
pero hay c1 EXCEPCIONALES que bajan el conteo (en dP5 vimos c1=[-1,-1,0,0,0]
dando b_2 = 2 -> F_1). Esos son los candidatos.

Para que sea rapido:
  - max_delta chico (2 para e<=8, 1 para e>=9): search_stable enumera todas las
    particiones de rayos activos y Bell(e) explota.
  - c1 DISPERSOS (±D_i y pares ±D_i±D_j), no todo el reticulado.
  - pocas polarizaciones, solo c1.H impar.
  - orden por e creciente y guardado incremental: hay resultados desde el minuto 1.

Salida: hunt_Fa_bigbase.json / .csv, reescritos tras cada caso.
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

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

OUT_JSON = 'hunt_Fa_bigbase.json'
OUT_CSV = 'hunt_Fa_bigbase.csv'
C2_RANGE = (1, 2)
N_H = 2                 # polarizaciones por (c1,c2)
MAX_CASES_PER_SURFACE = 14


# ---------------- generar superficies toricas lisas ----------------
def blowup(rays, i):
    """Inserta el rayo n_i + n_{i+1} entre las posiciones i e i+1."""
    n = len(rays)
    a, b = rays[i], rays[(i + 1) % n]
    new = (a[0] + b[0], a[1] + b[1])
    return rays[:i + 1] + [new] + rays[i + 1:]


def smooth_complete(rays):
    n = len(rays)
    if n < 3:
        return False
    for i in range(n):
        a, b = rays[i], rays[(i + 1) % n]
        if abs(a[0] * b[1] - a[1] * b[0]) != 1:
            return False
    return True


def has_ample(rays, D_in_basis, iv, k, e, limit=4):
    """Hay H amplio con coeficientes en 1..limit?"""
    for co in iterproduct(range(1, limit + 1), repeat=k):
        H = list(co)
        if all(iv(H, D_in_basis[i]) > 0 for i in range(e)):
            return True
    return False


def gen_surfaces():
    """Genera superficies de 7..12 rayos con CONO AMPLIO ANCHO.

    Clave: blowups ENCADENADOS (siempre en la misma posicion) dan curvas de
    autointerseccion muy negativa (-11, -19, -29...) y cono amplio degenerado,
    sin ningun H amplio de coeficientes chicos. Por eso hay que DISTRIBUIR los
    blowups: se elige en cada paso el cono que mantiene las autointersecciones
    lo mas cerca de 0 posible.
    """
    P2 = [(1, 0), (0, 1), (-1, -1)]
    out = []
    seen = set()

    def selfints(rays):
        n = len(rays)
        si = []
        for i in range(n):
            pr, cu, nx = rays[(i - 1) % n], rays[i], rays[(i + 1) % n]
            sx, sy = pr[0] + nx[0], pr[1] + nx[1]
            if cu[0] != 0:
                if sx % cu[0]:
                    return None
                si.append(-sx // cu[0])
            else:
                if sy % cu[1]:
                    return None
                si.append(-sy // cu[1])
        return si

    def reg(rays, tag):
        if not (7 <= len(rays) <= 12) or not smooth_complete(rays):
            return
        key = tuple(sorted(rays))
        if key in seen:
            return
        # filtrar: descartar si tiene curvas demasiado negativas
        si = selfints(rays)
        if si is None or min(si) < -3:
            return
        seen.add(key)
        out.append((f"e{len(rays)}_{tag}", list(rays)))

    def grow_balanced(start, tag, target=12):
        """Blowup eligiendo el cono que minimiza la autointerseccion mas negativa."""
        r = list(start)
        while len(r) < target:
            best, best_score = None, None
            for i in range(len(r)):
                cand = blowup(r, i)
                if not smooth_complete(cand):
                    continue
                si = selfints(cand)
                if si is None:
                    continue
                score = (min(si), -sum(1 for s in si if s == -1))
                if best_score is None or score > best_score:
                    best, best_score = cand, score
            if best is None:
                break
            r = best
            reg(r, tag)

    grow_balanced(P2, "balanceado")
    for a in (1, 2):
        grow_balanced([(1, 0), (0, 1), (-1, a), (0, -1)], f"deF{a}bal")

    # tambien: los del Pezzo toricos clasicos extendidos
    dP5 = [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]
    reg(dP5, "dP5")
    grow_balanced(dP5, "desdeDP5")

    out.sort(key=lambda t: (len(t[1]), t[0]))
    return out


def make_iv(int_matrix, k):
    def iv(d1, d2):
        return sum(d1[a] * d2[b] * int_matrix[a][b]
                   for a in range(k) for b in range(k))
    return iv


def sparse_c1s(k):
    """c1 dispersos: +-e_i, +-e_i+-e_j, y +-2e_i."""
    out = []
    for i in range(k):
        for s in (1, -1):
            v = [0] * k
            v[i] = s
            out.append(v)
            v2 = [0] * k
            v2[i] = 2 * s
            out.append(v2)
    for i, j in combinations(range(k), 2):
        for si in (1, -1):
            for sj in (1, -1):
                v = [0] * k
                v[i] = si
                v[j] = sj
                out.append(v)
    return out


def ample_Hs_for(c1, D_in_basis, iv, k, e, want):
    """Polarizaciones amplias CON c1.H impar. Perturba -K hasta lograr la
    paridad correcta (es lo que fallaba antes: -K daba c1.H par siempre)."""
    negK = [sum(D_in_basis[i][j] for i in range(e)) for j in range(k)]
    cands = [negK, [2 * c for c in negK], [3 * c for c in negK]]
    # perturbaciones de una y dos coordenadas
    for i in range(k):
        for d in (1, 2, 3):
            h = list(negK); h[i] += d; cands.append(h)
            h = [2 * c for c in negK]; h[i] += d; cands.append(h)
    for i in range(k):
        for j in range(k):
            if i >= j:
                continue
            for d in (1, 2):
                h = list(negK); h[i] += d; h[j] += d; cands.append(h)
    out = []
    for H in cands:
        if any(c <= 0 for c in H):
            continue
        g = 0
        for c in H:
            g = gcd(g, c)
        Hp = [c // g for c in H] if g > 1 else list(H)
        if not all(iv(Hp, D_in_basis[i]) > 0 for i in range(e)):
            continue
        if iv(c1, Hp) % 2 == 0:
            continue
        if Hp not in out:
            out.append(Hp)
        if len(out) >= want:
            return out
    # fuerza bruta si -K y sus perturbaciones no alcanzaron
    for co in iterproduct(range(1, 5), repeat=k):
        H = list(co)
        if not all(iv(H, D_in_basis[i]) > 0 for i in range(e)):
            continue
        if iv(c1, H) % 2 == 0:
            continue
        if H not in out:
            out.append(H)
        if len(out) >= want:
            break
    return out


def fmt_pt(b):
    if not b:
        return "0"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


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
    return {'ok': True, 'rays': [list(r) for r in rays],
            'self_intersections': si, 'identification': ident,
            'a': a_val, 'n_rays': n}


# ---------------- estado ----------------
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
        f.write("surface,e,c1,c2,H,c1H,n_loci,b2,P_t,n_rays_moduli,a,moduli\n")
        for r in state['rows']:
            f.write(f"{r['surface']},{r['e']},\"{r['c1']}\",{r['c2']},\"{r['H']}\","
                    f"{r['c1H']},{r['n_loci']},{r['b2']},\"{r['P_t']}\","
                    f"{r.get('n_rays_moduli','')},{r.get('a','')},{r['moduli']}\n")


_stop = {'f': False}


def _sig(s, fr):
    _stop['f'] = True
    print("\n  [Ctrl-C: guardo y salgo]")


try:
    signal.signal(signal.SIGINT, _sig)
except Exception:
    pass


def main():
    surfs = gen_surfaces()
    print("=" * 100)
    print("CAZA de modulos F_a con a >= 2, usando bases de 7..12 rayos")
    print("=" * 100)
    from collections import Counter
    print(f"  {len(surfs)} superficies generadas: "
          f"{dict(sorted(Counter(len(r) for _, r in surfs).items()))}")
    print(f"  max_delta: 2 si e<=8, 1 si e>=9  (Bell(e) explota)")
    print(f"  solo c1.H impar, c1 dispersos, {N_H} polarizaciones por caso")
    print(f"  guardado incremental en {OUT_JSON} / {OUT_CSV}")
    print()
    print(f"  {'superficie':<18} {'e':>2} {'c1':<22} {'c2':>2} {'#loci':>5} "
          f"{'b2':>3} {'P_t':<18} modulo")
    print("  " + "-" * 98)

    found_a2 = []
    t0 = time.time()
    for sname, rays in surfs:
        if _stop['f']:
            break
        e = len(rays)
        maxd = 2 if e <= 8 else 1
        try:
            fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        except AssertionError:
            continue
        k = len(fan.pic_basis)
        iv = make_iv(int_matrix, k)

        if not has_ample(rays, D_in_basis, iv, k, e, limit=4):
            print(f"  {sname:<18} {e:>2}  (sin H amplio de coefs 1..4, salteo)")
            continue

        # candidatos c1: dispersos en base de Pic MAS las clases de los D_i
        # (una (-1)-curva D_i tiene D_i^2 = -1, justo lo que hace falta para c2=1)
        c1_cands = sparse_c1s(k)
        for i in range(e):
            c1_cands.append(list(D_in_basis[i]))
            c1_cands.append([-c for c in D_in_basis[i]])

        cases = []
        for c1 in c1_cands:
            c1sq = iv(c1, c1)
            for c2 in C2_RANGE:
                if 4 * c2 - c1sq - 3 != 2:
                    continue
                for H in ample_Hs_for(c1, D_in_basis, iv, k, e, N_H):
                    cases.append((c1, c2, H))
        cases = cases[:MAX_CASES_PER_SURFACE]
        if not cases:
            continue

        for c1, c2, H in cases:
            if _stop['f']:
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
                done.add(key)
                continue
            finally:
                sys.stdout = told

            loci = [en for L in layers for en in L['entries']]
            rec = reconstruct_fan(loci)
            mod = rec['identification'] if rec['ok'] else 'no recon'
            row = {'surface': sname, 'e': e, 'rays': [list(r) for r in rays],
                   'c1': c1, 'c2': c2, 'H': H, 'c1H': iv(c1, H),
                   'n_loci': total, 'b2': betti.get(2, 0),
                   'P_t': fmt_pt(betti), 'moduli': mod,
                   'n_rays_moduli': rec.get('n_rays'), 'a': rec.get('a'),
                   'fan': rec}
            state['rows'].append(row)
            done.add(key)

            mark = ""
            if rec.get('a') is not None and rec['a'] >= 2:
                mark = "   <<<<<< F_a con a>=2 !!!"
                found_a2.append(row)
            if row['b2'] == 2 or mark:
                print(f"  {sname:<18} {e:>2} {str(c1):<22} {c2:>2} {total:>5} "
                      f"{row['b2']:>3} {row['P_t']:<18} {mod}{mark}")
            save()

    print()
    print("=" * 100)
    print(f"RESULTADO   ({len(state['rows'])} casos, {time.time()-t0:.1f}s)")
    print("=" * 100)
    from collections import Counter
    print()
    print("  tipos de modulo:")
    for kk, v in Counter(r['moduli'] for r in state['rows']).most_common(15):
        print(f"     {kk:<40} {v}")
    print()
    avals = sorted({r['a'] for r in state['rows'] if r.get('a') is not None})
    print(f"  valores de a en modulos F_a: {avals}")
    if any(a >= 2 for a in avals):
        print(f"  ==> SI hay F_a con a>=2: {[a for a in avals if a>=2]}")
        for r in state['rows']:
            if r.get('a') is not None and r['a'] >= 2:
                print(f"      {r['surface']} (e={r['e']}) c1={r['c1']} c2={r['c2']} "
                      f"H={r['H']} -> F_{r['a']}")
    else:
        print("  ==> NO. Solo F_0 y F_1 otra vez.")
    print()
    print("  b_2 observados por numero de rayos de la base:")
    byе = {}
    for r in state['rows']:
        byе.setdefault(r['e'], []).append(r)
    for ee, ms in sorted(byе.items()):
        print(f"     e={ee}: b2 in {sorted({m['b2'] for m in ms})}, "
              f"#casos={len(ms)}, modulos={sorted({m['moduli'] for m in ms})[:4]}")
    save()
    print()
    print(f"  guardado en {OUT_JSON} / {OUT_CSV}")


if __name__ == "__main__":
    main()

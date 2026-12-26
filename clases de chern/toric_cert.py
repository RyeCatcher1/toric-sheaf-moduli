"""
toric_cert.py — Modulo comun: certificado de toricidad + reconstruccion del
abanico del moduli, y busqueda de casos de dimension 2.

CERTIFICADO (ver justificacion):
  Si todos los loci fijos son aislados (n0 = 0) y en cada uno los dos pesos
  tangentes w1,w2 tienen det(w1,w2) = +-1, entonces por linearizacion de
  Bialynicki-Birula el moduli tiene una orbita densa de T con estabilizador
  trivial, luego es una superficie torica lisa con toro T.
  Los rayos del cono en ese punto son las COLUMNAS de W^{-1}, W = [w1; w2].
"""

import sys, os, io, contextlib
from math import gcd, atan2
from fractions import Fraction
from itertools import product as iterproduct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci


# ---------------- geometria de la base ----------------
def surface_data(rays):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e, k = len(rays), len(fan.pic_basis)

    def iv(a, b):
        return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))

    return {'fan': fan, 'D': D_in_basis, 'M': int_matrix, 'e': e, 'k': k,
            'iv': iv, 'rays': list(rays),
            'si': [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]}


def selfints(rr):
    """Autointersecciones de un abanico dado por rayos en orden ciclico."""
    n = len(rr)
    out = []
    for i in range(n):
        pr, cu, nx = rr[(i - 1) % n], rr[i], rr[(i + 1) % n]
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
    """Rayos del cono = columnas de W^{-1}. None si det != +-1."""
    a, b = w1
    c, d = w2
    det = a * d - b * c
    if det not in (1, -1):
        return None, det
    return ((d // det, (-c) // det), ((-b) // det, a // det)), det


# ---------- reticulo efectivo de caracteres ----------
def lattice_basis_2d(vs):
    """Base de Hermite del subreticulo de Z^2 generado por los vectores vs.
    Devuelve [[b11,b12],[b21,b22]] (triangular superior) o None si rango < 2."""
    rows = [[int(v[0]), int(v[1])] for v in vs if any(v)]
    if not rows:
        return None
    # eliminar la primera columna via Euclides extendido entre pares de filas
    piv = None
    for r in rows:
        if r[0] == 0:
            continue
        if piv is None:
            piv = r[:]
            continue
        a, b = piv[0], r[0]
        while b:
            q = a // b
            piv, r = r, [piv[i] - q * r[i] for i in range(2)]
            a, b = piv[0], r[0]
        if r[1]:
            rows.append(r)
    rest = [r for r in rows if r is not piv]
    if piv is None:
        # todos con primera coordenada 0 -> rango 1
        return None
    if piv[0] < 0:
        piv = [-piv[0], -piv[1]]
    # segunda fila: gcd de las segundas coordenadas de lo que queda
    g = 0
    for r in rows:
        if r[0] == 0:
            g = gcd(g, abs(r[1]))
    # tambien las combinaciones que anulan la primera coordenada
    for r in rows:
        if r[0] != 0 and r is not piv:
            # r*piv0 - piv*r0 tiene primera coordenada 0
            g = gcd(g, abs(r[1] * piv[0] - piv[1] * r[0]))
    if g == 0:
        return None
    b2 = [0, g]
    piv[1] %= g
    return [piv, b2]


def in_basis(w, B):
    """Coordenadas enteras de w en la base B (2x2). None si no es entero."""
    (b11, b12), (b21, b22) = B
    det = b11 * b22 - b12 * b21
    if det == 0:
        return None
    x_num = w[0] * b22 - w[1] * b21
    y_num = -w[0] * b12 + w[1] * b11
    if x_num % det or y_num % det:
        return None
    return (x_num // det, y_num // det)


# ---------- eleccion de H dentro de una camara ----------
def sign_vec(H, walls):
    """Vector de signos de H respecto de una lista de funcionales."""
    out = []
    for f in walls:
        s = sum(f[j] * H[j] for j in range(len(f)))
        out.append(1 if s > 0 else (-1 if s < 0 else 0))
    return tuple(out)


def find_H_odd(H0, walls, c1, iv, max_scale=4096):
    """Devuelve H entero en el INTERIOR de la misma camara que H0 con c1.H impar.

    POR QUE EXISTE SIEMPRE (salvo que c1 sea 2-divisible en Pic X):
      La camara es un cono ABIERTO racional de dimension completa k. Si H0 esta
      en su interior y v es cualquier vector fijo, entonces para t >> 0 el punto
      t*H0 + v sigue en el interior (las desigualdades estrictas f.H0 > 0 se
      escalan con t y dominan al termino fijo f.v). Ademas
          c1.(t*H0 + v) = t*(c1.H0) + c1.v
      y con c1.H0 par y c1.v impar el resultado es IMPAR para todo t.
      Luego basta que exista v en Pic(X) con c1.v impar, es decir que el
      funcional Pic(X) -> Z/2, L |-> c1.L, no sea identicamente cero.
      Como la forma de interseccion de una superficie torica lisa completa es
      UNIMODULAR (dualidad de Poincare), ese funcional se anula si y solo si
      c1 ∈ 2*Pic(X).
      => si c1 NO es divisible por 2 en Pic(X), TODA camara contiene H con
         c1.H impar.  (Basta tomar v en la base con c1.v impar y t grande.)
    (walls debe incluir las facetas del cono amplio, asi la amplitud queda
     forzada por el propio vector de signos.)"""
    H0 = [int(h) for h in H0]
    k = len(H0)
    if iv(c1, H0) % 2:
        return H0
    # v = vector de la base con c1.v impar; si no hay, es imposible
    v = None
    for i in range(k):
        ei = [1 if j == i else 0 for j in range(k)]
        if iv(c1, ei) % 2:
            v = ei
            break
    if v is None:
        return None                      # c1 ∈ 2*Pic(X)
    sv0 = sign_vec(H0, walls)
    # t*H0 + v con t creciente: para t >> 0 cae en la misma camara
    t = 1
    while t <= max_scale:
        H = [t * H0[j] + v[j] for j in range(k)]
        assert iv(c1, H) % 2 == 1
        if sign_vec(H, walls) == sv0:
            return H
        t *= 2
    return None


def certify_and_identify(loci):
    """Aplica el certificado de toricidad y devuelve el tipo de superficie.

    Fundamento (ver justificacion detallada en JUSTIFICACION_TORICIDAD):
      El subgrupo K de T que actua trivialmente en M esta determinado por los
      pesos tangentes en UN solo punto fijo: por linearizacion de
      Bialynicki-Birula, si t mata todos los pesos en p entonces t actua
      trivialmente en un entorno de p, luego en todo M. Por lo tanto
        |K| = [M_lattice : <w1,w2>] = |det(w1,w2)|
      es el MISMO en todos los puntos fijos. Eso da un test de consistencia.
      T actua fielmente <=> det = +-1, y entonces M es torica lisa.
    """
    if not loci:
        return {'ok': False, 'reason': 'vacio', 'ident': 'vacio'}
    # (a) todos los puntos fijos aislados
    bad = [l for l in loci if l['n_zero'] != 0]
    if bad:
        return {'ok': False, 'reason': f'{len(bad)} loci con n0>0',
                'ident': 'no aislados'}
    # (b) dos pesos por punto, con det = +-1  -> certificado
    cones, dets = [], []
    for l in loci:
        ws = weights_of(l['ext1_weights'])
        if len(ws) != 2:
            # dim del espacio tangente != 2 => M no es lisa de dim 2 ahi
            return {'ok': False, 'reason': f'{len(ws)} pesos (tangente != 2)',
                    'ident': 'no liso'}
        rr, det = dual_rays(ws[0], ws[1])
        dets.append(det)
        if rr is None:
            return {'ok': False, 'reason': f'det={det} (no unimodular)',
                    'ident': f'no fiel/singular (indice {abs(det)})'}
        cones.append(rr)
    # (b') |det| debe ser constante: es el orden del subgrupo que actua trivial
    if len({abs(d) for d in dets}) != 1:
        return {'ok': False,
                'reason': f'|det| no constante: {[abs(d) for d in dets]} '
                          f'(INCONSISTENTE, revisar el calculo)',
                'ident': 'inconsistente'}
    # (c) el abanico debe ser completo y liso
    rr = sorted({x for c in cones for x in c}, key=lambda v: atan2(v[1], v[0]))
    n = len(rr)
    if n != len(loci):
        return {'ok': False, 'reason': f'{n} rayos vs {len(loci)} puntos',
                'ident': '?'}
    for i in range(n):
        p, q = rr[i], rr[(i + 1) % n]
        if abs(p[0] * q[1] - p[1] * q[0]) != 1:
            return {'ok': False, 'reason': 'abanico no completo', 'ident': '?'}
    if {frozenset(c) for c in cones} != {frozenset((rr[i], rr[(i + 1) % n]))
                                        for i in range(n)}:
        return {'ok': False, 'reason': 'conos != adyacentes', 'ident': '?'}
    si = selfints(rr)
    if si is None:
        return {'ok': False, 'reason': 'autointersecciones no enteras', 'ident': '?'}
    # (d) nombre
    a_val = None
    if n == 3:
        ident = 'P^2'
    elif n == 4:
        if all(s == 0 for s in si):
            ident, a_val = 'F_0', 0
        else:
            neg = [s for s in si if s < 0]
            if len(neg) == 1:
                a_val = -neg[0]
                ident = f'F_{a_val}'
            else:
                ident = f'4r si={si}'
    else:
        ident = f'{n}r si={si}'
    return {'ok': True, 'rays': [list(x) for x in rr], 'si': si,
            'ident': ident, 'a': a_val, 'n_rays': n, 'dets': dets}


def fmt_pt(b):
    if not b:
        return 'vacio'
    return ' + '.join(str(b[d]) if d == 0 else (f't^{d}' if b[d] == 1 else f'{b[d]}t^{d}')
                      for d in sorted(b))


def is_pal(b):
    if not b:
        return True
    ks = sorted(b)
    mx = ks[-1]
    return all(b.get(d, 0) == b.get(mx - d, 0) for d in ks)



# ---------------------------------------------------------------------------
#  De ESTRATOS a COMPONENTES CONEXAS
# ---------------------------------------------------------------------------
def component_structure(rays, H, loci):
    """Clasifica cada estrato enumerado y resume las componentes conexas.

    La enumeracion de Klyachko-Kool produce ESTRATOS, no componentes conexas
    del locus fijo, y la formula de Bialynicki-Birula

        P_t(Mbar) = sum_alpha t^{2 n_+(alpha)} P_t(F_alpha)

    suma sobre COMPONENTES.  Varios estratos caen en la misma F_alpha, asi que
    llamarlos todos "puntos fijos" sobrecuenta.

    EL CRITERIO.  Un estrato es el generico (abierto denso) de su componente
    exactamente cuando su libertad continua total coincide con la dimension de
    la componente:

        max(b - 3, 0)  +  n_free   ==   n_0        ( = dim F_alpha )

    Las b rectas del patron se mueven en (P^1)^b //_w PGL_2, de dimension b-3;
    la torsion aporta n_free rectas de Hecke libres; y n_0, el numero de pesos
    NULOS de Ext^1, es dim F_alpha, porque
    T_{[E]}F_alpha = (T_{[E]}Mbar)^T = Ext^1(E,E)^T.

    POR QUE LOS DEMAS SON BORDE.  Un patron mas grueso (dos bloques fundidos)
    es un LIMITE del mas fino: se obtiene haciendo colisionar dos rectas.  Luego
    vive en la CLAUSURA del estrato generico, o sea en la MISMA componente
    conexa, ya contada.  Senal necesaria de que dos estratos comparten
    componente: n_+, n_0 y el multiconjunto entero de pesos de Ext^1 coinciden,
    porque son localmente constantes en F_alpha.

    Y la estabilidad GIT predice CUALES colisiones existen: con pesos
    w_i = sum_{rho in bloque i} (H . D_rho) Delta_rho  y  W = sum w_i, una
    colision S es estable si 2 w(S) <= W (ademas los rayos que colisionan han
    de ser NO adyacentes en el abanico: si dos adyacentes comparten recta,
    cambia la contribucion local a c_2 y el haz degenerado cae en OTRO moduli).

    Devuelve un dict con
        roles          : por estrato, {'role', 'b', 'n_free', 'rule_lhs'}
        n_isolated     : estratos con n_0 = 0 (puntos fijos de verdad)
        n_components   : componentes de dimension positiva
        n_boundary     : estratos de borde descartados
        components     : detalle de cada componente positivo-dimensional
        HD             : [H . D_rho]
        bb_betti       : P_t reensamblado desde los estratos, como control
        bb_agrees      : si coincide con el betti que ya venia
    """
    from betti_bb import HD_of, assemble_entries, betti_dict, n_free_of
    from betti_corrected import _blocks

    HD = HD_of(rays, H)
    rec = []
    for en in loci:
        nz = en['n_zero']
        nf = n_free_of(en)
        bl = [sorted(b) for b in (_blocks(en['pattern']) or []) if b]
        nb = len(bl)
        lhs = max(nb - 3, 0) + nf
        role = ('punto' if nz == 0 else
                'generico' if lhs == nz else 'borde')
        rec.append({'role': role, 'b': nb, 'n_free': nf, 'rule_lhs': lhs,
                    'blocks': bl, 'A': tuple(en['A']),
                    'Delta': tuple(en['deltas']),
                    'n_plus': en['n_plus'], 'n_zero': nz})

    kept = [i for i, r in enumerate(rec) if r['role'] == 'generico']
    disc = [i for i, r in enumerate(rec) if r['role'] == 'borde']

    pred = {i: predicted_boundary(rec[i], HD) for i in kept}
    own = {i: frozenset(frozenset(b) for b in rec[i]['blocks']) for i in kept}
    by_ad = {}
    for i in kept:
        by_ad.setdefault((rec[i]['A'], rec[i]['Delta']), []).append(i)

    # asignar cada estrato de borde a su componente
    for j in disc:
        g = rec[j]
        gk = frozenset(frozenset(b) for b in g['blocks'])
        cands = []
        for i in by_ad.get((g['A'], g['Delta']), ()):
            f = rec[i]
            is_line = (gk in pred[i]) and g['n_free'] == f['n_free']
            is_hecke = ((gk in pred[i] or gk == own[i])
                        and g['n_free'] < f['n_free'])
            if not (is_line or is_hecke):
                continue
            if (f['n_plus'], f['n_zero']) != (g['n_plus'], g['n_zero']):
                continue      # n_+, n_0 son localmente constantes: no puede ser
            cands.append((i, 'line' if is_line else 'hecke'))
        g['parents'] = [i for i, _ in cands]
        g['parent_kind'] = [k for _, k in cands]

    P, comps, n_iso, n_bord = assemble_entries(loci, HD)
    # comps sale en el mismo orden en que assemble_entries recorre loci, que es
    # el de `kept`; se etiquetan F1, F2, ...
    label_of = {idx: f"F{n}" for n, idx in enumerate(kept, 1)}

    roles = []
    for i, r in enumerate(rec):
        out_r = {'role': r['role'], 'b': r['b'], 'n_free': r['n_free'],
                 'rule_lhs': r['rule_lhs']}
        if r['role'] == 'generico':
            out_r['comp'] = label_of[i]
            out_r['comp_sure'] = True
        elif r['role'] == 'borde':
            ps = r.get('parents') or []
            if len(ps) == 1:
                out_r['comp'] = label_of[ps[0]]
                out_r['comp_sure'] = True
            elif len(ps) > 1:
                out_r['comp'] = "|".join(label_of[p] for p in ps)
                out_r['comp_sure'] = False      # varias candidatas
            else:
                out_r['comp'] = None            # huerfano: no deberia pasar
                out_r['comp_sure'] = False
            out_r['parent_kind'] = r.get('parent_kind') or []
        else:
            out_r['comp'] = None
            out_r['comp_sure'] = True
        roles.append(out_r)

    members = {label_of[i]: {'generic': i, 'boundary': []} for i in kept}
    orphans, ambiguous = [], []
    for j in disc:
        ps = rec[j].get('parents') or []
        if len(ps) == 1:
            members[label_of[ps[0]]]['boundary'].append(j)
        elif not ps:
            orphans.append(j)
        else:
            # El estrato es borde predicho de VARIAS componentes con el mismo
            # (A, Delta, n_+, n_0): localmente no se puede decidir.  La
            # asignacion global correcta es un EMPAREJAMIENTO bipartito (cada
            # componente tiene que ver su borde predicho lleno exactamente),
            # que es lo que hace el test T5 de verify_bb.py.  Aqui se REPORTA
            # la ambiguedad en vez de elegir una al azar.
            ambiguous.append({'stratum': j,
                              'candidates': [label_of[p] for p in ps]})

    comp_out = []
    for n, (c, i) in enumerate(zip(comps, kept), 1):
        lab = label_of[i]
        comp_out.append({
            'label': lab, 'd': c[0], 'n_plus': c[1], 'dim': c[2], 'b': c[3],
            # n_free se recupera de la propia igualdad:
            #   max(b-3,0) + n_free = n_0  =>  n_free = n_0 - max(b-3,0)
            'n_free': c[2] - max(c[3] - 3, 0),
            'w': [int(x) for x in c[4]], 'how': c[5], 'pattern': str(c[6]),
            'generic_stratum': i,
            'boundary_strata': members[lab]['boundary'],
            })

    return {
        'roles': roles,
        'HD': [int(x) for x in HD],
        'n_isolated': n_iso,
        'n_components': len(comps),
        'n_boundary': n_bord,
        'n_orphans': len(orphans),
        'n_ambiguous': len(ambiguous),
        'ambiguous': ambiguous,
        'components': comp_out,
        'bb_betti': betti_dict(P),
        }


def predicted_boundary(f, HD):
    """Los engrosamientos GIT-ESTABLES del patron de una componente.

    F_alpha = (P^1)^b //_w PGL_2.  Sus estratos de borde son las colisiones
    estables: se funden subconjuntos disjuntos S de los b bloques, y cada S
    solo vale si  2 w(S) <= W  (si no, esa colision es inestable y
    simplemente no es un punto de F_alpha); han de sobrevivir >= 3 bloques.
    Con c1.H impar no hay semiestables estrictos, asi que 2 w(S) = W no pasa
    nunca y de cada par complementario exactamente un lado es estable."""
    blocks = [frozenset(b) for b in f['blocks']]
    w = [sum(HD[i] * f['Delta'][i] for i in b) for b in blocks]
    W = sum(w)
    out = set()
    nb = len(blocks)

    def rec_(idx, cur, curw):
        if idx == nb:
            if 3 <= len(cur) < nb:
                out.add(frozenset(
                    frozenset().union(*[blocks[t] for t in grp]) for grp in cur))
            return
        for gi in range(len(cur)):
            nw = curw[gi] + w[idx]
            if 2 * nw <= W:
                cur[gi].append(idx)
                curw[gi] += w[idx]
                rec_(idx + 1, cur, curw)
                cur[gi].pop()
                curw[gi] -= w[idx]
        cur.append([idx])
        curw.append(w[idx])
        rec_(idx + 1, cur, curw)
        cur.pop()
        curw.pop()

    rec_(0, [], [])
    return out


def run_case(rays, H, c1, c2, md_min=3, md_max=6, mode=None):
    """Calcula Betti subiendo max_delta hasta que P_t sea palindromico con b0>=1.
    Devuelve dict con betti, loci, certificado y convergencia.

    mode=None es ese criterio original (un vacio se acepta con md_min).  Con
    mode="bound" | "converge" | "fixed" decide loci_cache.get_loci_mode y el
    resultado lleva out["stop"] (effective_bound.stop_line)."""
    layers = betti = stop = None
    conv, mdu = False, None
    if mode is not None:
        from loci_cache import get_loci_mode
        with contextlib.redirect_stdout(io.StringIO()):
            dat = get_loci_mode(rays, H, c1, c2, mode, md_min, md_max)
        layers, betti, stop = dat['layers'], dat['betti'], dat['stop']
        conv, mdu = dat['saturated'], dat['meta']['max_delta']
    for md in range(md_min, md_max + 1) if mode is None else ():
        old = sys.stdout
        sys.stdout = io.StringIO()
        try:
            L_, b_, expdim, tot = precompute_all_loci(rays, H, c1, c2, max_delta=md)
        except Exception:
            sys.stdout = old
            break
        finally:
            sys.stdout = old
        layers, betti, mdu = L_, b_, md
        if is_pal(b_) and b_ and 0 in b_:
            conv = True
            break
        if not b_:          # vacio: no tiene sentido subir mas si ya es estable
            conv = True
            break
    if layers is None:
        return None
    loci = [en for L in layers for en in L['entries']]
    cert = certify_and_identify(loci)
    comp = component_structure(rays, H, loci)
    out = {'betti': betti, 'P_t': fmt_pt(betti), 'b2': betti.get(2, 0),
           'chi': sum(betti.values()), 'pal': is_pal(betti),
           'n_loci': len(loci), 'maxd': mdu, 'converged': conv,
           'cert': cert, 'ident': cert['ident'],
           'loci': [dict({'A': list(en['A']), 'deltas': list(en['deltas']),
                          'pattern': str(en['pattern']),
                          'pesos': [list(w)
                                    for w in weights_of(en['ext1_weights'])],
                          'n_i': en['n_i'], 'n_zero': en['n_zero']},
                         **role)
                    for en, role in zip(loci, comp['roles'])]}
    # claves NUEVAS (aditivas: no se toca ninguna de las de arriba)
    out.update({k: v for k, v in comp.items() if k != 'roles'})
    if stop is not None:
        out['stop'] = stop
    return out


# ---------------- polarizaciones ----------------
def prim(v):
    g = 0
    for c in v:
        g = gcd(g, abs(int(c)))
    return [int(c) // g for c in v] if g > 1 else [int(c) for c in v]


def ample_odd_Hs(sd, c1, want=3, limit=8):
    """H amplios con c1.H impar, coeficientes chicos."""
    D, iv, e, k = sd['D'], sd['iv'], sd['e'], sd['k']
    out = []
    for s in range(1, limit + 1):
        for co in iterproduct(range(1, s + 1), repeat=k):
            if max(co) != s:
                continue
            H = list(co)
            if not all(iv(H, D[i]) > 0 for i in range(e)):
                continue
            if iv(c1, H) % 2 == 0:
                continue
            Hp = prim(H)
            if Hp not in out:
                out.append(Hp)
            if len(out) >= want:
                return out
    return out

"""
fast_arith.py -- aritmetica entera exacta para los dos cuellos de botella de
la enumeracion de loci fijos (precompute_all_loci):

  1. EXT^1 por la formula de traza de Klyachko,

        Ext^1  =  1  -  sum_sigma  E_sigma(t) E_sigma(1/t) / d_sigma(t),
        d_sigma = (1 - t^{-o1}) (1 - t^{-o2}),

     que betti_general calculaba con sympy (cancel + expand, ~65 % del tiempo).
     Aqui un polinomio de Laurent es un dict {(a, b): coeficiente entero}.  Se
     multiplica todo por el denominador comun  L = prod_{u in U} (1 - t^u)
     (U = los -o distintos de todos los conos), y se divide EXACTAMENTE por
     cada factor (1 - t^u).  Si alguna division no es exacta se lanza
     ArithmeticError: el resultado es un polinomio, asi que eso solo puede
     pasar por un bug, y no se devuelve basura en silencio.

  2. c_2 de un fibrado de Klyachko de rango 2.  El bucle de c2_arith sobre
     las cajas de cada cono se reduce a

        c_2 = sA . sAD  +  sum_sigma Delta_{r1} Delta_{r2} [L_{r1} != L_{r2}]

     con sA = sum A_i D_i, sAD = sum (A_i + Delta_i) D_i.  Comprobado contra el
     bucle original en todo (A1, A2, Delta1, Delta2, misma recta) con
     |A| <= 3, Delta <= 8 (test_fast_arith.py).

  3. particiones estables: solo se generan las particiones de los rayos
     activos en que cada grupo pesa estrictamente menos que la mitad del total
     (la condicion de estabilidad), cortando la rama apenas un grupo llega a
     W/2.  El ORDEN de salida es el mismo que el de la enumeracion completa
     filtrada, para que los loci salgan en el mismo orden que antes.

Todo se valida contra el codigo original en test_fast_arith.py.
"""
from collections import defaultdict
from math import gcd

# ===========================================================================
#  polinomios de Laurent en 2 variables
# ===========================================================================


def lp_clean(P):
    return {m: c for m, c in P.items() if c != 0}


def lp_mul(P, Q):
    out = defaultdict(int)
    for (a, b), c in P.items():
        for (x, y), d in Q.items():
            out[(a + x, b + y)] += c * d
    return lp_clean(out)


def lp_times_one_minus(P, u):
    """P * (1 - t^u)."""
    out = defaultdict(int)
    ux, uy = u
    for (a, b), c in P.items():
        out[(a, b)] += c
        out[(a + ux, b + uy)] -= c
    return lp_clean(out)


def _bezout(a, b):
    """(x, y, g) con a x + b y = g = gcd(a, b) >= 0."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_s, old_t, old_r


def lp_div_one_minus(P, u):
    """Q con P = Q * (1 - t^u), exacta.  ArithmeticError si no divide.

    P = Q - t^u Q  da  Q(m) = sum_{j >= 0} P(m - j u): sumas acumuladas a lo
    largo de cada recta m0 + Z u.  Q tiene soporte finito sii la suma de P en
    cada recta es 0.  u no tiene por que ser primitivo: la recta es
    m0 + Z u, y se parametriza por la coordenada a lo largo de u0 = u / g.
    """
    ux, uy = u
    if ux == 0 and uy == 0:
        raise ArithmeticError("division por 1 - t^0 = 0")
    x, y, g = _bezout(ux, uy)            # x ux + y uy = g
    u0x, u0y = ux // g, uy // g
    # coordenadas: s = (x mx + y my) avanza 1 por paso u0;  t = u0x my - u0y mx
    # es constante en m + Z u0.  La recta m + Z u es (t, s mod g).
    lines = defaultdict(dict)
    for (mx, my), c in P.items():
        if c == 0:
            continue
        s = x * mx + y * my
        t = u0x * my - u0y * mx
        lines[(t, s % g)][s] = (mx, my, c)
    Q = {}
    for pts in lines.values():
        ss = sorted(pts)
        s0, s_last = ss[0], ss[-1]
        bx, by, _ = pts[s0]
        acc = 0
        # recorrer s0, s0 + g, ..., s_last  (pasos de u = g u0)
        k = 0
        while True:
            s = s0 + k * g
            if s > s_last:
                break
            if s in pts:
                acc += pts[s][2]
            if acc != 0:
                Q[(bx + k * ux, by + k * uy)] = acc
            k += 1
        if acc != 0:
            raise ArithmeticError(f"1 - t^{u} no divide al polinomio")
    return Q


# ===========================================================================
#  Ext^1
# ===========================================================================


def dual_basis(n1, n2):
    """(o1, o2) con <o_a, n_b> = delta_ab; exacta (cono liso: det = +-1).
    Misma convencion que betti_general.compute_dual_basis."""
    a, b = n1
    c, d = n2
    det = a * d - b * c
    if det not in (1, -1):
        raise ValueError(f"cono no liso: det = {det}")
    # inversa de [[a, b], [c, d]] = det * [[d, -b], [-c, a]]   (1/det = det)
    i00, i01, i10, i11 = det * d, -det * b, -det * c, det * a
    return (i00, i10), (i01, i11)


_EXT1_CACHE = {}
_EXT1_CACHE_MAX = 200000


def ext1_from_m(rays, cones, m_dicts):
    """Caracter de Ext^1 como {(a, b): mult} (solo coeficientes != 0).

    rays: lista de vectores (fan.rays); cones: lista de pares (fan.cones);
    m_dicts: {indice de cono: {(i, j): m}} o lista indexada por cono.
    Memoizado: Ext^1 depende solo de las m_sigma, no de H ni de max_delta.
    """
    key = (tuple(tuple(int(x) for x in r) for r in rays),
           tuple(tuple(c) for c in cones),
           tuple(tuple(sorted((k, v) for k, v in m_dicts[ci].items() if v))
                 for ci in range(len(cones))))
    hit = _EXT1_CACHE.get(key)
    if hit is not None:
        return dict(hit)

    duals = [dual_basis(rays[r1], rays[r2]) for r1, r2 in cones]
    U = []
    for o1, o2 in duals:
        for o in (o1, o2):
            u = (-o[0], -o[1])
            if u not in U:
                U.append(u)

    # N = L - sum_sigma E Ebar * L / d_sigma,  L = prod_U (1 - t^u)
    N = {(0, 0): 1}
    for u in U:
        N = lp_times_one_minus(N, u)
    N = defaultdict(int, N)
    for ci, (o1, o2) in enumerate(duals):
        E = defaultdict(int)
        for (i, j), m in m_dicts[ci].items():
            if m:
                E[(i * o1[0] + j * o2[0], i * o1[1] + j * o2[1])] += m
        E = lp_clean(E)
        if not E:
            continue
        Eb = {(-a, -b): c for (a, b), c in E.items()}
        T = lp_mul(E, Eb)
        mine = {(-o1[0], -o1[1]), (-o2[0], -o2[1])}
        for u in U:
            if u not in mine:
                T = lp_times_one_minus(T, u)
        for mono, c in T.items():
            N[mono] -= c
    R = lp_clean(N)
    for u in U:
        R = lp_div_one_minus(R, u)
    _EXT1_CACHE[key] = R
    if len(_EXT1_CACHE) > _EXT1_CACHE_MAX:
        _EXT1_CACHE.clear()
    return dict(R)


# ===========================================================================
#  c_2 y particiones estables (search_stable)
# ===========================================================================


def same_line(r1, r2, pat):
    """Misma regla que search_stable.sl."""
    if pat is None or pat == 'single':
        return False
    for g in pat:
        if r1 in g and r2 in g:
            return True
    return False


def c2_closed(A_vals, deltas, pat, cones, sA_dot_sAD):
    """c_2 = sA . sAD + sum_sigma Delta_{r1} Delta_{r2} [rectas distintas]."""
    pi = 0
    for r1, r2 in cones:
        if deltas[r1] and deltas[r2] and not same_line(r1, r2, pat):
            pi += deltas[r1] * deltas[r2]
    return sA_dot_sAD + pi


def stable_patterns_rgs(active, weighted, total):
    """GENERADOR de las mismas particiones que stable_patterns, pero devuelve
    la *restricted growth string* en vez de la tupla de frozensets.

    Emite (rg, nblocks) donde rg[idx] es el indice de grupo del rayo
    active[idx], en el MISMO orden que stable_patterns.  Reconstruir la tupla
    de frozensets a partir de rg da exactamente el mismo objeto, con los
    grupos en el mismo orden de aparicion.

    POR QUE.  stable_patterns materializa `tuple(frozenset(g) for g in gr)`
    para CADA particion estable y las acumula todas en una lista; medido, eso
    era el 27% del tiempo de get_loci (1.6 M construcciones de frozenset para
    medio millon de particiones, de las que al final sobreviven unas pocas
    tras filtrar por c_2).  Con la rg se puede calcular c_2 y filtrar ANTES de
    construir nada.
    """
    n = len(active)
    if n < 3:
        return
    w = [weighted[i] for i in active]
    rg = []
    blocks = []

    def rec(mx):
        if len(rg) == n:
            yield tuple(rg), len(blocks)
            return
        wi = w[len(rg)]
        for v in range(mx + 1):
            new = v == len(blocks)
            if new:
                blocks.append(0)
            blocks[v] += wi
            if 2 * blocks[v] < total:
                rg.append(v)
                yield from rec(max(mx, v + 1))
                rg.pop()
            blocks[v] -= wi
            if new:
                blocks.pop()

    yield from rec(0)


def cone_structure(active, deltas, cones):
    """Prepara el problema de CORTE que define c_2.

    c_2 = B + pi(pat)  con  pi = suma de Delta_{r1} Delta_{r2} sobre los conos
    cuyos dos rayos caen en bloques DISTINTOS.  Un cono con algun rayo
    inactivo (Delta = 0) aporta 0 siempre, asi que solo cuentan los conos con
    los dos rayos activos: pi es el PESO DEL CORTE en el grafo de rayos
    adyacentes activos.

    Devuelve (inc, W_total) donde inc[d] son los pares (p, w) de conos cuyo
    extremo mas tardio en el orden de `active` es active[d] (y el otro es
    active[p], con p < d), y W_total es el peso total.  Asi, al asignar la
    posicion d, las aristas de inc[d] quedan DECIDIDAS.
    """
    pos = {r: i for i, r in enumerate(active)}
    inc = [[] for _ in active]
    W = 0
    for r1, r2 in cones:
        d1 = deltas[r1]
        d2 = deltas[r2]
        if not d1 or not d2:
            continue
        i, j = pos.get(r1), pos.get(r2)
        if i is None or j is None:
            continue
        if i > j:
            i, j = j, i
        w = d1 * d2
        inc[j].append((i, w))
        W += w
    return inc, W


def stable_patterns_rgs_bb(active, weighted, total, inc, W_total, lo, hi):
    """stable_patterns_rgs + BRANCH AND BOUND sobre c_2.

    A media recursion, con las posiciones 0..d-1 asignadas, las aristas se
    parten en DECIDIDAS (ambos extremos asignados; se sabe si estan cortadas)
    e INDECISAS (al menos un extremo libre).  Siendo pi_dec el peso de las
    decididas cortadas y W_und el peso de las indecisas, cada indecisa
    aportara 0 o w_sigma, luego

        pi_dec  <=  pi_final  <=  pi_dec + W_und .

    De ahi las dos podas, EXACTAS (son cotas del valor alcanzable, no
    estimaciones):

        pi_dec > hi               -> cortar  (pi solo puede crecer)
        pi_dec + W_und < lo       -> cortar  (ni cortando todo se llega)

    [lo, hi] es la envolvente de los pi admisibles, o sea
    min/max(c2_keep) - B.  El llamante sigue comprobando la pertenencia exacta
    a c2_keep en la hoja, porque c2_keep puede no ser un intervalo.

    La condicion de estabilidad 2 w(g) < total solo vuelve las cotas
    CONSERVADORAS (hay opciones "0 o w" que no son realizables), nunca
    incorrectas.
    """
    n = len(active)
    if n < 3:
        return
    w = [weighted[i] for i in active]
    rg = []
    blocks = []
    pi_dec = 0
    W_und = W_total

    def rec(mx):
        nonlocal pi_dec, W_und
        d = len(rg)
        if d == n:
            if lo <= pi_dec <= hi:
                yield tuple(rg), len(blocks)
            return
        wi = w[d]
        for v in range(mx + 1):
            new = v == len(blocks)
            if new:
                blocks.append(0)
            blocks[v] += wi
            if 2 * blocks[v] < total:
                dpi = 0
                dw = 0
                for (pp, ww) in inc[d]:
                    dw += ww
                    if rg[pp] != v:
                        dpi += ww
                pi_dec += dpi
                W_und -= dw
                if pi_dec <= hi and pi_dec + W_und >= lo:
                    rg.append(v)
                    yield from rec(max(mx, v + 1))
                    rg.pop()
                pi_dec -= dpi
                W_und += dw
            blocks[v] -= wi
            if new:
                blocks.pop()

    yield from rec(0)


def rgs_to_pattern(rg, nblocks, active):
    """La tupla de frozensets que stable_patterns habria devuelto."""
    gr = [[] for _ in range(nblocks)]
    for idx, val in enumerate(rg):
        gr[val].append(active[idx])
    return tuple(frozenset(g) for g in gr)


def rgs_labels(rg, active, e):
    """Etiqueta de grupo por RAYO (-1 si el rayo no esta activo).

    Convierte same_line en una comparacion O(1): same_line(r1,r2) pasa a ser
    lab[r1] >= 0 and lab[r1] == lab[r2].  El same_line original recorre los
    grupos buscando r1 y r2, y se llamaba 1.9 M de veces.
    """
    lab = [-1] * e
    for idx, val in enumerate(rg):
        lab[active[idx]] = val
    return lab


def c2_closed_lab(deltas, lab, cones, sA_dot_sAD):
    """c2_closed con etiquetas: mismo valor, same_line en O(1)."""
    pi = 0
    for r1, r2 in cones:
        d1 = deltas[r1]
        if not d1:
            continue
        d2 = deltas[r2]
        if not d2:
            continue
        l1 = lab[r1]
        if l1 >= 0 and l1 == lab[r2]:
            continue                       # misma recta: no contribuye
        pi += d1 * d2
    return sA_dot_sAD + pi


def stable_patterns(active, weighted, total):
    """Particiones de `active` (tuplas de frozensets, grupos en orden de
    aparicion) con 2 * peso(grupo) < total para todo grupo.  Mismo orden que
    la enumeracion por restricted growth strings de search_stable."""
    n = len(active)
    if n < 3:
        return []                       # 1 o 2 grupos nunca son estables
    w = [weighted[i] for i in active]
    out = []
    rg = []
    blocks = []                         # peso acumulado por grupo

    def rec(mx):
        if len(rg) == n:
            gr = [[] for _ in blocks]
            for idx, val in enumerate(rg):
                gr[val].append(active[idx])
            out.append(tuple(frozenset(g) for g in gr))
            return
        wi = w[len(rg)]
        for v in range(mx + 1):
            new = v == len(blocks)
            if new:
                blocks.append(0)
            blocks[v] += wi
            if 2 * blocks[v] < total:
                rg.append(v)
                rec(max(mx, v + 1))
                rg.pop()
            blocks[v] -= wi
            if new:
                blocks.pop()

    rec(0)
    return out

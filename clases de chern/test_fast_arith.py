"""
test_fast_arith.py -- la version rapida de la enumeracion de loci da EXACTAMENTE
lo mismo que la original.

Oraculos: las funciones originales se conservan en betti_general como
compute_ext1_reference, compute_ext1_with_m_reference (sympy) y
search_stable_reference (bucle sobre cajas + todas las particiones).

    python -m pytest test_fast_arith.py -q
"""
import io
import os
import random
import subprocess
import sys
from contextlib import redirect_stdout
from itertools import product

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "calculo_numeros_de_betti"))

import betti_general as bg                                    # noqa: E402
import fast_arith as fa                                       # noqa: E402
from betti_helpers import (compute_E_intersection,            # noqa: E402
                           m_from_E_intersection)

# superficies con las que se contrasta: (nombre, rayos)
SURFACES = [
    ("P2", [(1, 0), (0, 1), (-1, -1)]),
    ("F0", [(1, 0), (0, 1), (-1, 0), (0, -1)]),
    ("F1", [(1, 0), (0, 1), (-1, 1), (0, -1)]),
    ("F2", [(1, 0), (0, 1), (-1, 2), (0, -1)]),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]),
    ("Bl_p F2", [(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)]),
    ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]),
    ("Bl_3 P2", [(1, 0), (2, 1), (1, 1), (1, 2), (0, 1), (-1, -1)]),
]


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def fan_data(rays):
    fan, D, M = bg.build_fan_from_rays(rays)
    k = len(fan.pic_basis)

    def iv(x, y):
        return sum(x[p] * y[q] * M[p][q] for p in range(k) for q in range(k))

    return fan, D, M, k, iv


def ample_H(rays, box=3, n=2):
    """Los n primeros H amplios de la caja [0, box]^k."""
    fan, D, M, k, iv = fan_data(rays)
    out = []
    for H in product(range(box + 1), repeat=k):
        H = list(H)
        if any(H) and all(iv(H, D[i]) > 0 for i in range(len(rays))):
            out.append(H)
    out.sort(key=lambda H: (sum(H), H))
    return out[:n]


# ===========================================================================
#  1. polinomios de Laurent
# ===========================================================================
def rand_poly(rng, n=8, span=4):
    P = {}
    for _ in range(n):
        m = (rng.randint(-span, span), rng.randint(-span, span))
        P[m] = P.get(m, 0) + rng.randint(-5, 5)
    return fa.lp_clean(P)


U_TEST = [(1, 0), (0, 1), (-1, 0), (1, 1), (-1, 2), (2, -3), (2, 0), (-2, 4),
          (3, 3), (0, -2)]


@pytest.mark.parametrize("u", U_TEST)
def test_division_exacta_inversa_del_producto(u):
    rng = random.Random(hash(u) & 0xffff)
    for _ in range(40):
        Q = rand_poly(rng)
        P = fa.lp_times_one_minus(Q, u)
        assert fa.lp_div_one_minus(P, u) == Q


@pytest.mark.parametrize("u", U_TEST)
def test_division_no_exacta_lanza(u):
    rng = random.Random(1 + (hash(u) & 0xffff))
    for _ in range(40):
        Q = rand_poly(rng)
        P = dict(fa.lp_times_one_minus(Q, u))
        P[(7, 7)] = P.get((7, 7), 0) + 1      # rompe la divisibilidad
        P = fa.lp_clean(P)
        with pytest.raises(ArithmeticError):
            fa.lp_div_one_minus(P, u)


def test_division_por_cero_lanza():
    with pytest.raises(ArithmeticError):
        fa.lp_div_one_minus({(0, 0): 1}, (0, 0))


def test_mul_conmutativa_y_por_binomio():
    rng = random.Random(7)
    for _ in range(30):
        P, Q = rand_poly(rng), rand_poly(rng)
        assert fa.lp_mul(P, Q) == fa.lp_mul(Q, P)
        u = (rng.randint(-3, 3), rng.randint(-3, 3))
        assert fa.lp_times_one_minus(P, u) == fa.lp_mul(P, fa.lp_clean({(0, 0): 1, u: -1}))


# ===========================================================================
#  2. base dual exacta = la de betti_general (flotante redondeada)
# ===========================================================================
@pytest.mark.parametrize("name,rays", SURFACES)
def test_base_dual(name, rays):
    fan, *_ = fan_data(rays)
    for r1, r2 in fan.cones:
        assert fa.dual_basis(fan.rays[r1], fan.rays[r2]) == \
            bg.compute_dual_basis(fan.rays[r1], fan.rays[r2])


# ===========================================================================
#  3. c_2: formula cerrada = bucle original sobre las cajas (por cono)
# ===========================================================================
def _pi_cone_original(a1, a2, dd1, dd2, leq):
    """Copia literal del bucle de c2_arith (search_stable_reference)."""
    pi = 0
    for j in range(1, 3):
        for l1 in range(a1 - 1, a1 + dd1 + 1):
            for l2 in range(a2 - 1, a2 + dd2 + 1):
                def dv(l, a, dd):
                    return 0 if l < a else (2 if (dd == 0 or l >= a + dd) else 1)
                dr1, dr2 = dv(l1, a1, dd1), dv(l2, a2, dd2)

                def chi(d1, d2):
                    if d1 == 0 or d2 == 0:
                        return 0
                    if d1 == 2 and d2 == 2:
                        return 2
                    if d1 == 2:
                        return d2
                    if d2 == 2:
                        return d1
                    return 1 if leq else 0
                cv = chi(dr1, dr2)
                if cv >= j:
                    continue
                rok = any(chi(dv(l1p, a1, dd1), dr2) >= j
                          for l1p in range(l1, a1 + dd1 + 1))
                if not rok:
                    continue
                cok = any(chi(dr1, dv(l2p, a2, dd2)) >= j
                          for l2p in range(l2, a2 + dd2 + 1))
                if cok:
                    pi += 1
    return pi


def test_c2_por_cono_exhaustivo():
    for a1, a2, dd1, dd2, leq in product(range(-3, 4), range(-3, 4),
                                         range(9), range(9), (False, True)):
        pat = (frozenset({0, 1}),) if leq else (frozenset({0}), frozenset({1}))
        deltas = (dd1, dd2)
        assert fa.c2_closed((a1, a2), deltas, pat, [(0, 1)], 0) == \
            _pi_cone_original(a1, a2, dd1, dd2, leq)


# ===========================================================================
#  4. particiones estables = todas las particiones filtradas, mismo orden
# ===========================================================================
def _all_patterns_filtered(active, weighted, total):
    """La enumeracion de search_stable_reference (gen_pats + filtro)."""
    n = len(active)

    def rgs(length):
        def h(c, mx):
            if len(c) == length:
                yield list(c)
                return
            for v in range(mx + 1):
                c.append(v)
                yield from h(c, max(mx, v + 1))
                c.pop()
        yield from h([], 0)

    out = []
    if n < 2:
        return out
    for rg in rgs(n):
        gr = {}
        for idx, val in enumerate(rg):
            gr.setdefault(val, []).append(active[idx])
        pat = tuple(frozenset(g) for g in gr.values())
        if all(2 * sum(weighted[i] for i in g) < total for g in pat):
            out.append(pat)
    return out


def test_particiones_estables():
    rng = random.Random(11)
    for _ in range(300):
        e = rng.randint(1, 7)
        deltas = [rng.randint(0, 3) for _ in range(e)]
        h = [rng.randint(1, 6) for _ in range(e)]
        active = [i for i in range(e) if deltas[i] > 0]
        weighted = [h[i] * deltas[i] for i in range(e)]
        total = sum(weighted)
        assert fa.stable_patterns(active, weighted, total) == \
            _all_patterns_filtered(active, weighted, total)


# ===========================================================================
#  5. search_stable = search_stable_reference (contenido Y orden)
# ===========================================================================
def _sig_vb(v):
    return (v["A"], v["deltas"], v["pattern"], v["c2"],
            tuple(None if x is None else tuple(x.ravel()) for x in v["lines"]))


def _search_cases():
    for name, rays in SURFACES:
        fan, D, M, k, iv = fan_data(rays)
        md = 3 if len(rays) <= 5 else 2
        for c1 in list(product((0, 1), repeat=k))[:3]:
            for H in ample_H(rays, n=2):
                yield name, rays, list(c1), H, md


@pytest.mark.parametrize("name,rays,c1,H,md", list(_search_cases()))
def test_search_stable_igual_al_original(name, rays, c1, H, md):
    fan, D, M, k, iv = fan_data(rays)
    new = quiet(bg.search_stable, fan, D, M, c1, H, md)
    old = quiet(bg.search_stable_reference, fan, D, M, c1, H, md)
    assert [_sig_vb(v) for v in new] == [_sig_vb(v) for v in old]


# ===========================================================================
#  6. Ext^1 entero = Ext^1 con sympy, sobre m_dicts de loci reales
# ===========================================================================
def _m_dicts_reales(rays, c1, H, md, max_d, limit):
    """m_sigma de fibrados (d = 0) y de haces con torsion (d >= 1)."""
    fan, D, M, k, iv = fan_data(rays)
    nc = fan.num_cones()
    vbs = quiet(bg.search_stable, fan, D, M, c1, H, md)
    out = []
    for vb in vbs:
        bundle = bg.build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
        out.append(("d0", bundle, None))
        for d in range(1, max_d + 1):
            base = {ci: compute_E_intersection(bundle, ci, padding=max(d + 2, 6))
                    for ci in range(nc)}
            for cfg in bg.enumerate_d_configs(bundle, d)[:3]:
                E_mod = {}
                for ci in range(nc):
                    em = dict(base[ci])
                    for pt in cfg["positions"].get(ci, ()):
                        em[pt] = em.get(pt, 0) - 1
                    E_mod[ci] = em
                out.append(("d", None,
                            {ci: m_from_E_intersection(E_mod[ci])
                             for ci in range(nc)}))
        if len(out) >= limit:
            break
    return fan, out[:limit]


EXT1_CASES = [
    ("F0", [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 1], [1, 2], 3, 2),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [0, 1, 0], [2, 3, 2], 3, 1),
    ("Bl_p F2", [(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)], [0, 0, 1], [1, 2, 1], 4, 1),
    ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)], [1, 0, 1, 0], [1, 3, 3, 1], 2, 1),
    ("Bl_3 P2", [(1, 0), (2, 1), (1, 1), (1, 2), (0, 1), (-1, -1)], [1, 0, 0, 1], [1, 4, 4, 2], 2, 1),
]


@pytest.mark.parametrize("name,rays,c1,H,md,max_d", EXT1_CASES)
def test_ext1_igual_a_sympy(name, rays, c1, H, md, max_d):
    fan, items = _m_dicts_reales(rays, c1, H, md, max_d, limit=14)
    assert items, "el caso de prueba no produjo loci"
    for kind, bundle, mdict in items:
        fa._EXT1_CACHE.clear()          # que no responda la memoizacion
        if kind == "d0":
            assert bg.compute_ext1(bundle, fan) == \
                bg.compute_ext1_reference(bundle, fan)
        else:
            assert bg.compute_ext1_with_m(fan, mdict) == \
                bg.compute_ext1_with_m_reference(fan, mdict)


def test_ext1_memo_devuelve_copias():
    rays = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    fan, items = _m_dicts_reales(rays, [1, 1], [1, 2], 3, 1, limit=2)
    _, bundle, _ = items[0]
    a = bg.compute_ext1(bundle, fan)
    a[(99, 99)] = 1                      # mutar la salida no ensucia la cache
    assert (99, 99) not in bg.compute_ext1(bundle, fan)


# ===========================================================================
#  6b. compute_E_intersection memoizada = sin memoizar
# ===========================================================================
@pytest.mark.parametrize("name,rays,c1,H,md,max_d", EXT1_CASES)
def test_E_intersection_memo(name, rays, c1, H, md, max_d):
    import betti_helpers as bh
    fan, D, M, k, iv = fan_data(rays)
    vbs = quiet(bg.search_stable, fan, D, M, c1, H, md)[:10]
    assert vbs
    bh._E_INT_CACHE.clear()
    for vb in vbs:
        bundle = bg.build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
        for ci in range(fan.num_cones()):
            r1, r2 = fan.cones[ci]
            for pad in (2, 6, 8):
                ref = bh._compute_E_intersection_uncached(
                    bundle.filtrations[r1], bundle.filtrations[r2],
                    bundle.rank, pad)
                first = bh.compute_E_intersection(bundle, ci, padding=pad)
                first[(999, 999)] = 7               # mutar la copia devuelta
                again = bh.compute_E_intersection(bundle, ci, padding=pad)
                assert (999, 999) not in again
                assert again == ref
                del first[(999, 999)]
                assert first == ref


# ===========================================================================
#  7. extremo a extremo: precompute_all_loci rapido = original
# ===========================================================================
E2E_CASES = [
    ("V_7", [(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)], [1, 3, 1], [1, 1, 0], 2, 4),
    ("dP7 dim2", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)], [2, 3, 2], [0, 1, 0], 1, 4),
    ("Bl_p F2 c2=2", [(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)], [1, 2, 1], [0, 0, 1], 2, 5),
]


def _sig_locus(d, e):
    cfg = e.get("config") or {}
    pos = {ci: tuple(p) for ci, p in (cfg.get("positions") or {}).items()}
    return (d, tuple(e["A"]), tuple(e["deltas"]), str(e["pattern"]),
            tuple(sorted(pos.items())), cfg.get("n_free"),
            tuple(sorted((e["ext1_weights"] or {}).items())),
            e["n_i"], e["n_zero"], e["n_plus"], e["n_minus"])


@pytest.mark.parametrize("name,rays,H,c1,c2,md", E2E_CASES)
def test_precompute_igual_al_original(name, rays, H, c1, c2, md, monkeypatch):
    import loci_compute as lc
    fa._EXT1_CACHE.clear()
    new = quiet(lc.precompute_all_loci, rays, H, c1, c2, max_delta=md)
    monkeypatch.setattr(lc, "compute_ext1", bg.compute_ext1_reference)
    monkeypatch.setattr(lc, "compute_ext1_with_m", bg.compute_ext1_with_m_reference)
    monkeypatch.setattr(lc, "search_stable", bg.search_stable_reference)
    old = quiet(lc.precompute_all_loci, rays, H, c1, c2, max_delta=md)
    assert new[2:] == old[2:]                                   # dim, total
    assert dict(new[1]) == dict(old[1])                         # Betti
    sn = [_sig_locus(L["d"], e) for L in new[0] for e in L["entries"]]
    so = [_sig_locus(L["d"], e) for L in old[0] for e in L["entries"]]
    assert sn == so


# ===========================================================================
#  8. B3: el calculo no necesita tkinter
# ===========================================================================
def test_calculo_sin_tkinter():
    code = ("import sys; sys.modules['tkinter'] = None\n"
            "import loci_compute, loci_cache, betti_general, betti_bb, gkm_kx\n"
            "import moduli_viewer_general, chamber_gkm_report\n"
            "from moduli_viewer_general import precompute_all_loci, BettiResult\n"
            "print('OK')")
    p = subprocess.run([sys.executable, "-c", code], cwd=HERE,
                       capture_output=True, text=True)
    assert p.returncode == 0 and "OK" in p.stdout, p.stderr


# ===========================================================================
#  9. B1: saturacion de max_delta
# ===========================================================================
def test_saturacion_corrige_max_delta_bajo():
    """README, (B1): Bl_p F2, c1 = D5, c2 = 2 con max_delta = 3 da un P_t no
    palindromico; la saturacion debe subir max_delta hasta arreglarlo."""
    import loci_cache as lc
    rays = [(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)]
    H, c1, c2 = [1, 2, 1], [0, 0, 1], 2
    low = quiet(lc.get_loci, rays, H, c1, c2, 3, verbose=False)
    assert not lc._palindromic(low["betti"], low["exp_dim"])
    d = quiet(lc.get_loci_saturated, rays, H, c1, c2, 3, 10, verbose=False)
    assert d["saturated"]
    assert d["max_delta_used"] >= 5
    assert lc._palindromic(d["betti"], d["exp_dim"])
    assert d["betti"].get(0) == 1
    nxt = quiet(lc.get_loci, rays, H, c1, c2, d["max_delta_used"] + 1,
                verbose=False)
    assert nxt["total"] == d["total"]


def test_saturacion_tope_sin_saturar():
    import loci_cache as lc
    rays = [(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)]
    d = quiet(lc.get_loci_saturated, rays, [1, 2, 1], [0, 0, 1], 2, 2, 3,
              verbose=False)
    assert d["saturated"] is False and d["max_delta_used"] == 3

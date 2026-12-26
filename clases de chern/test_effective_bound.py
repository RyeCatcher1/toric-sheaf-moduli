"""Tests de effective_bound.py y de los modos de parada (loci_cache.get_loci_mode).

    python -m pytest test_effective_bound.py -q
"""
import contextlib
import io
from fractions import Fraction

import pytest

import effective_bound as eb
import loci_cache as lc

V7 = ([(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)], [1, 3, 1], [1, 1, 0], 2)
# La convergencia se detiene antes de tiempo aqui: 3 puntos fijos con
# max_delta = 4 y 5 (y P_t palindromico), pero hay un cuarto en 6.
FALSE_PLATEAU = ([(1, 0), (0, 1), (-1, 5), (-1, 4), (-1, 3), (0, -1)],
                 [1, 2, 4, 5], [0, 0, 1, 0], 1)


@pytest.fixture(autouse=True)
def _cache(tmp_path, monkeypatch):
    monkeypatch.setattr(lc, "CACHE_DIR", str(tmp_path))


def loci(case, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return lc.get_loci_mode(*case, *a, **k)


def test_simplex():
    assert eb.box_maxima([[1, 1], [1, -1]], [4, 2]) == [3, 4]
    assert eb.box_maxima([[2]], [1]) == [Fraction(1, 2)]
    assert eb.box_maxima([[1], [-1]], [1, -2]) is None
    with pytest.raises(ArithmeticError):
        eb.box_maxima([[1, -1]], [1])


def test_P2_es_optima():
    P2 = [(1, 0), (0, 1), (-1, -1)]
    assert eb.ray_bounds(P2, [1], [1], 1) == (1, 1, 1)       # T_P2(-2)
    # la cota no depende de reescalar H
    assert eb.ray_bounds(P2, [5], [1], 3) == eb.ray_bounds(P2, [1], [1], 3)


def test_contra_fuerza_bruta():
    with contextlib.redirect_stdout(io.StringIO()):
        assert eb.selftest()


def test_bogomolov():
    d = loci((V7[0], V7[1], V7[2], 0))
    assert d["total"] == 0 and d["stop"]["proven"]


def test_modos_coinciden_en_V7():
    out = {m: loci(V7, m) for m in eb.MODES}
    assert {m: d["total"] for m, d in out.items()} == dict.fromkeys(eb.MODES, 6)
    assert all(d["stop"]["proven"] for d in out.values())        # N = 4


def test_caja_igual_que_cubo():
    """La caja por rayo da los mismos haces, en el mismo orden, que el cubo."""
    box, cube = loci(V7), loci(V7, "fixed", 6)
    key = lambda d: [(e["A"], e["deltas"], e["pattern"])
                     for L in d["layers"] for e in L["entries"]]
    assert key(box) == key(cube)


def test_convergencia_enganosa():
    c, b = loci(FALSE_PLATEAU, "converge", 4), loci(FALSE_PLATEAU, "bound")
    assert c["stop"]["reason"] == "converged" and not c["stop"]["proven"]
    assert lc._palindromic(c["betti"], c["exp_dim"])
    assert (c["total"], b["total"]) == (3, 4)
    assert dict(b["betti"]) == {0: 1, 2: 2, 4: 1} and b["stop"]["proven"]


def test_linea_de_estado():
    f = loci(V7, "fixed", 1)["stop"]
    assert f["reason"] == "fixed" and "SIN COMPROBAR" in eb.stop_line(f)
    assert "COMPLETE" in eb.stop_line(loci(V7)["stop"], "en")
    # saturar en N - 1 significa haber recorrido N
    s = eb.stop_info(*V7, 3, "converge", True)
    assert s["proven"] and s["max_delta"] == 4
    vac = (V7[0], [1, 7, 1], V7[2], 2)
    assert "demostrado" in eb.stop_line(loci(vac)["stop"])
    assert "NO está demostrado" in eb.stop_line(loci(vac, "fixed", 1)["stop"])


def test_muchos_rayos_no_cuelga():
    R = V7[0]
    while len(R) <= eb.MAX_RAYS:
        R = R[:1] + [(R[0][0] + R[1][0], R[0][1] + R[1][1])] + R[1:]
    M = eb.intersection_matrix(R)
    x = eb.feasible_point([row[2:] for row in M])               # H amplio
    den = 1
    for v in x:
        den *= v.denominator
    s = eb.stop_info(R, [int(v * den) for v in x], [1] * (len(R) - 2), 1, 4)
    assert s["bound"] is None and not s["proven"]
    eb.stop_line(s), eb.stop_line(s, "en"), eb.stop_tag(s)


# ------------------------------------------------ busqueda podada y entradas
def _setup(case):
    from betti_general import build_fan_from_rays
    rays, H, c1, c2 = case
    fan, D, Q = build_fan_from_rays(rays)
    sq = sum(a * b * Q[i][j] for i, a in enumerate(c1) for j, b in enumerate(c1))
    return fan, D, Q, set(range(-(-sq // 4), c2 + 1))


@pytest.mark.parametrize("md", [2, 4, (3, 5, 2, 4, 3)])
def test_busqueda_podada_igual_que_la_original(md):
    """search_stable con c2_keep usa las desigualdades por rayo; debe dar lo
    mismo, en el mismo orden, que recorrer todos los Delta."""
    from betti_general import search_stable, search_stable_reference
    case = ([(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)], [1, 2, 1], [0, 0, 1], 2)
    fan, D, Q, keep = _setup(case)
    top = max(md) if isinstance(md, tuple) else md
    with contextlib.redirect_stdout(io.StringIO()):
        new = search_stable(fan, D, Q, case[2], case[1], md, c2_keep=keep)
        ref = search_stable_reference(fan, D, Q, case[2], case[1], top,
                                      c2_keep=keep)
    if isinstance(md, tuple):
        ref = [v for v in ref if all(x <= y for x, y in zip(v["deltas"], md))]
    key = lambda v: (v["A"], v["deltas"], v["pattern"], v["c2"])
    assert new and [key(v) for v in new] == [key(v) for v in ref]


def test_entradas_no_validas():
    R = V7[0]
    for rays, H, c1, txt in [
            (R, [1, -3, 1], [1, 1, 0], "amplio"),
            (R, [1, 3], [1, 1, 0], "coordenadas"),
            ([(1, 0), (0, 1), (-1, 0)], [1], [1], "liso"),
            ([(1, 0), (0, 1), (-1, -1)] * 2, [1] * 4, [1] * 4, "repetidos")]:
        with pytest.raises(eb.InputError, match=txt):
            eb.check_input(rays, H, c1)


def test_c1H_par_avisa_y_no_demuestra_vacio():
    s = loci((V7[0], [2, 3, 1], V7[2], 2))["stop"]
    assert s["even"] and "PAR" in eb.stop_line(s)
    assert "demostrado" not in eb.stop_line(dict(s, empty=True)).split("OJO")[1]


def test_contraste_con_cruce_de_paredes():
    import betti_bb
    for case in (V7, FALSE_PLATEAU,
                 ([(1, 0), (0, 1), (-1, 2), (0, -1), (1, -1)], [1, 2, 1],
                  [1, 0, 1], 2)):
        W = betti_bb.wallcrossing_betti(*case)
        if W is not None:
            assert betti_bb.betti_dict(W) == dict(loci(case)["betti"])
    assert "OK" in betti_bb.check_line(*V7, loci(V7)["betti"])
    assert "DISCREPA" in betti_bb.check_line(*V7, {0: 1})


def test_cache_vieja_o_danada():
    d = loci(V7)
    p = lc.cache_path(V7[0], V7[1], V7[2], V7[3], d["meta"]["max_delta"])
    import pickle
    old = pickle.load(open(p, "rb"))
    del old["betti_version"]
    old["betti"] = type(old["betti"])({0: 99}, {})
    pickle.dump(old, open(p, "wb"))
    assert dict(loci(V7)["betti"]) == dict(d["betti"])
    open(p, "wb").write(b"basura")
    assert loci(V7)["total"] == 6


def test_gkm_no_aislado_usa_los_betti_correctos():
    import gkm_kx
    case = ([(1, 0), (2, 1), (1, 1), (0, 1), (-1, -1), (0, -1)],
            [1, 3, 2, 1], [1, 0, 0, 0], 1)
    with contextlib.redirect_stdout(io.StringIO()):
        fps, ex = gkm_kx.fixed_points_from_moduli(*case, mode="bound")
        r = gkm_kx.analyze(fps, ref_betti=ex["betti"])
        r0 = gkm_kx.analyze(fps)
    assert r["poincare"] == {0: 1, 2: 3, 4: 3, 6: 1} and r["pic_rank"] == 3
    assert r0["pic_rank"] is None


def test_todas_las_camaras():
    """El muestreo por rejilla hallaba 4 de estas 16 camaras."""
    from exact_chambers import exact_chambers
    with contextlib.redirect_stdout(io.StringIO()):
        _w, ch = exact_chambers([(1, 0), (0, 1), (-1, 3), (-2, 5), (-1, 2),
                                 (0, -1)], [1, 1, 0, 1], 3)
    assert len(ch) == 16 and all(H is not None for _s, H in ch)

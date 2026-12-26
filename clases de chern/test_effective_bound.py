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
    s = eb.stop_info(R, [1] * (len(R) - 2), [1] * (len(R) - 2), 1, 4)
    assert s["bound"] is None and not s["proven"]
    eb.stop_line(s), eb.stop_line(s, "en"), eb.stop_tag(s)

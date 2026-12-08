"""
run_Bl6_dP6_oneH.py -- descripcion del moduli de

    X  = dP_6 explotada en sus 6 puntos fijos  (12 rayos, rho = 10)
    c1 = sum E_i        c2 = 0        =>  Delta = 6,  dim M = 3

en UNA cámara cualquiera, CON REPORTE DE PROGRESO para localizar el cuello de
botella.

POR QUE UNA SOLA CAMARA.  Enumerar las cámaras exige `numerical_walls`, que
escala ~x10-20 por unidad de rho y a rho=10 extrapola a semanas.  Pero para
TRABAJAR en una cámara no hacen falta las paredes: basta un punto interior del
cono nef, que es un LP de 12 desigualdades en dimension 10 -- instantaneo.  La
cámara queda sin identificar (no sabemos cual de todas es), y eso se reporta.

El progreso se imprime desde un HILO aparte que avisa cada pocos segundos
mientras corre la etapa, para no tener que tocar el codigo de enumeracion.

    python run_Bl6_dP6_oneH.py --md-max 4
    python run_Bl6_dP6_oneH.py --md-max 6 --tick 5
"""
import argparse
import io
import os
import sys
import threading
import time
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# dP_6 y su explosion en los 6 puntos fijos, en la convencion (1,0),(0,1)
DP6 = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
RAYS = [(1, 0), (0, 1), (-1, 1), (-3, 2), (-2, 1), (-3, 1),
        (-1, 0), (0, -1), (1, -1), (3, -2), (2, -1), (3, -1)]


class Tick:
    """Avisa cada `every` segundos mientras dura la etapa."""

    def __init__(self, label, every=10.0):
        self.label, self.every = label, every
        self.t0 = time.time()
        self._stop = threading.Event()
        self._th = threading.Thread(target=self._run, daemon=True)

    def _run(self):
        n = 0
        while not self._stop.wait(self.every):
            n += 1
            print("      ... %s: %.0f s" % (self.label,
                                            time.time() - self.t0),
                  flush=True)

    def __enter__(self):
        print("   [%s] empieza" % self.label, flush=True)
        self._th.start()
        return self

    def __exit__(self, *a):
        self._stop.set()
        print("   [%s] listo en %.1f s" % (self.label,
                                           time.time() - self.t0), flush=True)
        return False


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md-max", type=int, default=5)
    ap.add_argument("--tick", type=float, default=10.0)
    ap.add_argument("--budget", type=float, default=900.0)
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass
    T0 = time.time()

    print("=" * 74)
    print("X = Bl_6 dP_6,  c1 = sum E_i,  c2 = 0")
    with Tick("abanico + forma de interseccion", a.tick):
        from toric_cert import selfints, surface_data
        si = selfints(RAYS)
        sd = surface_data(RAYS)
        D, M, iv, k, e = sd["D"], sd["M"], sd["iv"], sd["k"], sd["e"]
    print("      rayos=%d  rho=%d  C^2=%s" % (e, k, si))
    exc = [i for i, s in enumerate(si) if s == -1]
    c1 = [0] * k
    for i in exc:
        for l in range(k):
            c1[l] += D[i][l]
    c2 = 0
    c1sq = iv(c1, c1)
    dim = 4 * c2 - c1sq - 3
    mK = [sum(D[i][l] for i in range(e)) for l in range(k)]
    print("      K_X^2=%d (Noether 12-%d)   c1=%s   c1^2=%d   dim M=%d"
          % (iv(mK, mK), e, c1, c1sq, dim))

    with Tick("un H amplio por LP (sin paredes)", a.tick):
        from exact_chambers import _to_integer, strictly_feasible
        facets = [[sum(M[j][l] * D[i][l] for l in range(k))
                   for j in range(k)] for i in range(e)]
        x = strictly_feasible(facets)
        H = _to_integer(x)
        if iv(c1, H) % 2 == 0:                 # mover a paridad impar
            done = False
            for s in (1, 2, 3, 5, 7, 11):
                base = [s * v for v in H]
                for j in range(k):
                    for d in (1, -1, 2, -2):
                        P = list(base)
                        P[j] += d
                        if (all(iv(P, D[i]) > 0 for i in range(e))
                                and iv(c1, P) % 2):
                            H, done = P, True
                            break
                    if done:
                        break
                if done:
                    break
    amp = all(iv(H, D[i]) > 0 for i in range(e))
    print("      H=%s" % H)
    print("      amplio=%s   c1.H=%d (%s)"
          % (amp, iv(c1, H), "IMPAR" if iv(c1, H) % 2 else "PAR"))
    if not amp or iv(c1, H) % 2 == 0:
        print("      no se consiguio H amplio con c1.H impar; aborto")
        return 1
    print("      (cámara SIN identificar: no sabemos cual de todas es)")

    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    print("")
    print("=" * 74)
    print("ENUMERACION DE LOCI, subiendo max_delta  (el cuello esperado)")
    last = None
    for md in range(1, a.md_max + 1):
        if time.time() - T0 > a.budget:
            print("   presupuesto agotado")
            break
        with Tick("get_loci md=%d" % md, a.tick):
            d = quiet(get_loci, RAYS, list(H), c1, c2, md, verbose=False)
        loci = [en for L in d["layers"] for en in L["entries"]]
        if not loci:
            print("      md=%d -> 0 loci (cámara vacia hasta aqui)" % md)
            continue
        P_, _c, _i, _s = assemble_entries(loci, HD_of(RAYS, H))
        bet = betti_dict(P_)
        top = max(bet)
        pal = all(bet.get(i, 0) == bet.get(top - i, 0) for i in bet)
        print("      md=%d -> %d loci   P_t=%s   b_0=%s  palindromico=%s"
              % (md, len(loci), dict(sorted(bet.items())), bet.get(0, 0),
                 pal))
        last = (md, loci, bet, pal)
        if pal and bet.get(0, 0) == 1 and last and md >= 2:
            prev = d
            print("      (valido; sigo un md mas para confirmar saturacion)")

    if last is None:
        print("")
        print("sin loci: nada que describir")
        return 0

    md, loci, bet, pal = last
    print("")
    print("=" * 74)
    print("DESCRIPCION DEL MODULI   (md = %d)" % md)
    with Tick("estructura de componentes", a.tick):
        from toric_cert import component_structure
        try:
            cs = quiet(component_structure, RAYS, list(H), loci)
            roles = [r.get("role") for r in cs["roles"]]
        except Exception as ex:                           # noqa: BLE001
            print("      component_structure fallo: %s" % type(ex).__name__)
            roles = [None] * len(loci)
    comps, pts = [], []
    for en, role in zip(loci, roles):
        if role == "borde":
            continue
        ws = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                ws.extend([tuple(int(x) for x in kk)] * m)
        comps.append((role, en.get("n_zero"), en.get("n_plus"), ws))
        pts.append(ws)
    niso = sum(1 for c in comps if (c[1] or 0) == 0)
    print("      estratos=%d  componentes=%d  (%d aislados + %d de dim>0)"
          % (len(loci), len(comps), niso, len(comps) - niso))
    print("      P_t=%s   e=%d   b_2=%d   palindromico=%s"
          % (dict(sorted(bet.items())), sum(bet.values()), bet.get(2, 0),
             pal))

    with Tick("(-K)^3 por localizacion", a.tick):
        from search_PT_P2 import localize_robust
        vol, why, _v = localize_robust(pts, dim)
    print("      (-K_M)^%d = %s%s" % (dim, vol, "" if vol is not None
                                      else "   [%s]" % why))
    if vol is not None:
        print("      chern = (-K)^3 + 4e = %d" % (vol + 4 * sum(bet.values())))

    with Tick("rango del toro y test de raices", a.tick):
        from find_PT_P2 import root_system_test
        from rank_survey import nonprimitive, parallel_pairs, weight_rank
        ranks = sorted({weight_rank(w)[0] for w in pts})
        par = sum(parallel_pairs(w) for w in pts)
        npr = sum(nonprimitive(w) for w in pts)
        rok, rwhy = root_system_test(pts)
    print("      rango del toro efectivo=%s  pares paralelos=%d  "
          "pesos no primitivos=%d" % (ranks, par, npr))
    print("      test de raices A_2: %s%s"
          % (rok, "" if rok else "  (%s)" % "; ".join(rwhy[:2])))
    print("")
    for role, nz, npl, ws in comps[:14]:
        print("      %-9s n_0=%s n_+=%s pesos=%s"
              % (role, nz, npl, [list(w) for w in ws]))
    if len(comps) > 14:
        print("      ... y %d componentes mas" % (len(comps) - 14))
    print("")
    print("TOTAL %.1f s" % (time.time() - T0))
    return 0


if __name__ == "__main__":
    sys.exit(main())

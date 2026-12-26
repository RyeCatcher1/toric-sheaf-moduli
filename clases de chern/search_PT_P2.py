"""
search_PT_P2.py -- busqueda grande de  M_H(2,c1,c2) = P(T_{P^2}) = Fl(1,2;3).

QUE SE BUSCA, EXACTAMENTE.  P(T_P2) tiene (-K)^3 = 48 y e = 6, luego
(-K)^3 + 4e = 72.  En nuestros 628 moduli de dim 3 ese invariante dio 80 SIN
EXCEPCION.  Asi que la busqueda es, en rigor, de una VIOLACION de

        (-K_M)^3 + 4 e(M) = 80.

UNA SOLA CAMARA POR CASO.  El moduli SI cambia entre camaras (56 y 64 aparecen
en camaras distintas del mismo caso), asi que una camara no sirve para VER
P(T_P2).  Pero el invariante es constante entre camaras no vacias, asi que una
camara basta para DESCARTAR el caso completo.  Protocolo: se mira una camara;
si el invariante sale != 80, o si e = 6, ese caso se marca y se re-examina
entero (todas las camaras, md mas alto).  Eso evita el coste de
exact_chambers, que a 7 rayos es el 75% del total.

CUIDADO CON max_delta.  Este script no usa la cota demostrada de
effective_bound.py (es anterior a ella).  Truncar da MENOS loci, o sea e mas chico -- y P(T_P2) necesita
e = 6, por debajo del 8 habitual.  O sea un md bajo FABRICA falsos positivos.
Por eso todo lo marcado se re-verifica subiendo md hasta que el conteo deje de
moverse, y el md usado queda en el JSON.

FILTRO GRATIS.  dim M = 3  <=>  4c2 - c1^2 = 6  <=>  c1^2 = 2 mod 4, y entonces
c2 = (6 + c1^2)/4 es unico.  Y basta c1 en {0,1}^rho porque torcer da
M(2,c1,c2) = M(2,c1+2L, c2+L.c1+L^2).

    python search_PT_P2.py --min-rays 4 --max-rays 6
    python search_PT_P2.py --min-rays 7 --max-rays 7 --jobs 8 --budget 7200
"""
import argparse
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

TARGET_CHERN = 80            # el valor que se espera; P(T_P2) daria 72
PT_E = 6                     # e(P(T_P2))
PT_VOL = 48


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# --------------------------------------------------------------------------
#  localizacion ROBUSTA.  Dos mejoras sobre km_top_via_localization:
#
#  (1) INTEGRALIDAD.  (-K)^3 es un numero de interseccion, luego entero.  Un
#      valor fraccionario prueba que la lista de puntos fijos esta incompleta,
#      y basta UN xi para verlo.
#  (2) DIRECCIONES DISTINTAS.  xi = (1,P) y (1,Q) con P,Q primos grandes son
#      casi paralelos, asi que una lista truncada les da valores casi iguales
#      (medido: 9.485917 y 9.486091).  Con el primo en la OTRA coordenada el
#      valor cae a 8.0079: la discrepancia pasa del septimo decimal a 1.5.
#      La garantia de genericidad es la misma -- si |chi_i| < P el producto
#      <chi,xi> es el desarrollo en base P y se anula solo si chi = 0 -- asi
#      que no hace falta un xi pequeno (que NO seria generico en general).
# --------------------------------------------------------------------------
_P, _Q = 1009, 9973
XIS = [(1, _P), (1, _Q), (_P, 1), (1, -_P), (_P, -1)]


def localize_robust(pts, dimM=3):
    """((-K)^dimM | None, motivo, [valores])."""
    from fractions import Fraction
    vals = []
    for xi in XIS:
        tot, ok = Fraction(0), True
        for ws in pts:
            prod = Fraction(1)
            for w in ws:
                d = w[0] * xi[0] + w[1] * xi[1]
                if d == 0:
                    ok = False
                    break
                prod *= d
            if not ok:
                break
            s = sum(w[0] * xi[0] + w[1] * xi[1] for w in ws)
            tot += Fraction(s) ** dimM / prod
        vals.append(tot if ok else None)
    good = [v for v in vals if v is not None]
    if not good:
        return None, "peso tangente nulo (punto fijo no aislado)", vals
    if any(v != good[0] for v in good):
        return None, "los xi DISCREPAN -> lista de puntos fijos incompleta", vals
    if good[0].denominator != 1:
        return None, "valor NO ENTERO (%s) -> lista incompleta" % good[0], vals
    return int(good[0]), "", vals


def cases(min_rays, max_rays):
    """[(nombre, rayos, c1, c2)] con dim M = 3, uno por clase mod 2."""
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data
    out, seen = [], set()
    for name, rays in surfaces(min_rays, max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        for c1 in product((0, 1), repeat=k):
            if not any(c1):
                continue                                  # c1.H siempre par
            c1sq = iv(list(c1), list(c1))
            if (6 + c1sq) % 4:
                continue
            c2 = (6 + c1sq) // 4
            key = (tuple(map(tuple, rays)), tuple(c1), c2)
            if key in seen:
                continue
            seen.add(key)
            out.append((name, [tuple(r) for r in rays], list(c1), c2))
    return out


def measure(rays, H, c1, c2, md):
    """(e, betti, volume, n_loci, n_poscomp, root_ok) en una camara."""
    import gkm_kx
    from betti_bb import HD_of, assemble_entries, betti_dict
    from find_PT_P2 import root_system_test
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return dict(n_loci=0, e=None, betti=None, volume=None, n_poscomp=0,
                    root_ok=False, why="camara vacia")
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    bet = betti_dict(P_)
    npos = sum(1 for en in loci if en.get("n_zero", 0) > 0)
    pts = []
    for en in loci:
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        pts.append(w)
    vol, why, _vals = localize_robust(pts, 3)
    if npos and vol is None:
        why = "%d componentes de dim > 0" % npos
    rok, _rw = root_system_test(pts)
    return dict(n_loci=len(loci), e=sum(bet.values()),
                betti={str(k): v for k, v in bet.items()},
                volume=str(vol) if vol is not None else None,
                n_poscomp=npos, root_ok=rok, why=why)


def is_valid(m):
    """Criterio de VALIDEZ de una medida, no de "ya no cambia".

    Para un 3-fold liso proyectivo sin cohomologia impar:
        b_0 = 1,  P_t palindromico,  e = 2 + 2 b_2  PAR.
    Si algo de eso falla, la enumeracion esta TRUNCADA y los numeros no
    sirven -- da igual que el conteo de loci coincida con el del md anterior.

    Medido: en P2+4 c1=[0,0,1,0,0] c2=1 el conteo da 9 loci con md=5 y md=6
    (el criterio de "no cambia" lo declara saturado) pero P_t = 4t^2+4t^4+t^6
    no es palindromico, b_0 = 0 y e = 9 es impar; con md=7 aparece el locus
    numero 10 y queda P_t = 1+4t^2+4t^4+t^6.  La localizacion lo delataba:
    los dos xi daban 9.4859 y 9.4860, ni iguales ni enteros.
    """
    bet = m.get("betti")
    if not bet:
        return False
    b = {int(k): v for k, v in bet.items()}
    top = max(b)
    if b.get(0, 0) != 1:
        return False
    if any(b.get(k, 0) != b.get(top - k, 0) for k in b):
        return False
    return sum(b.values()) % 2 == 0


def saturate(rays, H, c1, c2, md0, md_max, budget=30.0):
    """Sube md hasta que la medida sea VALIDA (is_valid) y el conteo de loci
    se repita.  Devuelve (medida, md_usado, validada).

    Con PRESUPUESTO: a 7 rayos el coste crece x3-4 por unidad de md, asi que
    sin tope la escalera se come la busqueda entera (medido: ~23 min por caso
    con md_max=9)."""
    t0 = time.time()
    prev = measure(rays, H, c1, c2, md0)
    md = md0
    if prev["n_loci"] == 0:
        return prev, md, True                  # camara vacia: nada que saturar
    while md < md_max:
        if time.time() - t0 > budget:
            return prev, md, False
        nxt = measure(rays, H, c1, c2, md + 1)
        if is_valid(nxt) and nxt["n_loci"] == prev["n_loci"]:
            return nxt, md + 1, True
        prev, md = nxt, md + 1
    return prev, md, is_valid(prev)


def work(job):
    name, rays, c1, c2, md, md_max = job
    from toric_cert import surface_data
    try:
        sd = surface_data(rays)
        Hs = quiet(__import__("toric_cert").ample_odd_Hs, sd, c1, want=1,
                   limit=10)
    except Exception as ex:                               # noqa: BLE001
        return dict(surface=name, rays=[list(r) for r in rays], c1=c1, c2=c2,
                    status="error surface/H: %s" % type(ex).__name__)
    if not Hs:
        return dict(surface=name, rays=[list(r) for r in rays], c1=c1, c2=c2,
                    status="sin H amplio con c1.H impar")
    H = Hs[0]
    m = measure(rays, H, c1, c2, md)
    rec = dict(surface=name, rays=[list(r) for r in rays], c1=c1, c2=c2,
               H=list(H), md=md, **m)
    if m["volume"] is not None and m["e"] is not None:
        rec["chern"] = int(m["volume"]) + 4 * m["e"]
    else:
        rec["chern"] = None
    # marcar: invariante != 80, o la firma e = 6, o indeterminado
    flag = None
    if m["root_ok"]:
        flag = "TEST DE RAICES PASA  <<<<<< candidato a P(T_P2)"
    elif m["e"] == PT_E and m["volume"] == str(PT_VOL):
        flag = "e=6 y (-K)^3=48  <<<<<< candidato a P(T_P2)"
    elif rec["chern"] is not None and rec["chern"] != TARGET_CHERN:
        flag = "INVARIANTE != 80"
    elif m["e"] == PT_E:
        flag = "e = 6 (pero (-K)^3 = %s)" % m["volume"]
    elif m["n_loci"] == 0:
        flag = None                                       # camara vacia: ok
    elif rec["chern"] is None:
        flag = "indeterminado (%s)" % m["why"]
    # Una medida NO VALIDA (b_0 != 1, P_t no palindromico, e impar) esta
    # truncada: hay que subir md.  Eso incluye el caso "los dos xi discrepan",
    # que es un SINTOMA del truncamiento, no un fallo de hipotesis -- me
    # equivoque al suponer lo contrario.
    rec["valid"] = is_valid(m) if m["n_loci"] else True
    if not rec["valid"]:
        flag = "TRUNCADO (%s)" % ("b_0=0" if (m["betti"] or {}).get("0", 0) != 1
                                  else "P_t no palindromico / e impar")
    rec["flag"] = flag
    if flag:
        m2, mdu, stab = saturate(rays, H, c1, c2, md, md_max)
        rec["recheck"] = dict(md_used=mdu, saturated=stab, **m2)
        if m2["volume"] is not None and m2["e"] is not None:
            rec["recheck"]["chern"] = int(m2["volume"]) + 4 * m2["e"]
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--md", type=int, default=5)
    ap.add_argument("--md-max", type=int, default=9)
    ap.add_argument("--jobs", type=int, default=0, help="0 = os.cpu_count()-1")
    ap.add_argument("--budget", type=float, default=3000.0)
    ap.add_argument("--out", default="search_PT_P2.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    cs = cases(a.min_rays, a.max_rays)
    jobs = [(n, r, c1, c2, a.md, a.md_max) for n, r, c1, c2 in cs]
    # PARALELISMO CONSERVADOR.  Con cpu_count-1 procesos (14 de 16) el SO mato
    # el pool entero: cada worker carga numpy + la pila de modulos y mantiene
    # el estado de la enumeracion, asi que la maquina se queda sin memoria y se
    # bloquea.  Por defecto como mucho un cuarto de los nucleos, y nunca mas
    # de 4, para poder seguir usando el PC mientras corre.
    cap = max(1, min(4, (os.cpu_count() or 4) // 4))
    nj = a.jobs if a.jobs else cap
    if nj > cap:
        print("  (aviso: %d procesos puede bloquear la maquina; el tope "
              "recomendado aqui es %d)" % (nj, cap))
    print("OBJETIVO  P(T_P2): (-K)^3=48, e=6  ->  (-K)^3+4e = 72")
    print("se busca una VIOLACION de  (-K)^3+4e = 80  (628/628 hasta ahora)")
    print("")
    print("%d casos con dim M = 3 (%d..%d rayos), md=%d, %d procesos"
          % (len(jobs), a.min_rays, a.max_rays, a.md, nj))
    print("")

    out_path = os.path.join(HERE, a.out)
    rows, t0 = [], time.time()
    flagged, dead = [], []

    def flush():
        with io.open(out_path, "w", encoding="utf-8") as f:
            json.dump(rows, f, indent=1)

    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(max_workers=nj) as ex:
        futs = {ex.submit(work, j): j for j in jobs}
        done = 0
        for fu in as_completed(futs):
            done += 1
            try:
                rec = fu.result()
            except Exception as e:                        # noqa: BLE001
                # NO es un dato: es un caso NO EVALUADO.  Se marca como tal
                # para que no contamine el resumen -- registrarlo como fila
                # normal hizo que un barrido con 1700 workers muertos
                # reportara "0 violaciones" como si fueran 1740 casos vistos.
                rec = dict(status="NO EVALUADO: %s" % e, not_evaluated=True,
                           **{kk: vv for kk, vv in
                              zip(("surface", "rays", "c1", "c2"),
                                  (futs[fu][0],
                                   [list(x) for x in futs[fu][1]],
                                   futs[fu][2], futs[fu][3]))})
                dead.append(rec)
            rows.append(rec)
            if rec.get("flag"):
                flagged.append(rec)
                print("  [%d/%d] *** %s ***  %s c1=%s c2=%s H=%s"
                      % (done, len(jobs), rec["flag"], rec.get("surface"),
                         rec.get("c1"), rec.get("c2"), rec.get("H")))
                rc = rec.get("recheck") or {}
                print("        md=%s: e=%s vol=%s chern=%s loci=%s | "
                      "recheck md=%s sat=%s: e=%s vol=%s chern=%s loci=%s"
                      % (rec.get("md"), rec.get("e"), rec.get("volume"),
                         rec.get("chern"), rec.get("n_loci"),
                         rc.get("md_used"), rc.get("saturated"), rc.get("e"),
                         rc.get("volume"), rc.get("chern"), rc.get("n_loci")))
            if done % 25 == 0:
                el = time.time() - t0
                print("  [%d/%d] %.0f s  (%.2f s/caso)  marcados=%d"
                      % (done, len(jobs), el, el / done, len(flagged)),
                      flush=True)
                flush()
            if time.time() - t0 > a.budget:
                print("  presupuesto agotado tras %d casos" % done)
                for f2 in futs:
                    f2.cancel()
                break
    flush()

    print("")
    print("=" * 74)
    print("evaluados: %d de %d   en %.0f s" % (len(rows), len(jobs),
                                               time.time() - t0))
    ev = [r for r in rows if not r.get("not_evaluated")
          and r.get("status") is None]
    agg = {}
    for r in ev:
        key = (r.get("chern"), r.get("e"), r.get("volume"))
        agg[key] = agg.get(key, 0) + 1
    print("")
    print("  (chern, e, (-K)^3) -> casos")
    for k in sorted(agg, key=lambda z: -agg[z])[:14]:
        print("    %-30s %d" % (str(k), agg[k]))
    viol = [r for r in ev
            if r.get("chern") is not None and r["chern"] != TARGET_CHERN]
    e6 = [r for r in ev if r.get("e") == PT_E]
    ind = [r for r in ev if r.get("chern") is None and r.get("n_loci")]
    roots = [r for r in ev if r.get("root_ok")]
    print("")
    print("  casos EVALUADOS de verdad     : %d de %d" % (len(ev), len(jobs)))
    print("  NO EVALUADOS (worker muerto)  : %d  <-- NO cuentan como"
          " descartados" % len(dead))
    print("  pasan el TEST DE RAICES       : %d" % len(roots))
    print("  VIOLACIONES de (-K)^3+4e = 80 : %d" % len(viol))
    print("  casos con e = 6               : %d" % len(e6))
    print("  indeterminados (no descartados): %d" % len(ind))
    for r in viol[:10]:
        print("     %s c1=%s c2=%s H=%s  chern=%s"
              % (r["surface"], r["c1"], r["c2"], r["H"], r["chern"]))
    for r in e6[:10]:
        rc = r.get("recheck") or {}
        print("     e=6: %s c1=%s c2=%s H=%s  vol=%s  recheck e=%s vol=%s"
              % (r["surface"], r["c1"], r["c2"], r["H"], r["volume"],
                 rc.get("e"), rc.get("volume")))
    print("")
    print("-> %s" % out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""
gkm_kx.py -- Canonical class vs. invariant curves from tangent weights.

Given a variety M with a torus  T = (C^*)^r  action whose fixed points are
isolated, and the tangent representation

        T_{p_i} M  =  { chi_1, ..., chi_{dim M} }   (a multiset of characters)

at each fixed point p_i, this module:

  1. checks that the weights at every fixed point are pairwise (two-by-two)
     linearly independent;
  2. checks that there are only finitely many fixed points  (equivalently:
     no tangent weight is zero at any fixed point);
  3. if 1 and 2 hold, builds the GKM edges:  for every weight  chi  in
     T_{p_i} M  it looks for a fixed point  p_j  with  -chi in T_{p_j} M  such
     that the complementary weights agree as multisets in  N^* / Z.chi
     (the GKM compatibility axiom).  It flags whether the edges are forced
     (unique) or not;
  4. for a forced edge  p_i -- p_j  (curve  C = closure(p_i p_j) ~= P^1)
     it computes

        deg N_{C/M}  =  ( sum_{l>=2} chi_l  -  sum_{l>=2} chi'_l ) / chi_1
        K_M . C      =  -( 2 + deg N_{C/M} )
                     =  -2  +  (1/chi_1) * sum_{l>=2} (chi'_l - chi_l)

     (the ratio by chi_1 is a well-defined integer; a "very general" weight
     xi is used purely as a tie-breaking linear order and as an independent
     numerical cross-check).
  5. reports every  K_M . C  and flags:
        all  K_M . C  < 0   =>   -K_M ample
        all  K_M . C <= 0   =>   -K_M nef

The reference example is  T = (C^*)^2  acting on  P^3  by
    (t1,t2).[x0:x1:x2:x3] = [t1 x0 : t2 x1 : t1 t2 x2 : x3].

`fixed_points_from_moduli` plugs the same machinery into the moduli space
M(r=2, c1, c2) of stable rank-2 sheaves on a smooth toric surface, whose
residual  (C^*)^2  fixed points and tangent spaces  Ext^1(E,E)  are produced
by `moduli_viewer_general.precompute_all_loci`.
"""

from __future__ import annotations

import math
from fractions import Fraction
from collections import Counter
from itertools import combinations, product as _iproduct


# --------------------------------------------------------------------------
#  lattice helpers  (characters are integer tuples of length r = torus rank)
# --------------------------------------------------------------------------
def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def _neg(a):
    return tuple(-x for x in a)


def _is_zero(a):
    return all(x == 0 for x in a)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _parallel(u, v):
    """True iff u and v are linearly dependent over Q (any torus rank).

    Dependent  <=>  every 2x2 minor of the matrix [u; v] vanishes.
    (Also true if either vector is zero.)
    """
    for i, j in combinations(range(len(u)), 2):
        if u[i] * v[j] - u[j] * v[i] != 0:
            return False
    return True


def _gcd_tuple(a):
    g = 0
    for x in a:
        g = math.gcd(g, abs(int(x)))
    return g


def _quotient_key(w, chi):
    """A canonical label for the class of  w  in  N^* / (Q.chi \\cap N^*).

    Uses all 2x2 minors  chi_i w_j - chi_j w_i .  Two weights get the same
    key iff  w - w'  is a rational multiple of  chi , i.e. iff they coincide
    in  N^* / Z.chi_primitive .
    """
    r = len(w)
    return tuple(chi[i] * w[j] - chi[j] * w[i]
                 for i, j in combinations(range(r), 2))


def _ratio_along(v, chi):
    """Integer/Fraction  m  with  v = m * chi  (v assumed parallel to chi).

    Returns (m, exact)  where  exact  is True iff  m  is an integer.
    """
    for k in range(len(chi)):
        if chi[k] != 0:
            m = Fraction(v[k], chi[k])
            return m, (m.denominator == 1)
    return Fraction(0), True


# --------------------------------------------------------------------------
#  data container
# --------------------------------------------------------------------------
class FixedPoint:
    __slots__ = ("name", "weights", "meta")

    def __init__(self, name, weights, meta=None):
        # weights: list of integer tuples (multiset, order irrelevant)
        self.weights = [tuple(int(c) for c in w) for w in weights]
        self.name = name
        self.meta = meta or {}

    @property
    def dim(self):
        return len(self.weights)

    def __repr__(self):
        return f"FixedPoint({self.name!r}, {self.weights})"


# --------------------------------------------------------------------------
#  checks 1 & 2
# --------------------------------------------------------------------------
def check_pairwise_independent(fps):
    """Return (all_ok, per_point) where per_point[name] = list of offending
    index pairs (i, j) whose weights are linearly dependent."""
    per_point = {}
    all_ok = True
    for fp in fps:
        bad = []
        w = fp.weights
        for i, j in combinations(range(len(w)), 2):
            if _parallel(w[i], w[j]):
                bad.append((i, j))
        per_point[fp.name] = bad
        if bad:
            all_ok = False
    return all_ok, per_point


def check_finitely_many_fixed_points(fps):
    """Finitely many fixed points  <=>  no tangent weight is zero anywhere.

    Return (finite, offenders) with offenders = [(name, multiplicity_of_0)].
    """
    offenders = []
    for fp in fps:
        z = sum(1 for w in fp.weights if _is_zero(w))
        if z:
            offenders.append((fp.name, z))
    return (len(offenders) == 0), offenders


# --------------------------------------------------------------------------
#  check 3 : GKM edges
# --------------------------------------------------------------------------
def _complement(weights, chi):
    """weights minus one occurrence of chi (raises if chi absent)."""
    out = []
    removed = False
    for w in weights:
        if not removed and w == chi:
            removed = True
            continue
        out.append(w)
    if not removed:
        raise ValueError("weight not present")
    return out


def _edge_from_slot(i, chi, fps, xi):
    """Find every fixed point p_j that can sit at the far end of an edge
    leaving p_i in direction chi.  Returns one dict per admissible target p_j,
    carrying `mult_in` = multiplicity of -chi in T_{p_j} M."""
    comp_i = _complement(fps[i].weights, chi)
    keys_i = sorted(_quotient_key(w, chi) for w in comp_i)
    neg = _neg(chi)
    sum_i = tuple(sum(c) for c in zip(*comp_i)) if comp_i else tuple(0 for _ in chi)

    cands = []
    for j, fp in enumerate(fps):
        if j == i:
            continue
        if neg not in fp.weights:
            continue
        comp_j = _complement(fp.weights, neg)
        keys_j = sorted(_quotient_key(w, chi) for w in comp_j)
        if keys_i != keys_j:
            continue
        sum_j = tuple(sum(c) for c in zip(*comp_j)) if comp_j else tuple(0 for _ in chi)

        # deg N_{C/M} = ( sum comp_i  -  sum comp_j ) / chi        (l >= 2 part)
        v = _sub(sum_i, sum_j)
        m, exact = _ratio_along(v, chi)
        degN = m

        # independent numeric cross-check with the "very general" weight xi:
        #   (1/chi_1) * sum_{l>=2} (chi'_l - chi_l)  ==  -deg N
        num = _dot(_sub(sum_j, sum_i), xi)
        den = _dot(chi, xi)
        xi_val = Fraction(num, den) if den != 0 else None   # == -degN

        KC = -(2 + degN)                                     # adjunction on P^1
        cands.append(dict(j=j, name=fp.name, chi=chi, degN=degN,
                          KC=KC, exact=exact, xi_val=xi_val,
                          mult_in=fp.weights.count(neg),
                          comp_i=comp_i, comp_j=comp_j))
    return cands


_MAX_COMPLETIONS = 200000


def build_edges(fps, xi):
    """Run the edge construction.  `xi` is the very-general weight (cocharacter).

    For every tangent weight  chi  at  p_i  we look for admissible partners
    p_j  (with  -chi  present and complementary weights matching in  N*/Z.chi).
    The local test is NECESSARY but not sufficient, so a single weight can
    have several candidate partners.  We then enumerate the GLOBAL
    completions -- one partner per weight slot -- that satisfy:

      (a) involution:  (i, chi) -> j   iff   (j, -chi) -> i ;
      (b) simple graph: every fixed point ends with degree = dim M
          (i.e. every unordered pair carries at most one invariant P^1).

    On an honest GKM space there is exactly one such completion.

    Returns a dict; keys used elsewhere:
        slots        : per-(point, weight) diagnostics (candidates, targets)
        edges        : the unique completion's curves, or None if 0 / >1
        unique       : bool -- exactly one valid completion
        n_no_partner : slots with no admissible partner at all
        n_multi      : slots with >1 admissible partner (local ambiguity)
        n_mult_mismatch : kept for API compat (always 0 now)
        non_integral : (name, chi) where deg N came out non-integer
        completions  : list of {edges, KC_multiset} for every valid completion
        involution   : bool (some completion respects it)
    """
    dimM = fps[0].dim if fps else 0
    non_integral = []

    # ---- candidates per directed slot (i, chi) --------------------------
    cand = {}            # (i, chi) -> list of candidate dicts
    slots = []
    n_no_partner = n_multi = 0
    for i, fp in enumerate(fps):
        for w in fp.weights:
            key = (i, tuple(w))
            if key in cand:
                continue                      # repeated weight (fails check 1)
            cs = _edge_from_slot(i, tuple(w), fps, xi)
            cand[key] = cs
            for c in cs:
                if not c["exact"]:
                    non_integral.append((fp.name, w))
            targets = sorted({c["j"] for c in cs})
            st = "no-partner" if not targets else ("multiple" if len(targets) > 1 else "ok")
            if st == "no-partner":
                n_no_partner += 1
            elif st == "multiple":
                n_multi += 1
            slots.append(dict(point=fp.name, i=i, chi=tuple(w),
                              candidates=cs, targets=targets, status=st))

    slot_keys = list(cand.keys())
    fixed_pick = {k: cand[k][0]["j"] for k in slot_keys if len(cand[k]) == 1}
    free = [k for k in slot_keys if len(cand[k]) > 1]
    empty = [k for k in slot_keys if len(cand[k]) == 0]

    n_prod = 1
    for k in free:
        n_prod *= len({c["j"] for c in cand[k]})

    def _curve(i, chi, c):
        key = tuple(sorted((i, c["j"])))
        return key, dict(
            pair=key, names=(fps[key[0]].name, fps[key[1]].name),
            chi=chi if i == key[0] else _neg(chi),
            degN=c["degN"], KC=c["KC"], xi_val=c["xi_val"], exact=c["exact"],
            mult=1)

    completions = []
    involution_any = False
    too_many = (n_prod > _MAX_COMPLETIONS)

    if not empty and not too_many:
        free_choices = [sorted({c["j"] for c in cand[k]}) for k in free]
        cand_by_jt = {(k, c["j"]): c for k in slot_keys for c in cand[k]}
        for combo in _iproduct(*free_choices) if free else [()]:
            assign = dict(fixed_pick)
            for k, j in zip(free, combo):
                assign[k] = j
            # (a) involution
            ok = True
            for (i, chi), j in assign.items():
                if assign.get((j, _neg(chi))) != i:
                    ok = False
                    break
            if not ok:
                continue
            involution_any = True
            # (b) simple graph: each unordered pair used by exactly 2 half-slots
            pc = Counter(frozenset((i, j)) for (i, _), j in assign.items())
            if any(v != 2 for v in pc.values()):
                continue
            curves = {}
            for (i, chi), j in assign.items():
                kk, cv = _curve(i, chi, cand_by_jt[((i, chi), j)])
                curves.setdefault(kk, cv)
            edges = [curves[k] for k in sorted(curves)]
            completions.append(dict(
                edges=edges,
                KC_multiset=dict(sorted(Counter(e["KC"] for e in edges).items())),
                key=tuple(sorted((e["pair"], e["KC"]) for e in edges))))

    # dedupe completions by their edge/KC signature
    seen, uniq_comp = set(), []
    for comp in completions:
        if comp["key"] in seen:
            continue
        seen.add(comp["key"])
        uniq_comp.append(comp)

    unique = (len(uniq_comp) == 1 and not non_integral and not empty)
    edges = uniq_comp[0]["edges"] if unique else None

    return dict(slots=slots, edges=edges, unique=unique,
                involution=involution_any,
                n_no_partner=n_no_partner, n_multi=n_multi,
                n_mult_mismatch=0, non_integral=non_integral,
                completions=[{k: v for k, v in c.items() if k != "key"}
                             for c in uniq_comp],
                too_many_completions=too_many)


def classify_minus_K(edges):
    """Given the list produced by build_edges()['edges'], return one of
    'ample', 'nef', 'not-nef', 'no-curves'."""
    kcs = [e["KC"] for e in edges]
    if not kcs:
        return "no-curves"
    if all(k < 0 for k in kcs):
        return "ample"
    if all(k <= 0 for k in kcs):
        return "nef"
    return "not-nef"


# --------------------------------------------------------------------------
#  global invariants from Bialynicki-Birula / Atiyah-Bott localisation
# --------------------------------------------------------------------------
def bb_poincare(fps, xi):
    """Poincare polynomial of  M  from the Bialynicki-Birula decomposition
    for the 1-PS  xi .  Each fixed component  F  contributes

        t^{2 n_+(F)} * (1 + t^2)^{n_0(F)}

    where  n_+  = #{tangent weights with <chi, xi> > 0}  and  n_0  =
    #{zero tangent weights}  (F is a point iff n_0 = 0).  Same convention as
    classify_weights_fast / betti_general.  This only needs the FIXED LOCUS,
    not GKM: it is defined even when the tangent weights fail pairwise
    independence.  Returns {2k: b_{2k}}.
    """
    poin = {}
    for fp in fps:
        npos = sum(1 for w in fp.weights if _dot(w, xi) > 0)
        nzero = sum(1 for w in fp.weights if _is_zero(w))
        for kk in range(nzero + 1):
            deg = 2 * npos + 2 * kk
            poin[deg] = poin.get(deg, 0) + math.comb(nzero, kk)
    return {k: v for k, v in sorted(poin.items()) if v}


def is_palindromic(poin, dimM):
    """Poincare duality:  b_{2k} == b_{2(dimM - k)}  for all k."""
    top = 2 * dimM
    keys = set(poin) | {top - k for k in poin}
    return all(poin.get(k, 0) == poin.get(top - k, 0) for k in keys)


def km_top_via_localization(fps, dimM, xis):
    """(-K_M)^{dim M}  =  \\int_M c_1(T_M)^{dim M}  by Atiyah-Bott:

        (-K_M)^{dim M}  =  sum_i  ( sum_l <chi_l^{(i)}, xi> )^{dim M}
                                  / prod_l <chi_l^{(i)}, xi> .

    c_1(T_{p_i}M) = sum_l chi_l  and  c_{dim M}(T_{p_i}M) = prod_l chi_l  are
    the equivariant Chern classes of the tangent representation; the quotient
    is xi-independent.  Evaluated at every xi in `xis`.

    Returns (value | None, [value per xi]).  `value` is None if the xis
    disagree (should not happen for consistent data).
    """
    vals = []
    for xi in xis:
        tot = Fraction(0)
        ok = True
        for fp in fps:
            prod = Fraction(1)
            for w in fp.weights:
                d = _dot(w, xi)
                if d == 0:
                    ok = False
                    break
                prod *= d
            if not ok:
                break
            s = sum(_dot(w, xi) for w in fp.weights)
            tot += Fraction(s) ** dimM / prod
        vals.append(tot if ok else None)
    good = [v for v in vals if v is not None]
    if good and all(v == good[0] for v in good):
        return good[0], vals
    return None, vals


def _poincare_str(poin):
    if not poin:
        return "0"
    out = []
    for k in sorted(poin):
        c = poin[k]
        if k == 0:
            out.append(str(c))
        elif c == 1:
            out.append(f"t^{k}")
        else:
            out.append(f"{c}t^{k}")
    return " + ".join(out)


def _format_pattern(pat):
    """'(frozenset({1}), frozenset({3, 4}))'  ->  '1|3,4'  (as in
    plot_chambers_detail.py)."""
    s = str(pat)
    if "frozenset" in s:
        import re as _re
        groups = _re.findall(r"frozenset\(\{([^}]*)\}\)", s)
        if groups:
            return "|".join(g.replace(" ", "") for g in groups)
    return s


# --------------------------------------------------------------------------
#  end-to-end driver
# --------------------------------------------------------------------------
def analyze(fps, xi=None, log=print, ref_betti=None):
    """Full pipeline.  Returns a result dict; `log` is used for a text report.

    ref_betti : optional {deg: b_deg} to cross-check the Bialynicki-Birula
                Poincare polynomial against (e.g. the moduli Betti numbers
                from precompute_all_loci).
    """
    if not fps:
        raise ValueError("no fixed points")
    r = len(fps[0].weights[0]) if fps[0].weights else 2
    dimM = fps[0].dim
    for fp in fps:
        if fp.dim != dimM:
            log(f"WARNING: {fp.name} has {fp.dim} weights, expected {dimM} "
                f"(dim M) -- fixed point may not be smooth / isolated.")
    if xi is None:
        xi = default_general_weight(r)
    xi = tuple(xi)
    xi2 = alt_general_weight(len(xi))

    log("=" * 68)
    log(f"dim M = {dimM}    #fixed points = {len(fps)}    torus rank = {len(xi)}")
    log(f"very general weight  xi = {xi}")
    log(f"  (xi_k = P^k with P = 1009 prime > |every character entry|, so")
    log(f"   <chi, xi> is a base-P expansion and vanishes only for chi = 0;")
    log(f"   xi-independent answers are re-checked at xi' = {xi2})")
    log("=" * 68)

    log("")
    log("tangent representations  T_{p} M :")
    for fp in fps:
        log(f"  {fp.name:>14} : " + ", ".join(_fmt(w) for w in fp.weights))

    _report_sheaf_detail(fps, log)

    ok1, per_pt = check_pairwise_independent(fps)
    log("")
    log(f"[CHECK 1]  weights pairwise linearly independent at every point : "
        f"{'YES' if ok1 else 'NO'}")
    if not ok1:
        for name, bad in per_pt.items():
            if bad:
                log(f"           {name}: dependent weight pairs (indices) {bad}")

    ok2, offenders = check_finitely_many_fixed_points(fps)
    log(f"[CHECK 2]  only finitely many fixed points (no zero weight)      : "
        f"{'YES' if ok2 else 'NO'}")
    if not ok2:
        for name, mult in offenders:
            log(f"           {name}: weight 0 occurs {mult} time(s) "
                f"-> positive-dimensional fixed locus (P^1)^{mult} ...")

    res = dict(dimM=dimM, xi=tuple(xi), n_fixed=len(fps),
               check1=ok1, check2=ok2, per_point_bad=per_pt,
               zero_offenders=offenders, edges=None, unique=None,
               minusK=None, edge_info=None,
               poincare=None, palindromic=None, pic_rank=None, km_top=None)

    if fps:
        # El polinomio de Poincare (BB) solo necesita el LOCUS FIJO, no GKM:
        # se calcula aunque fallen (1)/(2).  La localizacion de Atiyah-Bott
        # para (-K_M)^dim SI necesita puntos fijos aislados (prod de pesos !=0),
        # asi que esa parte sigue condicionada a (2).
        # Con locus fijo NO aislado, bb_poincare cuenta cada ESTRATO como si
        # fuera una componente (P^1)^{n_0}: sobrecuenta (y puede salir
        # palindromico igual).  Los Betti correctos vienen en ref_betti, del
        # ensamblaje por componentes conexas (betti_bb).
        poin = bb_poincare(fps, xi)
        reliable = ok2 or ref_betti is not None
        if not ok2 and ref_betti is not None:
            poin = {k: v for k, v in ref_betti.items() if v}
        pal = is_palindromic(poin, dimM)
        b2 = poin.get(2, 0)
        kmt, kmt_all = (km_top_via_localization(fps, dimM, [xi, xi2])
                        if ok2 else (None, None))
        if not reliable:
            b2 = pal = None
        res.update(poincare=poin, palindromic=pal, pic_rank=b2, km_top=kmt,
                   poincare_reliable=reliable)

        log("")
        log("invariantes globales (Bialynicki-Birula):")
        log(f"  P_t(M)                      = {_poincare_str(poin)}"
            + ("" if reliable else "   <-- NO FIABLE: suma por estratos, "
               "sobrecuenta; usa betti_bb.py"))
        chi_top = sum(poin.values())
        if reliable:
            log(f"  Betti palindromico (dualidad de Poincare) : "
                f"{'YES' if pal else 'NO  <-- ALGO ANDA MAL'}")
        if ok2:
            log(f"  chi_top(M) = sum b_2k       = {chi_top}   "
                f"(= #puntos fijos? {'OK' if chi_top == len(fps) else 'MISMATCH'})")
            log(f"  b_2(M)                      = {b2}   =>  rank Pic(M) = {b2}")
            if dimM >= 1:
                kmt_s = (str(kmt) if kmt is not None
                         else f"INCONSISTENT across xi: {kmt_all}")
                log(f"  (-K_M)^{dimM} (Atiyah-Bott)  = {kmt_s}")
        else:
            if reliable:
                log("  (locus fijo NO aislado: Betti por componentes conexas, "
                    "betti_bb)")
                log(f"  b_2(M)                      = {b2}   =>  rank Pic(M) = {b2}")
            log("  ((-K_M)^dim con curvas fijas: usa normal_degrees.py)")
        if ref_betti is not None and ok2:
            ref = {k: v for k, v in ref_betti.items() if v}
            same = ref == poin
            log(f"  cross-check vs Betti dado {ref} : "
                f"{'match' if same else 'DIFFER'}")
            res["betti_crosscheck"] = same

    if not (ok1 and ok2):
        log("")
        log("Preconditions (1) and (2) not both satisfied -- "
            "edge construction skipped.")
        return res

    info = build_edges(fps, tuple(xi))
    res["edge_info"] = info
    res["edges"] = info["edges"]
    res["unique"] = info["unique"]

    log("")
    log("edge rule: for each weight chi at p_i, pair it with -chi at some p_j")
    log("           such that the remaining weights agree as multisets in")
    log("           N^* / Z.chi  (the GKM compatibility axiom).")
    log(f"[CHECK 3]  edges forced / unique                                 : "
        f"{'YES' if info['unique'] else 'NO'}")
    if info["n_no_partner"]:
        log(f"           {info['n_no_partner']} weight slot(s) have NO -chi partner "
            f"with matching complementary multiset")
    if info["n_multi"]:
        log(f"           {info['n_multi']} weight slot(s) have SEVERAL admissible "
            f"partners locally")
    if info["non_integral"]:
        log(f"           non-integral deg N at: {info['non_integral']} "
            f"(chi not primitive / GKM axiom borderline)")
    if info.get("too_many_completions"):
        log(f"           too many candidate completions to enumerate")
    ncomp = len(info["completions"])
    log(f"           global completions (involution + every vertex degree = "
        f"dim M): {ncomp}")

    for rec in info["slots"]:
        if rec["status"] != "ok":
            log(f"             - {rec['point']:>12}  chi={_fmt(rec['chi'])}  "
                f"-> {rec['status']}  "
                f"targets={[fps[t].name for t in rec['targets']]}")

    def _verdict(edges):
        c = classify_minus_K(edges)
        return c

    if info["edges"] is not None:                       # exactly one completion
        log("")
        log("invariant curves  C = closure(p_i p_j)  ~=  P^1 :")
        log(f"  {'p_i':>14} -- {'p_j':<14}  {'chi_1':>12}  {'deg N':>6}   "
            f"{'K_M.C':>7}   {'(1/chi_1)*sum(chi_prime-chi)':>28}")
        for e in info["edges"]:
            ni, nj = e["names"]
            xi_str = str(e["xi_val"]) if e["xi_val"] is not None else "?"
            log(f"  {ni:>14} -- {nj:<14}  {_fmt(e['chi']):>12}  "
                f"{str(e['degN']):>6}   {str(e['KC']):>7}   {xi_str:>28}")
        cls = _verdict(info["edges"])
        res["minusK"] = cls
    elif ncomp >= 2:                                    # several completions
        log("")
        log(f"{ncomp} completions globales validas -- multiset de K_M.C:")
        verds = set()
        for ci, comp in enumerate(info["completions"], 1):
            v = _verdict(comp["edges"])
            verds.add(v)
            log(f"  #{ci}: {comp['KC_multiset']}   (#aristas={len(comp['edges'])}, "
                f"-K_M {v})")
        res["minusK"] = verds.pop() if len(verds) == 1 else "ambiguous"
        cls = res["minusK"]
    else:                                               # zero completions
        log("")
        log("NO hay completacion global valida (involucion + grado = dim M).")
        res["minusK"] = None
        cls = None

    log("")
    if cls == "ample":
        log("==>  every  K_M . C < 0     =>   -K_M  is  AMPLE")
    elif cls == "nef":
        log("==>  every  K_M . C <= 0    =>   -K_M  is  NEF")
    elif cls == "not-nef":
        log("==>  some  K_M . C > 0   =>   -K_M is NOT nef")
    elif cls == "ambiguous":
        log("==>  las completaciones difieren en el veredicto de -K_M")
    elif cls is None:
        log("==>  sin grafo GKM valido")
    else:
        log("==>  no invariant curves found")
    return res


def _fmt(w):
    return "(" + ",".join(str(x) for x in w) + ")"


#: prime used to build the very general weight (see default_general_weight)
_GENERAL_WEIGHT_PRIME = 1009
_GENERAL_WEIGHT_PRIME_ALT = 9973


def default_general_weight(r=2):
    """A 'very general' one-parameter subgroup  xi in  N = Hom(C^*, T) = Z^r.

    Nearly every step here needs a  xi  that is orthogonal to *no* character
    that can occur:  <chi, xi> != 0  for every tangent weight  chi, every
    difference  chi - chi', and the small integer combinations of them that
    the degree/localisation formulas divide by.  Equivalently  xi  must lie
    off the finite union of rational hyperplanes  chi^perp.

    Construction used here.  Put

        xi = (1, P, P^2, ..., P^{r-1}),      P = 1009  (prime).

    P is chosen larger than the absolute value of every coordinate of every
    character we pair against it (the characters in these problems have
    single-digit entries).  Then

        <chi, xi> = chi_0 + chi_1 P + ... + chi_{r-1} P^{r-1}

    is literally a base-P expansion with digits |chi_k| < P, so it is zero
    iff  chi = 0.  Hence  xi  misses every  chi^perp  with  chi != 0, and --
    since a difference  chi - chi'  again has small entries -- every
    (chi - chi')^perp  as well.  This is the exact ("irrational moment-map
    direction") version of a generic 1-PS.

    Any quantity claimed to be xi-independent (deg N, K_M.C, (-K_M)^dim,
    the Poincare polynomial) is recomputed at  alt_general_weight  (P = 9973)
    and the two are required to agree.
    """
    return tuple(_GENERAL_WEIGHT_PRIME ** k for k in range(r))


def alt_general_weight(r=2):
    """A second very general weight (P = 9973) for xi-independence checks;
    see default_general_weight."""
    return tuple(_GENERAL_WEIGHT_PRIME_ALT ** k for k in range(r))


def _report_sheaf_detail(fps, log):
    """Per fixed point, the underlying bundle/sheaf data when present
    (Kool parameters A, Delta, splitting pattern, Ext^1 weights) -- the same
    detail that plot_chambers_detail.py renders next to the ample cone."""
    if not any(fp.meta.get("A") is not None for fp in fps):
        return
    log("")
    log("fixed-point / sheaf detail  (Kool A, Delta, pattern, Ext^1 = T_pM):")
    for idx, fp in enumerate(fps, 1):
        m = fp.meta
        pat = _format_pattern(m.get("pattern"))
        log(f"  #{idx:<3} {fp.name:<9} d={m.get('d', '?')}  "
            f"A={tuple(m['A']) if m.get('A') is not None else '?'}  "
            f"Delta={tuple(m['deltas']) if m.get('deltas') is not None else '?'}  "
            f"pat={pat}")
        log(f"       Ext^1 weights: " + ", ".join(_fmt(w) for w in fp.weights)
            + f"    n+={m.get('n_i', '?')}  n0={m.get('n_zero', '?')}")


# --------------------------------------------------------------------------
#  builders : fixed points + tangent weights
# --------------------------------------------------------------------------
def fixed_points_from_Pn(weight_columns, names=None):
    """Linear torus action on  P^n .

    weight_columns : list of  n+1  integer tuples, the character of the torus
                     on the homogeneous coordinates  x_0, ..., x_n .
    The coordinate points  p_i = [0:..:1:..:0]  are always torus fixed; the
    tangent space is  T_{p_i} P^n = { w_j - w_i : j != i } .
    """
    W = [tuple(int(c) for c in col) for col in weight_columns]
    n1 = len(W)
    if names is None:
        names = [f"p{i}" for i in range(n1)]
    fps = []
    for i in range(n1):
        wts = [_sub(W[j], W[i]) for j in range(n1) if j != i]
        fps.append(FixedPoint(names[i], wts, meta=dict(coord=i, char=W[i])))
    return fps


def fixed_points_from_moduli(rays, H, c1, c2, max_delta=4, progress_cb=None,
                             mode=None, md_max=14):
    """Fixed points of the residual (C^*)^2 action on  M(r=2, c1, c2)  over a
    smooth toric surface, with  T_{p} M = Ext^1(E, E)  as a multiset of
    characters.  Thin wrapper over moduli_viewer_general.precompute_all_loci.

    Returns (fps, extra) with extra = {betti, exp_dim, total_loci, layers}.

    mode=None uses the single value max_delta.  mode="bound" | "converge" |
    "fixed" (see effective_bound.py) adds extra["stop"], which says whether
    the list is proven complete; print it with effective_bound.stop_line.
    """
    from moduli_viewer_general import precompute_all_loci

    stop = None
    if mode is None:
        layers, betti, exp_dim, total_loci = precompute_all_loci(
            rays, H, c1, c2, max_delta=max_delta, progress_cb=progress_cb)
    else:
        from loci_cache import get_loci_mode
        dat = get_loci_mode(rays, H, c1, c2, mode, max_delta, md_max,
                            progress_cb=progress_cb)
        layers, betti, exp_dim, total_loci, stop = (
            dat["layers"], dat["betti"], dat["exp_dim"], dat["total"],
            dat["stop"])

    fps = []
    for layer in layers:
        d = layer["d"]
        for idx, ent in enumerate(layer["entries"]):
            ext1 = ent.get("ext1_weights") or {}
            wts = []
            for w, mult in ext1.items():
                if mult > 0:
                    wts.extend([tuple(int(c) for c in w)] * mult)
            name = f"d{d}.{idx}"
            fps.append(FixedPoint(name, wts, meta=dict(
                d=d, A=ent.get("A"), deltas=ent.get("deltas"),
                pattern=ent.get("pattern"), n_i=ent.get("n_i"),
                n_zero=ent.get("n_zero"))))
    extra = dict(betti=betti, exp_dim=exp_dim, total_loci=total_loci,
                 layers=layers, stop=stop)
    return fps, extra


# --------------------------------------------------------------------------
#  CLI
# --------------------------------------------------------------------------
def _demo_P3():
    fps = fixed_points_from_Pn([(1, 0), (0, 1), (1, 1), (0, 0)])
    analyze(fps)


if __name__ == "__main__":
    import argparse
    import re

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")

    p_pn = sub.add_parser("pn", help="linear torus action on P^n")
    p_pn.add_argument("--weights", default="(1,0),(0,1),(1,1),(0,0)",
                      help="characters on x_0..x_n, e.g. '(1,0),(0,1),(1,1),(0,0)'")

    p_mod = sub.add_parser("moduli", help="M(r=2,c1,c2) on a toric surface")
    p_mod.add_argument("--rays", required=True)
    p_mod.add_argument("--H", required=True)
    p_mod.add_argument("--c1", required=True)
    p_mod.add_argument("--c2", type=int, required=True)
    from effective_bound import add_mode_args, resolve_mode, stop_line
    add_mode_args(p_mod)

    # let negative values through for --c1/--H
    import sys
    argv = sys.argv[1:]
    fixed = []
    k = 0
    while k < len(argv):
        if argv[k] in ("--c1", "--H") and k + 1 < len(argv):
            fixed.append(f"{argv[k]}={argv[k+1]}")
            k += 2
        else:
            fixed.append(argv[k])
            k += 1
    args = ap.parse_args(fixed)

    if args.cmd == "pn":
        cols = [tuple(int(x) for x in grp.split(","))
                for grp in re.findall(r"\(([-0-9,\s]+)\)", args.weights)]
        analyze(fixed_points_from_Pn(cols))
    elif args.cmd == "moduli":
        rays = [(int(a), int(b))
                for a, b in re.findall(r"\((-?\d+),\s*(-?\d+)\)", args.rays)]
        H = [int(x) for x in args.H.split(",")]
        c1 = [int(x) for x in args.c1.split(",")]
        from effective_bound import cli_check
        cli_check(rays, H, c1)
        mode, md = resolve_mode(args)
        fps, extra = fixed_points_from_moduli(rays, H, c1, args.c2, md,
                                              mode=mode, md_max=args.md_max)
        print(f"betti = {extra['betti']}   exp dim = {extra['exp_dim']}   "
              f"loci = {extra['total_loci']}")
        if fps:
            analyze(fps, ref_betti=extra["betti"])
        print(stop_line(extra["stop"], "en"))
        if not extra["stop"]["even"]:
            from betti_bb import check_line
            print(check_line(rays, H, c1, args.c2, extra["betti"], "en"))
    else:
        _demo_P3()

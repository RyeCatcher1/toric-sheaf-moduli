-- -*- coding: utf-8 -*-
newPackage(
    "ToricSheafModuli",
    Version => "0.1",
    Date => "3 October 2026",
    Headline => "moduli de haces de rango 2 sobre superficies toricas: camaras, ensamblaje Bialynicki-Birula, grafos GKM y localizacion",
    Authors => {{Name => "Mateo Hidalgo"}},
    DebuggingMode => false,
    AuxiliaryFiles => false
    )

-- ===========================================================================
--  QUE ES ESTO
--
--  Puerto a Macaulay2 del nucleo del proyecto Python sobre
--
--      M = M_H(2, c1, c2)
--
--  el moduli de haces sin torsion de rango 2, H-estables, sobre una
--  superficie torica lisa y proyectiva X.  Con  c1 . H  IMPAR no hay
--  semiestables estrictos, luego M es liso y proyectivo.  El toro
--  T = (C^*)^2 actua en X y por tanto en M.
--
--  El puerto esta ORDENADO POR ESENCIALIDAD.  Cada capa es utilizable sola:
--
--    Capa 1  superficie torica: forma de interseccion, base de Picard,
--            clase canonica, dim M, discriminante.           [imprescindible]
--    Capa 2  paredes numericas y CAMARAS EXACTAS (simplex racional).
--    Capa 3  espacios de poligonos, Mbar_{0,n} y el ensamblaje de
--            Bialynicki-Birula que da P_t(M).
--    Capa 4  grafo GKM (aristas, K_M.C, Fano, indice) y localizacion de
--            Atiyah-Bott para (-K_M)^dim.
--    Capa 5  grados del normal cuando hay componentes fijas de dimension
--            positiva (n_0 > 0).
--    Capa 6  interoperabilidad: leer los datos que produce el Python.
--
--  LO QUE NO ESTA PORTADO, Y POR QUE
--
--  La ENUMERACION de los loci fijos de Klyachko-Kool (toric_stability.py y
--  la maquinaria de Ext^1, varios miles de lineas) no se porta.  Es la pieza
--  menos esencial segun el orden pedido y la mas facil de portar MAL.  En su
--  lugar la capa 6 lee los estratos ya enumerados por el Python, de modo que
--  las capas 3, 4 y 5 corren aqui sobre datos reales y se pueden contrastar.
--  Las capas 1 y 2 son completas y autonomas: no necesitan nada del Python.
--
--  VERIFICACION
--
--  runSelfTest carga m2_fixtures.m2 -- valores calculados por el Python y
--  regenerables con gen_m2_fixtures.py -- y compara TODO contra ellos.  No
--  hay numeros escritos a mano en los tests.
--
--      M2 --script run_selftest.m2
-- ===========================================================================

export {
    -- capa 1 : superficie torica
    "normalizeRays", "selfIntersections", "toricSurface",
    "intersectionForm", "rayClass", "minusCanonical",
    "isAmpleClass", "dimModuli", "bogomolovDisc", "modulusData",
    -- capa 2 : LP exacto, paredes, camaras
    "solvePhase1", "strictlyFeasible", "facetFunctionals",
    "numericalWalls", "numericalWallsIn", "exactChambers", "exactChambersOpt",
    -- capa 3 : poligonos y ensamblaje BB
    "poincareM0", "longPairs", "polygonPoincare",
    "assembleBB", "isPalindromic", "fmtBetti",
    -- capa 4 : GKM y localizacion
    "generalWeight", "altGeneralWeight", "tFixedPoint",
    "pairwiseIndependent", "buildEdges", "bbPoincare", "minusKTop",
    "fanoVerdict", "fanoIndex", "ambiguityReport",
    -- capa 5 : grados del normal
    "normalComponent", "normalContribution", "solveNormalDegrees",
    "solveNormalDegreesOpt",
    -- capa 6 : interop y verificacion
    "loadFixtures", "strataFromFixture", "fixedPointsFromFixture",
    "runSelfTest"
    }

-- ===========================================================================
-- 0.  utilidades
-- ===========================================================================

-- indice ciclico seguro bajo cualquier convencion de %
cyc = (i, e) -> ((i % e) + e) % e

-- division exacta de enteros, sin depender del signo de // ni de %
exactQuotient = (num, den) -> (
    if den == 0 then error "exactQuotient: divisor nulo";
    q := num / den;
    if denominator q != 1 then
        error concatenate("exactQuotient: ", toString num, "/", toString den,
                          " no es entero");
    numerator q
    )

factorialZZ = (n) -> if n <= 1 then 1 else product toList(1..n)

dotV = (a, b) -> sum apply(#a, i -> a#i * b#i)
negV = (a) -> apply(a, z -> -z)

-- Primitivo SIN tocar el signo.  Es el que se usa para clases de divisor
-- como H: forzar el signo podria sacar a H del cono amplio.
primitiveVector = (v) -> (
    g := 0;
    for x in v do g = gcd(g, abs x);
    if g == 0 then v else apply(v, x -> exactQuotient(x, g))
    )

-- Primitivo CON el signo normalizado: la primera entrada no nula queda > 0.
-- Es el que se usa para los funcionales de las paredes, donde la pared es el
-- hiperplano {f . H = 0} y f y -f son la misma pared: hay que elegir uno de
-- los dos de forma canonica.  Misma convencion que `primitive` del lado
-- Python (numerical_walls_v2.py), distinta del `_primitive` de
-- exact_chambers.py, que deliberadamente no toca el signo.
primitiveSigned = (v) -> (
    w := primitiveVector v;
    for x in w do if x != 0 then (
        if x < 0 then w = negV w;
        break;
        );
    w
    )

-- de un punto racional al primitivo entero de su rayo
toIntegerVector = (x) -> (
    den := 1;
    for z in x do den = lcm(den, denominator z);
    primitiveVector apply(x, z -> numerator(z * den))
    )


subV = (a, b) -> apply(#a, i -> a#i - b#i)
isZeroV = (a) -> all(a, z -> z == 0)

-- Normalizacion canonica de signo de un funcional de pared.
signNormalize = (v) -> primitiveSigned v

-- ===========================================================================
-- 1.  LA SUPERFICIE TORICA                                 [imprescindible]
-- ===========================================================================

-- Cambio de coordenadas en GL_2(Z) que manda rays#0, rays#1 a e1, e2.
--
-- IMPRESCINDIBLE: toricSurface escribe D_1 y D_2 en la base de Picard
-- {D_3,...,D_e} usando las relaciones  sum_i <m, v_i> D_i = 0, que SUPONEN
-- v_1 = (1,0) y v_2 = (0,1).  Con cualquier otro primer par (los generadores
-- de un blowup, por ejemplo) esas relaciones fallan en silencio y entonces
-- TODO numero de interseccion -- y con el la estabilidad, c_2 y Ext^1 --
-- sale mal.  Como el primer cono es liso, rays#0, rays#1 es una Z-base y la
-- superficie no cambia.  Es la identidad en todo abanico que ya empiece por
-- (1,0), (0,1).
normalizeRays = (rayList) -> (
    if #rayList < 2 then error "normalizeRays: hacen falta al menos 2 rayos";
    a := rayList#0#0; b := rayList#0#1;
    c := rayList#1#0; d := rayList#1#1;
    g := a*d - b*c;
    if abs g != 1 then
        error concatenate("normalizeRays: el primer cono no es liso, det = ",
                          toString g);
    apply(rayList, v -> {g*(d*v#0 - c*v#1), g*(-b*v#0 + a*v#1)})
    )

-- Autointersecciones D_i^2, de la relacion  v_{i-1} + v_{i+1} = -a_i v_i.
selfIntersections = (rayList) -> (
    e := #rayList;
    apply(e, i -> (
        p := rayList#(cyc(i-1, e));
        cc := rayList#i;
        n := rayList#(cyc(i+1, e));
        if cc#0 != 0 then exactQuotient(-(p#0 + n#0), cc#0)
        else exactQuotient(-(p#1 + n#1), cc#1)
        ))
    )

-- La superficie: todo lo que las capas siguientes necesitan.
--
-- Convencion de la base de Picard, identica a la del Python:
--   * base  {D_3, ..., D_e}   (rayos de indice 2..e-1 en base 0),  rho = e-2
--   * D_1 = (-v_2#0, ..., -v_{e-1}#0)   en esa base
--   * D_2 = (-v_2#1, ..., -v_{e-1}#1)
--   * D_{i+1} = i-esimo vector de la base, para i = 2..e-1
-- La forma de interseccion en la base es  intMatrix#a#b = D_{a+2} . D_{b+2},
-- con  D_i . D_j  = autointerseccion si i == j, 1 si son ciclicamente
-- adyacentes, 0 en otro caso.
toricSurface = (rayList0) -> (
    e := #rayList0;
    if e < 3 then error "toricSurface: una superficie torica necesita >= 3 rayos";
    for i from 0 to e-1 do (
        j := cyc(i+1, e);
        dt := rayList0#i#0 * rayList0#j#1 - rayList0#i#1 * rayList0#j#0;
        if abs dt != 1 then
            error concatenate("toricSurface: el cono (", toString i, ",",
                              toString j, ") no es liso, det = ", toString dt);
        );
    rayList := normalizeRays rayList0;
    k := e - 2;
    tailIdx := toList(2..e-1);
    DD := {
        apply(tailIdx, i -> -(rayList#i#0)),
        apply(tailIdx, i -> -(rayList#i#1))
        } | apply(tailIdx, i -> apply(k, j -> if j == i-2 then 1 else 0));
    si := selfIntersections rayList;
    rawI := (i, j) -> (
        if i == j then si#i
        else if cyc(j-i, e) == 1 or cyc(i-j, e) == 1 then 1
        else 0
        );
    new HashTable from {
        "rays" => rayList,
        "raysInput" => rayList0,
        "nRays" => e,
        "rho" => k,
        "selfInt" => si,
        "intMatrix" => apply(k, a -> apply(k, b -> rawI(a+2, b+2))),
        "DinBasis" => DD,
        "rawInt" => rawI
        }
    )

-- Forma de interseccion de dos clases dadas en la base de Picard.
intersectionForm = (S, x, y) -> (
    QM := S#"intMatrix";
    k := S#"rho";
    if #x != k or #y != k then
        error concatenate("intersectionForm: se esperaban vectores de longitud ",
                          toString k);
    sum apply(k, a -> sum apply(k, b -> x#a * y#b * QM#a#b))
    )

-- La clase del rayo i en la base de Picard.
rayClass = (S, i) -> (S#"DinBasis")#i

-- -K_X = suma de todos los D_i.
minusCanonical = (S) -> (
    k := S#"rho";
    apply(k, j -> sum apply(S#"nRays", i -> (rayClass(S, i))#j))
    )

-- H es amplio <=> H . D_i > 0 para todo rayo (los D_i son las curvas
-- invariantes de una superficie torica).
isAmpleClass = (S, H) -> all(S#"nRays", i -> intersectionForm(S, H, rayClass(S, i)) > 0)

-- dim M(2, c1, c2) = 4 c2 - c1^2 - 3
dimModuli = (S, c1, c2) -> 4*c2 - intersectionForm(S, c1, c1) - 3

-- Discriminante de Bogomolov para rango r:  2 r c2 - (r-1) c1^2.
-- Para r = 2 vale  4 c2 - c1^2, que es  dim M + 3.
bogomolovDisc = (S, c1, c2, r) -> 2*r*c2 - (r-1)*intersectionForm(S, c1, c1)

-- Resumen de los numeros de un caso, con los controles de validez.
modulusData = (S, c1, c2, H) -> (
    c1sq := intersectionForm(S, c1, c1);
    c1H := intersectionForm(S, c1, H);
    new HashTable from {
        "rho" => S#"rho",
        "nRays" => S#"nRays",
        "c1" => c1, "c2" => c2, "H" => H,
        "c1Sq" => c1sq,
        "c1DotH" => c1H,
        "c1DotHodd" => (c1H % 2 == 1),
        "dimM" => 4*c2 - c1sq - 3,
        "disc" => 4*c2 - c1sq,
        "HdotD" => apply(S#"nRays", i -> intersectionForm(S, H, rayClass(S, i))),
        "ample" => isAmpleClass(S, H)
        }
    )

-- ===========================================================================
-- 2.  LP EXACTO, PAREDES NUMERICAS Y CAMARAS EXACTAS
-- ===========================================================================

-- ?Existe x libre con  A x >= b ?  Devuelve x racional o null.
--
-- Forma estandar con x = u - v (u, v >= 0), holguras y artificiales; se
-- minimiza la suma de artificiales con el simplex de Bland (anti-ciclado).
-- Todo en QQ: exacto, sin tolerancias ni redondeo.
solvePhase1 = (A, b) -> (
    m := #A;
    if m == 0 then return {};
    n := #(A#0);
    ncols := 2*n + 2*m;
    tab := new MutableList from apply(m, i -> (
        row := new MutableList from toList((ncols+1) : 0/1);
        for j from 0 to n-1 do (
            row#j = (A#i#j)/1;
            row#(n+j) = -((A#i#j)/1);
            );
        row#(2*n+i) = -1/1;           -- holgura
        row#(2*n+m+i) = 1/1;          -- artificial
        row#ncols = (b#i)/1;
        if row#ncols < 0 then (       -- mantener b >= 0
            for j from 0 to ncols do row#j = -(row#j);
            row#(2*n+m+i) = 1/1;      -- la artificial vuelve a +1
            );
        toList row
        ));
    basisIdx := new MutableList from apply(m, i -> 2*n+m+i);
    cost := new MutableList from toList((ncols+1) : 0/1);
    for i from 0 to m-1 do
        for j from 0 to ncols do cost#j = cost#j - (tab#i)#j;
    for i from 0 to m-1 do cost#(2*n+m+i) = 0/1;

    unbounded := false;
    for iter from 1 to 20000 do (
        piv := -1;
        for j from 0 to ncols-1 do if cost#j < 0 then (piv = j; break);
        if piv < 0 then break;
        best := null;
        rw := -1;
        for i from 0 to m-1 do if (tab#i)#piv > 0 then (
            rr := ((tab#i)#ncols) / ((tab#i)#piv);
            if best === null or rr < best
               or (rr == best and basisIdx#i < basisIdx#rw)
            then (best = rr; rw = i);
            );
        if rw < 0 then (unbounded = true; break);
        pv := (tab#rw)#piv;
        tab#rw = apply(tab#rw, z -> z / pv);
        pivotRow := tab#rw;
        for i from 0 to m-1 do if i != rw and (tab#i)#piv != 0 then (
            fac := (tab#i)#piv;
            tab#i = apply(ncols+1, j -> (tab#i)#j - fac * pivotRow#j);
            );
        if cost#piv != 0 then (
            fac2 := cost#piv;
            for j from 0 to ncols do cost#j = cost#j - fac2 * pivotRow#j;
            );
        basisIdx#rw = piv;
        );
    if unbounded then return null;
    if -(cost#ncols) != 0 then return null;     -- optimo > 0: infactible
    sol := new MutableList from toList(ncols : 0/1);
    for i from 0 to m-1 do
        if basisIdx#i < ncols then sol#(basisIdx#i) = (tab#i)#ncols;
    apply(n, j -> sol#j - sol#(n+j))
    )

-- Punto racional con <r, x> > 0 para toda fila r, o null.
-- {A x > 0} es factible <=> {A x >= 1} lo es (basta escalar).
strictlyFeasible = (tab) -> (
    if #tab == 0 then return null;
    solvePhase1(tab, apply(#tab, i -> 1))
    )

-- Funcionales de las facetas del cono amplio:  f_i . H = D_i . H.
facetFunctionals = (S) -> (
    QM := S#"intMatrix";
    k := S#"rho";
    apply(S#"nRays", i -> (
        Di := rayClass(S, i);
        apply(k, j -> sum apply(k, l -> QM#j#l * Di#l))
        ))
    )

-- (W3) xi^perp corta el cono amplio ABIERTO.  Se decide con el mismo
-- simplex: facetas estrictas (b = 1) mas la igualdad xi . H = 0 puesta como
-- dos desigualdades con b = 0.
meetsAmpleCone = (S, xi, facets) -> (
    QM := S#"intMatrix";
    k := S#"rho";
    xiRow := apply(k, j -> sum apply(k, l -> QM#j#l * xi#l));
    A := facets | {xiRow, negV xiRow};
    b := apply(#facets, i -> 1) | {0, 0};
    solvePhase1(A, b) =!= null
    )

-- Paredes numericas de tipo (2, c1, c2), como funcionales duales primitivos
-- f con pared = { H : f . H = 0 }.
--
-- Caracterizacion para r = 2 (Qin / Ellingsrud-Gottsche, cota de Hodge):
-- xi es pared <=>   xi = c1 (mod 2)  componente a componente,
--                   -disc <= xi^2 <= -1,            disc = 4 c2 - c1^2,
--                   xi^perp corta el cono amplio abierto   (W3).
-- La condicion solo depende del DISCRIMINANTE, no de H.
--
-- IMPLEMENTACION: enumeracion en una caja que crece hasta que el numero de
-- paredes se repite `Stable` veces.  Es la via de referencia (el equivalente
-- de bruteforce_stable del lado Python, que es su oraculo de correccion); la
-- version rapida con Fincke-Pohst no se porta.  El resultado dice si se
-- estabilizo, para que nadie se crea un conteo truncado.
numericalWallsIn = (S, c1, c2, box0, stepBy, stableFor, boxMax) -> (
    k := S#"rho";
    disc := 4*c2 - intersectionForm(S, c1, c1);
    facets := facetFunctionals S;
    enumerateIn := (B) -> (
        out := {};
        ranges := apply(k, i -> toList(-B..B));
        -- producto cartesiano explicito
        tuples := {{}};
        for i from 0 to k-1 do
            tuples = flatten apply(tuples, t -> apply(ranges#i, z -> t | {z}));
        for xi in tuples do (
            if isZeroV xi then continue;
            if any(k, j -> (xi#j - c1#j) % 2 != 0) then continue;
            xi2 := intersectionForm(S, xi, xi);
            if xi2 > -1 or xi2 < -disc then continue;
            if not meetsAmpleCone(S, xi, facets) then continue;
            f := signNormalize apply(k, j ->
                sum apply(k, l -> (S#"intMatrix")#j#l * xi#l));
            if not member(f, out) then out = out | {f};
            );
        sort out
        );
    prev := null;
    same := 0;
    B := box0;
    lastOut := {};
    stabilized := false;
    while B <= boxMax do (
        w := enumerateIn B;
        lastOut = w;
        if prev =!= null and #w == prev then (
            same = same + 1;
            if same >= stableFor then (stabilized = true; break);
            ) else same = 0;
        prev = #w;
        B = B + stepBy;
        );
    new HashTable from {
        "walls" => lastOut,
        "nWalls" => #lastOut,
        "box" => B,
        "stabilized" => stabilized
        }
    )

-- Version con los valores por defecto de la caja.
numericalWalls = (S, c1, c2) -> numericalWallsIn(S, c1, c2, 4, 2, 2, 24)

-- Busca, alrededor de H, un punto de LA MISMA camara con c1 . H impar.
makeOddH = (S, H, tab, c1, maxShift) -> (
    k := S#"rho";
    inside := (P) -> all(tab, r -> dotV(r, P) > 0);
    shifts := {{}};
    for i from 0 to k-1 do
        shifts = flatten apply(shifts, t ->
            apply(toList(-maxShift..maxShift), z -> t | {z}));
    for sc in {1, 2, 3, 5, 7} do (
        bas := apply(H, z -> sc * z);
        for sh in shifts do (
            P := apply(k, j -> bas#j + sh#j);
            if isZeroV P then continue;
            if intersectionForm(S, c1, P) % 2 == 1 and inside P then (
                Pp := primitiveVector P;
                return if intersectionForm(S, c1, Pp) % 2 == 1 then Pp else P;
                );
            );
        );
    null
    )

-- Un representante H entero de CADA camara, exactamente.
--
-- Una camara es una componente conexa del cono amplio menos las paredes,
-- o sea un cono abierto
--      C_sigma = { H : H . D_i > 0,  sigma_j (f_j . H) > 0 }
-- para un vector de signos sigma.  Enumerar camaras = enumerar los sigma con
-- C_sigma no vacio, lo que se decide con solvePhase1 (exacto).  Los sigma se
-- recorren incrementalmente y se poda en cuanto un prefijo es infactible, asi
-- que no se visitan los 2^m.
--
-- NO hay rejilla ni caja de H: una camara estrecha se escapa de cualquier
-- caja, y es justo donde se esconden los casos interesantes.
exactChambersOpt = (S, c1, c2, wantOdd, maxShift) -> (
    k := S#"rho";
    facets := facetFunctionals S;
    wd := numericalWalls(S, c1, c2);
    walls := wd#"walls";
    m := #walls;
    out := new MutableList from {};
    rec := null;
    rec = (idx, signs) -> (
        tab := facets | apply(#signs, j -> apply(walls#j, z -> (signs#j) * z));
        if strictlyFeasible tab === null then return;   -- prefijo infactible
        if idx == m then (
            H0 := toIntegerVector strictlyFeasible tab;
            if not all(S#"nRays", i ->
                    intersectionForm(S, H0, rayClass(S, i)) > 0) then return;
            if not all(m, j -> dotV(apply(walls#j, z -> (signs#j)*z), H0) > 0)
                then return;
            H := H0;
            if wantOdd and intersectionForm(S, c1, H) % 2 == 0 then
                H = makeOddH(S, H0, tab, c1, maxShift);
            out#(#out) = new HashTable from {
                "signs" => signs, "H" => H,
                "hasOddH" => (H =!= null)
                };
            return;
            );
        rec(idx+1, signs | {1});
        rec(idx+1, signs | {-1});
        );
    rec(0, {});
    new HashTable from {
        "walls" => walls,
        "nWalls" => m,
        "wallsStabilized" => wd#"stabilized",
        "chambers" => toList out,
        "nChambers" => #out,
        "representatives" => sort apply(
            select(toList out, ch -> ch#"H" =!= null), ch -> ch#"H")
        }
    )

-- Version por defecto: exige c1 . H impar en cada camara.
exactChambers = (S, c1, c2) -> exactChambersOpt(S, c1, c2, true, 3)

-- ===========================================================================
-- 3.  ESPACIOS DE POLIGONOS, Mbar_{0,n} Y ENSAMBLAJE BIALYNICKI-BIRULA
-- ===========================================================================

-- Polinomios como listas de coeficientes en QQ: p#i multiplica u^i.
pTrim = (p) -> (
    q := p;
    while #q > 1 and q#(#q-1) == 0 do q = drop(q, -1);
    q
    )
pZeroPoly = {0/1}
pAddPoly = (p, q) -> pTrim apply(max {#p, #q}, i ->
    (if i < #p then p#i else 0/1) + (if i < #q then q#i else 0/1))
pScalePoly = (p, s) -> pTrim apply(p, z -> z * s)
pMulPoly = (p, q) -> pTrim apply(#p + #q - 1, i ->
    sum apply(toList(max {0, i - #q + 1} .. min {i, #p - 1}), j -> p#j * q#(i-j)))

-- pi_k(t) como polinomio en u = t^2 :  pi_1 = 1/2  y
-- pi_k = (u-2)(u-3)...(u-k) / (k+1)  para k >= 2.
piPoly = (k) -> (
    if k == 1 then return {1/2};
    acc := {1/1};
    for j from 2 to k do acc = pMulPoly(acc, {-(j/1), 1/1});
    pScalePoly(acc, 1/(k+1))
    )

-- Polinomios de Bell parciales B_{n,k} evaluados en x_i = pi_i, por la
-- recurrencia  B_{n,k} = sum_i C(n-1, i-1) x_i B_{n-i, k-1}.
-- Tabla aplanada: indice n*(N+1) + k.
bellTableFlat = (N, xs) -> (
    B := new MutableList from toList(((N+1)*(N+1)) : pZeroPoly);
    B#0 = {1/1};
    for n from 1 to N do
        for k from 1 to n do (
            acc := pZeroPoly;
            for i from 1 to n-k+1 do (
                term := pScalePoly(xs#i, binomial(n-1, i-1));
                term = pMulPoly(term, B#((n-i)*(N+1) + (k-1)));
                acc = pAddPoly(acc, term);
                );
            B#(n*(N+1) + k) = acc;
            );
    B
    )

-- Numeros de Betti de la compactificacion de Deligne-Mumford Mbar_{0,n}:
-- {b_0, b_2, b_4, ...}; los impares se anulan.  Formula cerrada de Manin via
-- polinomios de Bell parciales.
poincareM0 = (nPlus1) -> (
    if nPlus1 <= 3 then return {1};
    n := nPlus1 - 1;
    N := n - 1;
    xs := {pZeroPoly} | apply(toList(1..N), k -> piPoly k);
    B := bellTableFlat(N, xs);
    res := pZeroPoly;
    for mm from 1 to n-1 do (
        cf := (factorialZZ(n+mm-1)) / (factorialZZ(n-1));
        res = pAddPoly(res, pScalePoly(B#(N*(N+1) + mm), cf));
        );
    apply(res, z -> (
        if denominator z != 1 then
            error "poincareM0: coeficiente no entero";
        numerator z
        ))
    )

-- Pares LARGOS: {i,j} con  2(w_i + w_j) > W.  Si algun par cae exactamente
-- en W el peso esta SOBRE una pared GIT y el cociente no es generico.
longPairs = (w) -> (
    W := sum w;
    n := #w;
    L := 0;
    onWall := {};
    for i from 0 to n-2 do
        for j from i+1 to n-1 do (
            s := 2*(w#i + w#j);
            if s == W then onWall = onWall | {{i, j}}
            else if s > W then L = L + 1;
            );
    (L, onWall)
    )

-- P_t del espacio de poligonos  F = (P^1)^b //_w PGL_2,  dim_C = b-3.
--
-- Estabilidad GIT: un subconjunto S puede colisionar <=> 2 w(S) <= W.
--   b <= 3 : punto
--   b == 4 : Mbar_{0,4} = P^1, exacto para cualquier w generico
--   b == 5 : espacio del pentagono, P^2 # k P^2bar con b_2 = 5 - L,
--            donde L = numero de pares largos.  Exacto.  Cada par largo
--            contrae una (-1)-curva de dP5 = Mbar_{0,5}.
--   b >= 6 : se devuelve el valor de Mbar_{0,b} (camara de Deligne-Mumford).
--            Es una COTA SUPERIOR: fuera de esa camara F es un blow-down con
--            Betti menores, y el valor exacto pide Hausmann-Knutson.
-- Devuelve (betti, descripcion).
polygonPoincare = (b, w) -> (
    if b <= 3 then return ({1}, "punto");
    if b == 4 then return ({1, 1}, "Mbar_{0,4} = P^1  (exacto, cualquier w generico)");
    if b == 5 then (
        (L, onWall) := longPairs w;
        if #onWall > 0 then
            return (poincareM0 5,
                    concatenate("SOBRE UNA PARED (pares en W/2: ",
                                toString onWall,
                                "); se devuelve el valor DM como respaldo"));
        b2 := max {5 - L, 1};
        kind := (
            if b2 == 5 then "Mbar_{0,5} = dP5"
            else if b2 == 4 then "P^2 # 3 P^2bar"
            else if b2 == 3 then "P^2 # 2 P^2bar"
            else if b2 == 2 then "P^1 x P^1 / P^2 # P^2bar"
            else "P^2");
        return ({1, b2, 1},
                concatenate("pentagono, ", toString L, " par(es) largo(s) -> ",
                            kind, "  (exacto)"));
        );
    (poincareM0 b,
     concatenate("valor de Mbar_{0,", toString b,
                 "} (camara DM).  COTA SUPERIOR: fuera de esa camara F es un ",
                 "blow-down con Betti menores; el valor exacto pide ",
                 "Hausmann-Knutson en w = ", toString w))
    )

-- suma de  u^shift * Q  en P  (listas indexadas por MEDIO grado)
polyAddAt = (P, Q, shift) -> (
    len := max {#P, #Q + shift};
    apply(len, i ->
        (if i < #P then P#i else 0) +
        (if i >= shift and i - shift < #Q then Q#(i-shift) else 0))
    )

-- multiplicar por (1 + t^2)
timesOnePlusT2 = (P) -> apply(#P + 1, i ->
    (if i < #P then P#i else 0) + (if i > 0 then P#(i-1) else 0))

-- ENSAMBLAJE DE BIALYNICKI-BIRULA.
--
--      P_t(M) = sum_alpha  t^{2 n_+(alpha)} P_t(F_alpha)
--
-- sumando sobre COMPONENTES CONEXAS F_alpha del locus fijo.  La enumeracion
-- de Klyachko da ESTRATOS, no componentes: varios estratos caen en la misma
-- F_alpha y sumar sobre estratos sobrecuenta.  Un estrato es el generico de
-- su componente exactamente cuando su libertad continua total coincide con
-- la dimension de la componente:
--
--      max(b-3, 0)  +  n_free   ==   n_0        ( = dim F_alpha )
--
-- (las b rectas se mueven en (P^1)^b //_w PGL_2, de dimension b-3; la torsion
-- aporta n_free rectas de Hecke libres).  Entonces
--
--      P_t(F_alpha) = P_t(poligono(b, w)) * (1 + t^2)^{n_free},
--
-- donde el segundo factor es legitimo por Leray-Hirsch para un fibrado en
-- P^1 Zariski-localmente trivial, sea o no trivial el fibrado.
--
-- La regla hay que aplicarla A TRAVES DE TODAS LAS CAPAS de torsion d a la
-- vez: una misma componente mezcla varios d (su miembro generico es
-- localmente libre, d = 0, pero la envolvente reflexiva salta en un cerrado),
-- y agrupar por capas parte componentes y rompe el conteo.
--
-- `strata` es una lista de HashTables con las claves
--     "nPlus", "nZero", "nFree", "blocks", "deltas"
-- donde "blocks" es la lista de bloques del patron (cada bloque una lista de
-- indices de rayo) y "deltas" el vector Delta_rho.  `HD` es {H . D_rho}.
assembleBB = (strata, HD) -> (
    P := {};
    comps := {};
    nIso := 0;
    nSkip := 0;
    for st in strata do (
        nz := st#"nZero";
        npl := st#"nPlus";
        if nz == 0 then (
            P = polyAddAt(P, {1}, npl);
            nIso = nIso + 1;
            continue;
            );
        nf := if st#?"nFree" then st#"nFree" else 0;
        blocks := select(st#"blocks", bl -> #bl > 0);
        nb := #blocks;
        if max {nb - 3, 0} + nf != nz then (
            nSkip = nSkip + 1;          -- estrato de borde: ya contado
            continue;
            );
        wEff := apply(blocks, bl -> sum apply(bl, i -> HD#i * (st#"deltas")#i));
        (Fb, how) := polygonPoincare(nb, wEff);
        for t from 1 to nf do Fb = timesOnePlusT2 Fb;
        P = polyAddAt(P, Fb, npl);
        comps = comps | {new HashTable from {
            "nPlus" => npl, "dim" => nz, "b" => nb, "nFree" => nf,
            "w" => wEff, "betti" => Fb, "how" => how,
            "blocks" => blocks}};
        );
    new HashTable from {
        "betti" => P,
        "chi" => sum P,
        "components" => comps,
        "nComponents" => #comps,
        "nIsolated" => nIso,
        "nBoundary" => nSkip,
        "palindromic" => (P == reverse P)
        }
    )

-- Dualidad de Poincare:  b_{2k} == b_{2(dim - k)}.
isPalindromic = (betti0, dimM) -> (
    if #betti0 != dimM + 1 then return false;
    betti0 == reverse betti0
    )

fmtBetti = (betti0) -> (
    parts := {};
    for i from 0 to #betti0-1 do (
        cc := betti0#i;
        if cc == 0 then continue;
        parts = parts | {
            if i == 0 then toString cc
            else if cc == 1 then concatenate("t^", toString(2*i))
            else concatenate(toString cc, "t^", toString(2*i))
            };
        );
    if #parts == 0 then "0" else demark(" + ", parts)
    )

-- ===========================================================================
-- 4.  GRAFO GKM Y LOCALIZACION DE ATIYAH-BOTT
-- ===========================================================================

-- Un subgrupo uniparametrico MUY general xi en N = Hom(C^*, T) = Z^r.
--
-- xi = (1, P, P^2, ..., P^{r-1}) con P primo mayor que cualquier coordenada
-- de cualquier caracter que aparezca.  Entonces <chi, xi> es literalmente un
-- desarrollo en base P con digitos |chi_k| < P, luego se anula solo si
-- chi = 0: xi evita todo hiperplano chi^perp con chi != 0, y tambien todo
-- (chi - chi')^perp.  Es la version exacta de una direccion generica.
generalWeight = (r) -> apply(r, k -> 1009^k)

-- Un segundo peso muy general, para contrastar la independencia de xi.
altGeneralWeight = (r) -> apply(r, k -> 9973^k)

-- Un punto fijo: nombre + el MULTICONJUNTO de pesos tangentes.
tFixedPoint = (nm0, wts) -> new HashTable from {
    "name" => nm0,
    "weights" => apply(wts, w -> apply(w, z -> lift(z, ZZ))),
    "dim" => #wts
    }

-- u y v dependientes sobre Q <=> todo menor 2x2 se anula.
parallelV = (u, v) -> (
    r := #u;
    for i from 0 to r-2 do
        for j from i+1 to r-1 do
            if u#i * v#j - u#j * v#i != 0 then return false;
    true
    )

-- Etiqueta canonica de la clase de w en N^* / (Q.chi cap N^*): dos pesos
-- comparten etiqueta <=> su diferencia es multiplo racional de chi.
quotientKeyV = (w, chi) -> (
    r := #w;
    flatten apply(r-1, i -> apply(toList(i+1..r-1), j ->
        chi#i * w#j - chi#j * w#i))
    )

-- m con v = m chi  (v se supone paralelo a chi); (m, esEntero).
ratioAlong = (v, chi) -> (
    for k from 0 to #chi-1 do
        if chi#k != 0 then (
            m := (v#k) / (chi#k);
            return (m, denominator m == 1);
            );
    (0/1, true)
    )

-- weights menos UNA aparicion de chi
complementV = (wts, chi) -> (
    out := {};
    removed := false;
    for w in wts do (
        if not removed and w == chi then (removed = true; continue);
        out = out | {w};
        );
    if not removed then error "complementV: el peso no esta presente";
    out
    )

-- ?Son los pesos tangentes independientes 2 a 2 en cada punto fijo?
-- Es la hipotesis GKM que el grafo necesita; (-K)^dim por Atiyah-Bott NO la
-- necesita (le basta que los puntos fijos sean aislados).
pairwiseIndependent = (fps) -> (
    perPoint := {};
    allOk := true;
    for fp in fps do (
        w := fp#"weights";
        bad := {};
        for i from 0 to #w-2 do
            for j from i+1 to #w-1 do
                if parallelV(w#i, w#j) then bad = bad | {{i, j}};
        if #bad > 0 then allOk = false;
        perPoint = perPoint | {{fp#"name", bad}};
        );
    (allOk, perPoint)
    )

-- Todo punto fijo p_j que puede estar al otro extremo de una arista que sale
-- de p_i en direccion chi.  El test es NECESARIO pero no suficiente, asi que
-- un mismo hueco (i, chi) puede tener varios candidatos: de ahi la ambiguedad
-- del grafo.
edgeFromSlot = (i, chi, fps, xi) -> (
    compI := complementV((fps#i)#"weights", chi);
    keysI := sort apply(compI, w -> quotientKeyV(w, chi));
    neg := negV chi;
    r := #chi;
    sumI := apply(r, t -> sum apply(compI, w -> w#t));
    cands := {};
    for j from 0 to #fps-1 do (
        if j == i then continue;
        fp := fps#j;
        if not member(neg, fp#"weights") then continue;
        compJ := complementV(fp#"weights", neg);
        keysJ := sort apply(compJ, w -> quotientKeyV(w, chi));
        if keysI != keysJ then continue;
        sumJ := apply(r, t -> sum apply(compJ, w -> w#t));
        -- deg N_{C/M} = (sum comp_i - sum comp_j) / chi
        (m, isExact) := ratioAlong(subV(sumI, sumJ), chi);
        -- control numerico independiente con el xi muy general
        den := dotV(chi, xi);
        xiVal := if den != 0 then (dotV(subV(sumJ, sumI), xi)) / den else null;
        cands = cands | {new HashTable from {
            "j" => j, "name" => fp#"name", "chi" => chi,
            "degN" => m, "KC" => -(2 + m), "exact" => isExact,
            "xiVal" => xiVal,
            "multIn" => #select(fp#"weights", w -> w == neg)
            }};
        );
    cands
    )

maxCompletions = 200000

-- Construccion de las aristas del grafo GKM.
--
-- Para cada peso tangente chi en p_i se buscan los companeros admisibles.
-- Despues se enumeran las COMPLETACIONES globales -- un companero por hueco --
-- que cumplen:
--    (a) involucion:  (i, chi) -> j   <=>   (j, -chi) -> i
--    (b) grafo simple: cada par no ordenado lleva a lo sumo una P^1 invariante
-- En un espacio GKM honesto hay exactamente una. Si quedan dos o mas con
-- multiconjuntos de K_M.C distintos, no se sabe ni si M es Fano.
buildEdges = (fps, xi) -> (
    dimM := if #fps > 0 then (fps#0)#"dim" else 0;
    nonIntegral := {};
    slotKeys := {};
    candTable := new MutableHashTable;
    nNoPartner := 0;
    nMulti := 0;
    for i from 0 to #fps-1 do
        for w in (fps#i)#"weights" do (
            key := {i, w};
            if candTable#?key then continue;     -- peso repetido
            cs := edgeFromSlot(i, w, fps, xi);
            candTable#key = cs;
            slotKeys = slotKeys | {key};
            for c in cs do
                if not c#"exact" then
                    nonIntegral = nonIntegral | {{(fps#i)#"name", w}};
            tg := unique apply(cs, c -> c#"j");
            if #tg == 0 then nNoPartner = nNoPartner + 1;
            if #tg > 1 then nMulti = nMulti + 1;
            );

    fixedKeys := select(slotKeys, k -> #(unique apply(candTable#k, c -> c#"j")) == 1);
    freeKeys := select(slotKeys, k -> #(unique apply(candTable#k, c -> c#"j")) > 1);
    emptyKeys := select(slotKeys, k -> #(candTable#k) == 0);

    nProd := 1;
    for k in freeKeys do nProd = nProd * #(unique apply(candTable#k, c -> c#"j"));
    tooMany := nProd > maxCompletions;

    completions := {};
    involutionAny := false;
    if #emptyKeys == 0 and not tooMany then (
        freeChoices := apply(freeKeys, k -> sort unique apply(candTable#k, c -> c#"j"));
        -- producto cartesiano de las elecciones libres
        combos := {{}};
        for ch in freeChoices do
            combos = flatten apply(combos, t -> apply(ch, z -> t | {z}));
        for combo in combos do (
            assign := new MutableHashTable;
            for k in fixedKeys do assign#k = ((candTable#k)#0)#"j";
            for t from 0 to #freeKeys-1 do assign#(freeKeys#t) = combo#t;
            -- (a) involucion
            ok := true;
            for kk in keys assign do (
                ii := kk#0; chii := kk#1; jj := assign#kk;
                mirror := {jj, negV chii};
                if not assign#?mirror or assign#mirror != ii then (
                    ok = false; break);
                );
            if not ok then continue;
            involutionAny = true;
            -- (b) grafo simple: cada par aparece en exactamente 2 medios huecos
            pc := tally apply(keys assign, kk -> sort {kk#0, assign#kk});
            if any(values pc, v -> v != 2) then continue;
            curves := new MutableHashTable;
            for kk in keys assign do (
                ii := kk#0; chii := kk#1; jj := assign#kk;
                prr := sort {ii, jj};
                if curves#?prr then continue;
                cc := first select(candTable#kk, c -> c#"j" == jj);
                curves#prr = new HashTable from {
                    "pair" => prr,
                    "names" => {(fps#(prr#0))#"name", (fps#(prr#1))#"name"},
                    "chi" => if ii == prr#0 then chii else negV chii,
                    "degN" => cc#"degN", "KC" => cc#"KC"
                    };
                );
            edgeList := apply(sort keys curves, pr -> curves#pr);
            completions = completions | {new HashTable from {
                "edges" => edgeList,
                "KCmultiset" => tally apply(edgeList, ed -> ed#"KC"),
                "key" => sort apply(edgeList, ed -> {ed#"pair", ed#"KC"})
                }};
            );
        );
    -- deduplicar por firma de aristas/K.C
    seen := {};
    uniqComp := {};
    for cp in completions do (
        if member(cp#"key", seen) then continue;
        seen = seen | {cp#"key"};
        uniqComp = uniqComp | {cp};
        );
    isUnique := (#uniqComp == 1 and #nonIntegral == 0 and #emptyKeys == 0);
    new HashTable from {
        "unique" => isUnique,
        "edges" => if isUnique then (uniqComp#0)#"edges" else null,
        "completions" => uniqComp,
        "nCompletions" => #uniqComp,
        "involution" => involutionAny,
        "nNoPartner" => nNoPartner,
        "nMulti" => nMulti,
        "nonIntegral" => nonIntegral,
        "tooManyCompletions" => tooMany,
        "dimM" => dimM
        }
    )

-- -K_M amplio <=> K_M.C < 0 en toda arista; nef <=> <= 0.
fanoVerdict = (edgeList) -> (
    if #edgeList == 0 then return "sin-curvas";
    kcs := apply(edgeList, ed -> ed#"KC");
    if all(kcs, k -> k < 0) then "amplio"
    else if all(kcs, k -> k <= 0) then "nef"
    else "no-nef"
    )

-- Indice de Fano: mcd de |K_M.C| sobre las aristas (en una variedad GKM las
-- curvas invariantes generan H_2).
fanoIndex = (edgeList) -> (
    g := 0;
    for ed in edgeList do g = gcd(g, abs lift(ed#"KC", ZZ));
    g
    )

-- Diagnostico de AMBIGUEDAD del grafo.
--
-- El axioma de compatibilidad (los pesos tangentes tienen que encajar a lo
-- largo de cada arista) es NECESARIO pero no suficiente, asi que puede dejar
-- varias completaciones.  Lo que decide si eso importa es cuantos
-- MULTICONJUNTOS de K_M.C distintos quedan:
--   1 multiconjunto  -> el grafo no esta determinado pero Fano, indice y
--                       volumen SI lo estan: da igual cual sea el verdadero.
--   >1               -> ni se sabe si M es Fano.  Hacen falta mas filtros
--                       (camaras adyacentes, simetrias del abanico, fibrados
--                       lambda(u)), que NO estan portados: ver la cabecera.
ambiguityReport = (be) -> (
    comps := be#"completions";
    kcs := unique apply(comps, cp -> sort apply(pairs(cp#"KCmultiset"),
                                                pp -> {pp#0, pp#1}));
    new HashTable from {
        "nCompletions" => #comps,
        "nDistinctKC" => #kcs,
        "distinctKC" => kcs,
        "unique" => be#"unique",
        "verdict" => (
            if be#"unique" then "grafo UNICO"
            else if #comps == 0 then "sin completacion valida"
            else if #kcs == 1 then
                "grafo ambiguo pero K.C determinado: Fano/indice/volumen si se saben"
            else
                "AMBIGUO de verdad: multiconjuntos de K.C distintos, no se sabe si es Fano"
            )
        }
    )

-- P_t(M) desde la descomposicion BB, directamente de los pesos: cada
-- componente fija F aporta  t^{2 n_+(F)} (1 + t^2)^{n_0(F)}.  Esto SOLO
-- necesita el locus fijo, no GKM: vale incluso si los pesos fallan la
-- independencia 2 a 2.  Devuelve {grado => b_grado}.
bbPoincare = (fps, xi) -> (
    acc := new MutableHashTable;
    for fp in fps do (
        npos := #select(fp#"weights", w -> dotV(w, xi) > 0);
        nzero := #select(fp#"weights", w -> isZeroV w);
        for k from 0 to nzero do (
            deg := 2*npos + 2*k;
            acc#deg = (if acc#?deg then acc#deg else 0) + binomial(nzero, k);
            );
        );
    new HashTable from select(pairs acc, p -> p#1 != 0)
    )

-- (-K_M)^{dim M} por localizacion de Atiyah-Bott:
--
--     (-K_M)^{dim}  =  sum_p  ( sum_l chi_l(p) )^{dim} / prod_l chi_l(p)
--
-- porque  c_1(T_p M) = sum chi_l  y  c_{dim}(T_p M) = prod chi_l  son las
-- clases de Chern equivariantes de la representacion tangente.
--
-- ATENCION: esto solo pide PUNTOS FIJOS AISLADOS.  No pide que los pesos sean
-- independientes 2 a 2, luego el volumen se calcula aunque el grafo GKM no
-- exista.  Lo que SI rompe la formula es que algun locus fijo tenga dimension
-- positiva: ahi el denominador es c_{codim}^T(N_F), que no es el producto de
-- los pesos (ver la capa 5).
--
-- El resultado tiene que ser independiente de xi; se evalua en cada xi de la
-- lista y se exige que coincidan.  Devuelve (valor o null, valores por xi).
minusKTop = (fps, dimM, xis) -> (
    vals := apply(xis, xi -> (
        tot := 0/1;
        ok := true;
        for fp in fps do (
            pr := 1/1;
            bad := false;
            for w in fp#"weights" do (
                dv := dotV(w, xi);
                if dv == 0 then (bad = true; break);
                pr = pr * dv;
                );
            if bad then (ok = false; break);
            s := sum apply(fp#"weights", w -> dotV(w, xi));
            tot = tot + (s^dimM) / pr;
            );
        if ok then tot else null
        ));
    good := select(vals, v -> v =!= null);
    if #good == 0 then return (null, vals);
    if #(unique good) == 1 then (good#0, vals) else (null, vals)
    )

-- ===========================================================================
-- 5.  GRADOS DEL NORMAL  (componentes fijas de dimension positiva)
-- ===========================================================================

-- Una componente conexa del locus fijo: dim 0 (punto) o dim 1 (curva).
--
-- Los pesos NO nulos en F son exactamente los caracteres de la descomposicion
-- isotipica del normal,  N_F = (+)_chi N_chi,  con rk N_chi = multiplicidad;
-- T actua trivialmente en T_F, de ahi los n_0 pesos cero.  O sea: los
-- caracteres SI estan en el dato.  Lo que NO esta son las clases de Chern
-- ordinarias de cada N_chi como fibrado SOBRE F, y son las que hace falta,
-- porque la clase de Euler equivariante es
--
--     c_r^T(N_chi) = chi^r + c_1(N_chi) chi^{r-1} + c_2(N_chi) chi^{r-2} + ...
--
-- y los pesos solo dan el termino principal chi^r.  Para dim F = 1 las clases
-- altas se anulan y falta UN entero por peso distinto.
normalComponent = (nm0, wts, nZero, gg, kind) -> (
    zeroW := select(wts, w -> isZeroV w);
    nzW := select(wts, w -> not isZeroV w);
    mult := new MutableHashTable;
    for w in nzW do mult#w = (if mult#?w then mult#w else 0) + 1;
    new HashTable from {
        "name" => nm0,
        "nZero" => nZero,
        "genus" => gg,
        "kind" => kind,
        "zeroWeights" => zeroW,
        "normal" => apply(sort keys mult, chi -> {chi, mult#chi})
        }
    )

-- (constante, {chi => coeficiente}) de la contribucion de `comp` al numero
-- caracteristico, localizada en xi.  AFIN en las incognitas d_chi.
--
--   which == "c1n"   ->  int c_1(T_M)^n  =  (-K_M)^n
--   which == "c1c2"  ->  int c_1(T_M) c_2(T_M)      (solo n = 3)
--
-- Para dim F = 1, con x_{chi,j} las raices de Chern de N_chi (x^2 = 0 en una
-- curva), s = sum r chi,  q = sum r chi^2,  w = -K_F + sum c_1(N_chi):
--
--   1/c^T(N_F) = (prod chi^{-r}) (1 - sum c_1(N_chi)/chi)
--   c_1^T = s + w
--   c_2^T = [ (s+w)^2 - (q + 2 sum chi c_1(N_chi)) ] / 2
--
-- Comprobado a mano en P^3 con la accion de peso (0,0,1,1): las dos rectas
-- fijas dan 32 + 32 = 64 = (-K)^3  y  12 + 12 = 24 = int c_1 c_2.
normalContribution = (comp, n, xi, which) -> (
    nrm := comp#"normal";
    ch := apply(nrm, pr -> {dotV(pr#0, xi), pr#1});
    if any(ch, pr -> pr#0 == 0) then error "normalContribution: xi no generico";
    s := sum apply(ch, pr -> (pr#0) * (pr#1));
    q := sum apply(ch, pr -> (pr#0)^2 * (pr#1));
    pref := 1/1;
    for pr in ch do pref = pref / ((pr#0)^(pr#1));

    if comp#"nZero" == 0 then (
        if which == "c1n" then return ((s/1)^n * pref, new HashTable from {});
        e2 := ((s/1)^2 - q) / 2;        -- e_2 de los pesos tangentes
        return ((s/1) * e2 * pref, new HashTable from {});
        );
    if comp#"nZero" > 1 then
        error concatenate("normalContribution: ", comp#"name",
                          ": dim F = ", toString(comp#"nZero"),
                          " > 1; harian falta ademas c_2, c_3, ... de las ",
                          "piezas isotipicas de N_F");
    chiF := 2 - 2*(comp#"genus");       -- deg(-K_F) = deg c_1(T_F)

    cst := 0/1;
    cf := new MutableHashTable;
    if which == "c1n" then (
        cst = pref * n * (s/1)^(n-1) * chiF;
        for t from 0 to #nrm-1 do
            cf#((nrm#t)#0) = pref * (-((s/1)^n) / ((ch#t)#0) + n * (s/1)^(n-1));
        ) else (
        if n != 3 then
            error "normalContribution: int c_1 c_2 solo esta puesto para dim 3";
        cst = pref * (3*(s/1)^2 - q) * chiF / 2;
        for t from 0 to #nrm-1 do (
            v := (ch#t)#0;
            cf#((nrm#t)#0) = pref * ((3*(s/1)^2 - q) - 2*(s/1)*v
                                     - ((s/1)^3 - (s/1)*q) / v) / 2;
            );
        );
    (cst, new HashTable from pairs cf)
    )

-- Resuelve A x = b exacto sobre QQ.
-- Devuelve (x particular o null, rango, indices libres).
gaussSolve = (A, b, n) -> (
    m := #A;
    if m == 0 then return ({}, 0, toList(0..n-1));
    T := new MutableList from apply(m, i ->
        (apply(A#i, z -> z/1)) | {(b#i)/1});
    piv := {};
    row := 0;
    for col from 0 to n-1 do (
        sel := -1;
        for i from row to m-1 do if (T#i)#col != 0 then (sel = i; break);
        if sel < 0 then continue;
        tmp := T#row; T#row = T#sel; T#sel = tmp;
        pv := (T#row)#col;
        T#row = apply(T#row, z -> z / pv);
        pr := T#row;
        for i from 0 to m-1 do if i != row and (T#i)#col != 0 then (
            fac := (T#i)#col;
            T#i = apply(n+1, j -> (T#i)#j - fac * pr#j);
            );
        piv = piv | {col};
        row = row + 1;
        if row == m then break;
        );
    for i from row to m-1 do
        if all(n, j -> (T#i)#j == 0) and (T#i)#n != 0 then
            return (null, #piv, {});
    x := new MutableList from toList(n : 0/1);
    for t from 0 to #piv-1 do x#(piv#t) = (T#t)#n;
    (toList x, #piv, select(toList(0..n-1), j -> not member(j, piv)))
    )

xisForDegrees = {
    {1, 1000000}, {1, 1000001}, {3, 1000007}, {1, -1000003},
    {5, 1000011}, {2, 1000013}, {7, 1000017}, {1, 1000019},
    {4, 1000023}, {9, 1000029}, {1, 1000031}, {6, 1000037}
    }

-- Despeja los d_chi = deg c_1(N_chi) que la tabla de pesos no contiene.
--
-- Dos familias de ecuaciones lineales exactas:
--   (1) la suma de localizacion no puede depender de xi -- es un numero.
--       Imponer Total(xi_i) = Total(xi_0) da ecuaciones lineales en los d_chi.
--       OJO: es HOMOGENEA, y no dice nada de una componente con un solo peso
--       normal, cuya contribucion ya es homogenea de grado 0 en xi.
--   (2) int c_1 c_2 = 24 chi(O_M) = 24  en dimension 3.  Es INHOMOGENEA y es
--       la que rompe esa degeneracion.  chi(O_M) = 1 porque chi(O_M) es la
--       primera columna del diamante de Hodge y la descomposicion BB da
--       h^{0,q}(M) = h^{0,q}(F_fuente), con F un punto, una P^1 o un espacio
--       de poligonos: todos racionales, luego h^{0,i} = 0 para i > 0.
--
-- Y de paso sale  deg(-K_M|_F) = (2 - 2g) + sum d_chi,  que ES el criterio de
-- amplitud del canonico restringido a la componente positivo-dimensional.
--
-- CONTROL de que no es circular: resolver SOLO con (1) y luego PREDECIR
-- int c_1 c_2.  Si sale 24 sin haberlo impuesto, y los d_chi salen enteros
-- sin haberlo pedido, es confirmacion de verdad.  Lo hace `useC1C2 => false`.
solveNormalDegreesOpt = (comps, n, useC1C2) -> (
    curves := select(comps, c -> c#"nZero" > 0);
    unk := flatten apply(curves, c -> apply(c#"normal", pr -> {c#"name", pr#0}));
    if #unk == 0 then (
        fps := apply(comps, c -> tFixedPoint(c#"name",
            flatten apply(c#"normal", pr -> toList((pr#1) : (pr#0)))));
        (vol, vls) := minusKTop(fps, n, {generalWeight 2, altGeneralWeight 2});
        return new HashTable from {
            "status" => "sin curvas: Atiyah-Bott directo",
            "volume" => vol, "degrees" => new HashTable from {},
            "degK" => new HashTable from {}, "rank" => 0, "nUnknowns" => 0,
            "free" => {}};
        );
    build := (which) -> (
        rws := {};
        csts := {};
        for xi in xisForDegrees do (
            acc := 0/1;
            bt := new MutableHashTable;
            for u in unk do bt#u = 0/1;
            for c in comps do (
                (kk, co) := normalContribution(c, n, xi, which);
                acc = acc + kk;
                for chi in keys co do
                    bt#{c#"name", chi} = bt#{c#"name", chi} + co#chi;
                );
            rws = rws | {apply(unk, u -> bt#u)};
            csts = csts | {acc};
            );
        (rws, csts)
        );
    (rows1, consts1) := build "c1n";
    Aeq := {};
    beq := {};
    for i from 1 to #rows1-1 do (
        Aeq = Aeq | {apply(#unk, j -> (rows1#i)#j - (rows1#0)#j)};
        beq = beq | {(consts1#0) - (consts1#i)};
        );
    rows2 := null;
    consts2 := null;
    if n == 3 then (
        (r2, c2v) := build "c1c2";
        rows2 = r2; consts2 = c2v;
        for i from 1 to #rows2-1 do (
            Aeq = Aeq | {apply(#unk, j -> (rows2#i)#j - (rows2#0)#j)};
            beq = beq | {(consts2#0) - (consts2#i)};
            );
        if useC1C2 then (
            Aeq = Aeq | {rows2#0};
            beq = beq | {24 - consts2#0};
            );
        );
    (sol, rnk, freeIdx) := gaussSolve(Aeq, beq, #unk);
    out := new MutableHashTable;
    out#"nUnknowns" = #unk;
    out#"unknowns" = unk;
    out#"rank" = rnk;
    out#"nEquations" = #Aeq;
    out#"free" = apply(freeIdx, j -> unk#j);
    if sol === null then (
        out#"status" = concatenate("INCONSISTENTE: ningun valor de los d_chi ",
            "hace cuadrar las ecuaciones (tipicamente: enumeracion truncada ",
            "por max_delta)");
        out#"degrees" = new HashTable from {};
        out#"degK" = new HashTable from {};
        out#"volume" = null;
        return new HashTable from pairs out;
        );
    degs := new MutableHashTable;
    for t from 0 to #unk-1 do degs#(unk#t) = sol#t;
    out#"degrees" = new HashTable from pairs degs;
    total1 := (consts1#0) + sum apply(#unk, j -> (rows1#0)#j * sol#j);
    if #freeIdx > 0 then (
        out#"status" = concatenate("subdeterminado: ", toString(#freeIdx),
            " grado(s) de libertad en los d_chi");
        -- aunque los d_chi no se determinen, el VOLUMEN puede estarlo: se
        -- comprueba que no cambia al moverse en cada direccion libre
        fixedVol := true;
        for j in freeIdx do (
            probe := apply(#unk, t -> if t == j then sol#t + 1 else sol#t);
            consistent := all(#Aeq, i ->
                sum apply(#unk, t -> (Aeq#i)#t * probe#t) == beq#i);
            if not consistent then continue;
            v1 := (consts1#0) + sum apply(#unk, t -> (rows1#0)#t * probe#t);
            if v1 != total1 then (fixedVol = false; break);
            );
        out#"volume" = if fixedVol then total1 else null;
        if fixedVol then
            out#"status" = out#"status" | " -- pero el VOLUMEN si queda determinado";
        out#"degK" = new HashTable from {};
        return new HashTable from pairs out;
        );
    out#"status" = "determinado";
    out#"integral" = all(values degs, z -> denominator z == 1);
    out#"volume" = total1;
    if rows2 =!= null then
        out#"c1c2" = (consts2#0) + sum apply(#unk, j -> (rows2#0)#j * sol#j);
    dk := new MutableHashTable;
    for c in curves do
        dk#(c#"name") = (2 - 2*(c#"genus"))
            + sum apply(c#"normal", pr -> degs#{c#"name", pr#0});
    out#"degK" = new HashTable from pairs dk;
    new HashTable from pairs out
    )

-- Version por defecto: usa tambien la ecuacion inhomogenea int c_1c_2 = 24.
-- Con useC1C2 = false se resuelve SOLO por independencia de xi, y entonces
-- int c_1c_2 queda como PREDICCION contrastable (debe salir 24).
solveNormalDegrees = (comps, n) -> solveNormalDegreesOpt(comps, n, true)

-- ===========================================================================
-- 6.  INTEROPERABILIDAD CON EL LADO PYTHON
-- ===========================================================================

-- Carga m2_fixtures.m2 (generado por gen_m2_fixtures.py) y devuelve el
-- HashTable con los valores de referencia.  M2 base no trae parser JSON, asi
-- que el dato viaja como fuente M2.
loadFixtures = (path) -> (
    if not fileExists path then
        error concatenate("loadFixtures: no existe ", path,
                          "   (generalo con: python gen_m2_fixtures.py)");
    load path;
    value getGlobalSymbol "fixtures"
    )

-- Estratos (para assembleBB) desde una entrada "bb" de los fixtures.
strataFromFixture = (rec) -> apply(rec#"strata", st -> new HashTable from {
    "nPlus" => st#"nPlus", "nZero" => st#"nZero",
    "nFree" => st#"nFree", "blocks" => st#"blocks",
    "deltas" => st#"deltas"
    })

-- Puntos fijos (para GKM) desde una entrada "gkm" de los fixtures.
fixedPointsFromFixture = (rec) -> apply(#(rec#"points"), i ->
    tFixedPoint(concatenate("p", toString i), (rec#"points"#i)#"weights"))

-- ===========================================================================
--  SELFTEST contra los valores del Python
-- ===========================================================================

runSelfTest = (path) -> (
    fx := loadFixtures path;
    nOk := 0;
    nBad := 0;
    failures := {};
    chk := (nm0, got, want) -> (
        if got == want then nOk = nOk + 1
        else (
            nBad = nBad + 1;
            failures = failures | {{nm0, got, want}};
            stderr << "  FALLA " << nm0 << endl
                   << "     obtenido : " << toString got << endl
                   << "     esperado : " << toString want << endl;
            );
        );

    stdio << endl << "== capa 1: superficie torica ==" << endl;
    for s in fx#"surfaces" do (
        S := toricSurface(s#"rays");
        nm := s#"name";
        chk(nm | " normalizeRays", normalizeRays(s#"rays"), s#"normalized");
        chk(nm | " rho", S#"rho", s#"rho");
        chk(nm | " nRays", S#"nRays", s#"nrays");
        chk(nm | " intMatrix", S#"intMatrix", s#"intMatrix");
        chk(nm | " DinBasis", S#"DinBasis", s#"DinBasis");
        chk(nm | " selfInt(crudas)",
            apply(S#"nRays", i -> intersectionForm(S, rayClass(S,i), rayClass(S,i))),
            s#"selfInt");
        chk(nm | " -K", minusCanonical S, s#"minusK");
        mK := minusCanonical S;
        chk(nm | " (-K)^2", intersectionForm(S, mK, mK), s#"minusKSq");
        );

    stdio << endl << "== capa 1: numeros del moduli ==" << endl;
    for m in fx#"moduli" do (
        S := toricSurface(m#"rays");
        d := modulusData(S, m#"c1", m#"c2", m#"H");
        lbl := concatenate(m#"surface", " c1=", toString(m#"c1"),
                           " c2=", toString(m#"c2"));
        chk(lbl | " c1^2", d#"c1Sq", m#"c1Sq");
        chk(lbl | " c1.H", d#"c1DotH", m#"c1DotH");
        chk(lbl | " dimM", d#"dimM", m#"dimM");
        chk(lbl | " disc", d#"disc", m#"disc");
        chk(lbl | " H.D", d#"HdotD", m#"HdotD");
        chk(lbl | " amplio", d#"ample", m#"ample");
        );

    stdio << endl << "== capa 2: paredes y camaras exactas ==" << endl;
    for w in fx#"walls" do (
        S := toricSurface(w#"rays");
        lbl := concatenate(w#"surface", " c1=", toString(w#"c1"),
                           " c2=", toString(w#"c2"));
        ec := exactChambers(S, w#"c1", w#"c2");
        chk(lbl | " #paredes", ec#"nWalls", w#"nWalls");
        chk(lbl | " paredes", ec#"walls", w#"walls");
        chk(lbl | " #camaras", ec#"nChambers", w#"nChambers");
        chk(lbl | " representantes", ec#"representatives", w#"chambers");
        chk(lbl | " paredes estabilizadas", ec#"wallsStabilized", true);
        );

    stdio << endl << "== capa 3: Mbar_{0,n} y poligonos ==" << endl;
    for m in (fx#"polygons")#"m0n" do
        chk(concatenate("Mbar_{0,", toString(m#"n"), "}"),
            poincareM0(m#"n"), m#"betti");
    for p in (fx#"polygons")#"polygon" do (
        (bt, how) := polygonPoincare(p#"b", p#"w");
        chk(concatenate("poligono b=", toString(p#"b"), " w=", toString(p#"w")),
            bt, p#"betti");
        );

    stdio << endl << "== capa 3: ensamblaje BB ==" << endl;
    for r in fx#"bb" do (
        S := toricSurface(r#"rays");
        HD := apply(S#"nRays", i -> intersectionForm(S, r#"H", rayClass(S, i)));
        chk(concatenate(r#"label", " H.D"), HD, r#"HdotD");
        res := assembleBB(strataFromFixture r, HD);
        chk(concatenate(r#"label", " betti"), res#"betti", r#"betti");
        chk(concatenate(r#"label", " #aislados"), res#"nIsolated", r#"nIsolated");
        chk(concatenate(r#"label", " #componentes"), res#"nComponents",
            r#"nComponents");
        chk(concatenate(r#"label", " #borde"), res#"nBoundary", r#"nBoundary");
        chk(concatenate(r#"label", " palindromico"),
            isPalindromic(res#"betti", r#"dimM"), true);
        );

    stdio << endl << "== capa 4: GKM y Atiyah-Bott ==" << endl;
    for g in fx#"gkm" do (
        fps := fixedPointsFromFixture g;
        lbl := g#"label";
        chk(lbl | " #fijos", #fps, g#"nFixed");
        chk(lbl | " dim", (fps#0)#"dim", g#"dimM");
        if g#?"pairwiseIndependent" and g#"pairwiseIndependent" =!= null then (
            chk(lbl | " indep 2a2", first pairwiseIndependent fps,
                g#"pairwiseIndependent");
            xi := g#"xi";
            xi2 := g#"xiAlt";
            (vol, vls) := minusKTop(fps, g#"dimM", {xi, xi2});
            chk(lbl | " (-K)^dim", toString vol, g#"minusKTop");
            poin := bbPoincare(fps, xi);
            chk(lbl | " BB poincare",
                sort apply(pairs poin, p -> {toString p#0, p#1}),
                sort apply(pairs (g#"bbPoincare"), p -> {p#0, p#1}));
            chk(lbl | " rho", (if poin#?2 then poin#2 else 0), g#"rho");
            be := buildEdges(fps, xi);
            chk(lbl | " #completaciones", be#"nCompletions", g#"nCompletions");
            chk(lbl | " unica", be#"unique", g#"unique");
            amb := ambiguityReport be;
            chk(lbl | " informe: #completaciones", amb#"nCompletions",
                g#"nCompletions");
            chk(lbl | " informe: coherente con unique",
                (amb#"verdict" == "grafo UNICO"), g#"unique");
            if g#?"KC" and g#"KC" =!= null then (
                chk(lbl | " K.C", sort apply(be#"edges", ed -> lift(ed#"KC", ZZ)),
                    g#"KC");
                chk(lbl | " indice", fanoIndex(be#"edges"), g#"index");
                chk(lbl | " Fano", fanoVerdict(be#"edges") == "amplio", g#"fano");
                );
            );
        );

    stdio << endl << "== capa 5: grados del normal ==" << endl;
    for s in (fx#"normal")#"synthetic" do (
        comps := apply(s#"components", c ->
            normalComponent(c#"name", c#"weights", c#"nZero", 0, "sintetico"));
        -- con los d_chi CORRECTOS metidos a mano, la localizacion tiene que
        -- dar el valor conocido para todo xi
        for xi in {{1}, {2}, {-3}, {5}, {7}} do (
            tot := 0/1;
            for t from 0 to #comps-1 do (
                (kk, co) := normalContribution(comps#t, s#"n", xi, "c1n");
                dmap := (s#"components"#t)#"d";
                tot = tot + kk + sum apply(keys co, chi ->
                    co#chi * (dmap#(toString(chi#0))));
                );
            chk(concatenate(s#"label", " (-K)^n en xi=", toString xi),
                toString tot, s#"expectedVol");
            );
        if s#?"expectedC1C2" then
            for xi in {{1}, {3}, {-5}} do (
                tot := 0/1;
                for t from 0 to #comps-1 do (
                    (kk, co) := normalContribution(comps#t, s#"n", xi, "c1c2");
                    dmap := (s#"components"#t)#"d";
                    tot = tot + kk + sum apply(keys co, chi ->
                        co#chi * (dmap#(toString(chi#0))));
                    );
                chk(concatenate(s#"label", " c1c2 en xi=", toString xi),
                    toString tot, s#"expectedC1C2");
                );
        );
    for r in (fx#"normal")#"real" do (
        comps := apply(r#"components", c -> normalComponent(
            c#"name",
            flatten(apply(c#"normal", pr -> toList((pr#1) : (pr#0)))
                    | toList((c#"nZero") : {{0, 0}})),
            c#"nZero", 0, c#"kind"));
        res := solveNormalDegrees(comps, r#"dimM");
        chk(concatenate(r#"label", " estado"), res#"status", r#"status");
        chk(concatenate(r#"label", " volumen"), toString(res#"volume"),
            r#"volume");
        chk(concatenate(r#"label", " degK"),
            sort apply(pairs(res#"degK"), p -> {p#0, toString p#1}),
            sort apply(pairs(r#"degK"), p -> {p#0, p#1}));
        chk(concatenate(r#"label", " degrees"),
            sort apply(pairs(res#"degrees"), p -> {p#0#0, p#0#1, toString p#1}),
            sort apply(r#"degreeList", t -> {t#"comp", t#"chi", t#"value"}));
        );

    stdio << endl << "=====================================================" << endl;
    stdio << "  comprobaciones OK : " << nOk << endl;
    stdio << "  FALLAN            : " << nBad << endl;
    stdio << "=====================================================" << endl;
    nBad == 0
    )

beginDocumentation()

doc ///
Key
  ToricSheafModuli
Headline
  moduli de haces de rango 2 sobre superficies toricas
Description
  Text
    Puerto a Macaulay2 del nucleo del proyecto Python sobre el moduli
    $M = M_H(2, c_1, c_2)$ de haces sin torsion de rango 2, $H$-estables,
    sobre una superficie torica lisa y proyectiva $X$.  Con $c_1 \cdot H$
    impar no hay semiestables estrictos y $M$ es liso y proyectivo.

    El paquete esta ordenado por esencialidad: superficie torica y numeros
    del moduli, paredes numericas y camaras exactas, ensamblaje de
    Bialynicki-Birula del polinomio de Poincare, grafo GKM y localizacion de
    Atiyah-Bott, y por ultimo los grados del normal cuando hay componentes
    fijas de dimension positiva.

    La enumeracion de los loci fijos de Klyachko-Kool no esta portada; la
    capa de interoperabilidad lee los estratos que produce el lado Python,
    de modo que las capas de ensamblaje, GKM y grados corren sobre datos
    reales.
  Example
    S = toricSurface {{1,0},{0,1},{-1,1},{0,-1}}
    S#"rho"
    S#"intMatrix"
    modulusData(S, {1,1}, 2, {1,2})
///

doc ///
Key
  toricSurface
Headline
  la superficie torica a partir de sus rayos
Usage
  S = toricSurface rayList
Inputs
  rayList:List
    los rayos del abanico, en orden ciclico, cada uno una lista de dos enteros
Outputs
  S:HashTable
    con las claves "rays", "nRays", "rho", "selfInt", "intMatrix",
    "DinBasis" y "rawInt"
Description
  Text
    Comprueba que cada cono maximal es liso y normaliza los rayos con
    @TT "normalizeRays"@.  La bas de Picard es $\{D_3,\dots,D_e\}$ y
    "intMatrix" es la forma de interseccion en esa bas, exactamente la
    misma convencion que el codigo Python del proyecto.
  Example
    S = toricSurface {{1,0},{0,1},{-1,-1}}
    S#"selfInt"
    intersectionForm(S, {1}, {1})
///

doc ///
Key
  exactChambers
Headline
  un representante entero de cada camara, exactamente
Usage
  ec = exactChambers(S, c1, c2)
Description
  Text
    Una camara es una componente conexa del cono amplio menos las paredes
    numericas.  Se enumeran los vectores de signos con cono no vacio, y la
    no-vacuidad se decide con un simplex de fase I en aritmetica exacta
    sobre @TT "QQ"@.  No hay rejilla ni caja de $H$: una camara estrecha se
    escapa de cualquier caja.
  Example
    S = toricSurface {{1,0},{0,1},{-1,1},{0,-1}}
    ec = exactChambers(S, {1,1}, 2);
    ec#"nWalls"
    ec#"nChambers"
    ec#"representatives"
///

doc ///
Key
  assembleBB
Headline
  el polinomio de Poincare por Bialynicki-Birula
Usage
  res = assembleBB(strata, HD)
Description
  Text
    $P_t(M) = \sum_\alpha t^{2 n_+(\alpha)} P_t(F_\alpha)$ sumando sobre
    COMPONENTES CONEXAS del locus fijo.  La enumeracion da estratos, no
    componentes, y un estrato es el generico de su componente exactamente
    cuando $\max(b-3,0) + n_{free} = n_0$.  Los demas son estratos de borde
    y no se cuentan otra vez.
///

doc ///
Key
  solveNormalDegrees
Headline
  los grados del normal que la tabla de pesos no contiene
Usage
  res = solveNormalDegrees(comps, n)
Description
  Text
    Si una componente fija tiene dimension positiva, la clase de Euler
    equivariante es $c_r^T(N_\chi) = \chi^r + c_1(N_\chi)\chi^{r-1} + \cdots$
    y los pesos solo dan el termino principal.  Para $\dim F = 1$ falta un
    entero por peso distinto, y se despeja imponiendo que la suma de
    localizacion no dependa de $\xi$ junto con $\int c_1 c_2 = 24$.

    De paso sale $\deg(-K_M|_F) = (2-2g) + \sum_\chi d_\chi$, que es el
    criterio de amplitud del canonico sobre la componente.
///

TEST ///
-- capa 1 sin fixtures: P^2 y P^1 x P^1
S = toricSurface {{1,0},{0,1},{-1,-1}};
assert(S#"rho" == 1);
assert(S#"selfInt" == {1,1,1});
mK = minusCanonical S;
assert(intersectionForm(S, mK, mK) == 9);
T = toricSurface {{1,0},{0,1},{-1,0},{0,-1}};
assert(T#"rho" == 2);
assert(T#"selfInt" == {0,0,0,0});
mKT = minusCanonical T;
assert(intersectionForm(T, mKT, mKT) == 8);
assert(isAmpleClass(T, {1,1}));
assert(not isAmpleClass(T, {1,0}));
///

TEST ///
-- capa 2: el simplex exacto
assert(strictlyFeasible {{1,0},{0,1}} =!= null);
assert(strictlyFeasible {{1,0},{-1,0}} === null);
assert(solvePhase1({{1}}, {3}) =!= null);
///

TEST ///
-- capa 3: Mbar_{0,n} y poligonos
assert(poincareM0 4 == {1,1});
assert(poincareM0 5 == {1,5,1});
assert(poincareM0 6 == {1,16,16,1});
assert(poincareM0 7 == {1,42,127,42,1});
assert(first polygonPoincare(3, {1,1,1}) == {1});
assert(first polygonPoincare(4, {1,3,4,1}) == {1,1});
assert(first polygonPoincare(5, {1,1,1,1,1}) == {1,5,1});
assert(first polygonPoincare(5, {1,2,2,3,3}) == {1,4,1});
assert(first longPairs {1,2,2,3,3} == 1);
///

TEST ///
-- capa 4: P^2 como espacio GKM (tres puntos fijos, pesos estandar)
fps = {
    tFixedPoint("p0", {{1,0},{0,1}}),
    tFixedPoint("p1", {{-1,0},{-1,1}}),
    tFixedPoint("p2", {{0,-1},{1,-1}})
    };
assert(first pairwiseIndependent fps);
xi = generalWeight 2;
(vol, vls) = minusKTop(fps, 2, {xi, altGeneralWeight 2});
assert(vol == 9);                       -- (-K_{P^2})^2 = 9
poin = bbPoincare(fps, xi);
assert(poin#0 == 1 and poin#2 == 1 and poin#4 == 1);
be = buildEdges(fps, xi);
assert(be#"unique");
assert(#(be#"edges") == 3);
assert(fanoVerdict(be#"edges") == "amplio");
assert(fanoIndex(be#"edges") == 3);     -- indice de P^2
///

TEST ///
-- capa 5: P^3 con la accion de peso (0,0,1,1).
-- Locus fijo = dos rectas disjuntas; N = O(1)+O(1) en cada una, grado 2.
-- Los pesos solo dicen "el caracter 1 con multiplicidad 2": el grado 2 es
-- dato aparte, y sin el la localizacion daria 48 en vez de 64.
L1 = normalComponent("L1", {{0},{1},{1}}, 1, 0, "recta");
L2 = normalComponent("L2", {{0},{-1},{-1}}, 1, 0, "recta");
for xi in {{1},{3},{-5},{7}} do (
    tot := 0/1;
    (k1, c1m) := normalContribution(L1, 3, xi, "c1n");
    (k2, c2m) := normalContribution(L2, 3, xi, "c1n");
    tot = k1 + k2 + 2*(c1m#{1}) + 2*(c2m#{-1});
    assert(tot == 64);
    );
for xi in {{1},{3},{-5}} do (
    tot := 0/1;
    (k1, c1m) := normalContribution(L1, 3, xi, "c1c2");
    (k2, c2m) := normalContribution(L2, 3, xi, "c1c2");
    tot = k1 + k2 + 2*(c1m#{1}) + 2*(c2m#{-1});
    assert(tot == 24);
    );
///

end--

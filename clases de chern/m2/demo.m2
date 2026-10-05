-- demo.m2 -- recorrido de las cinco capas de ToricSheafModuli.
--
--     M2 --script demo.m2
--
-- Cada bloque es independiente: se puede copiar al interprete suelto.

needsPackage("ToricSheafModuli", FileName => "ToricSheafModuli.m2");

line = (t) -> stdio << endl << "=== " << t << " ===" << endl;

-- ---------------------------------------------------------------------------
line "capa 1  la superficie torica";

-- La superficie del ejemplo trabajado: P^2 con tres blowups.  Notese que NO
-- empieza por (1,0),(0,1): toricSurface la normaliza por GL_2(Z), que es
-- imprescindible o todos los numeros de interseccion salen mal.
S = toricSurface {{1,0},{2,1},{1,1},{0,1},{-1,-1},{0,-1}};
stdio << "rayos normalizados : " << S#"rays" << endl;
stdio << "rho                : " << S#"rho" << endl;
stdio << "D_i^2              : " << S#"selfInt" << endl;
mK = minusCanonical S;
stdio << "-K en base de Pic  : " << mK << endl;
stdio << "(-K)^2             : " << intersectionForm(S, mK, mK) << endl;

c1 = {1,0,0,0};
c2 = 1;
H  = {1,3,2,1};
d = modulusData(S, c1, c2, H);
stdio << endl << "c1 = " << c1 << "   c2 = " << c2 << "   H = " << H << endl;
stdio << "c1^2      : " << d#"c1Sq" << endl;
stdio << "c1.H      : " << d#"c1DotH"
      << "   impar (sin semiestables estrictos): " << d#"c1DotHodd" << endl;
stdio << "dim M     : " << d#"dimM" << endl;
stdio << "disc      : " << d#"disc" << endl;
stdio << "H.D_rho   : " << d#"HdotD" << "   H amplio: " << d#"ample" << endl;

-- ---------------------------------------------------------------------------
line "capa 2  paredes numericas y camaras EXACTAS";

ec = exactChambers(S, c1, c2);
stdio << "paredes numericas  : " << ec#"nWalls" << "   " << ec#"walls" << endl;
stdio << "estabilizadas      : " << ec#"wallsStabilized" << endl;
stdio << "camaras            : " << ec#"nChambers" << endl;
stdio << "un H por camara    : " << ec#"representatives" << endl;
stdio << endl
      << "  (sin rejilla ni caja de H: una camara estrecha se escapa de" << endl
      << "   cualquier caja, y es justo donde se esconden los casos raros)" << endl;

-- ---------------------------------------------------------------------------
line "capa 3  Mbar_{0,n} y espacios de poligonos";

for n in 4..8 do
    stdio << "  Mbar_{0," << n << "}  P_t = " << fmtBetti poincareM0 n << endl;

stdio << endl << "  el pentagono depende de la CAMARA de pesos:" << endl;
for w in {{1,1,1,1,1}, {1,2,2,3,3}, {1,1,2,2,3}, {1,1,1,2,4}} do (
    (bt, how) := polygonPoincare(5, w);
    stdio << "  w = " << w << "   P_t = " << fmtBetti bt
          << "   " << how << endl;
    );

-- ---------------------------------------------------------------------------
line "capa 3  ensamblaje Bialynicki-Birula sobre datos reales";

-- Los estratos vienen del lado Python (la enumeracion de Klyachko-Kool no
-- esta portada); el ENSAMBLAJE corre aqui.
fx = loadFixtures "m2_fixtures.m2";
rec = (fx#"bb")#0;                       -- el ejemplo trabajado, dim 3
HD = apply(S#"nRays", i -> intersectionForm(S, rec#"H", rayClass(S, i)));
bbres = assembleBB(strataFromFixture rec, HD);
stdio << "estratos enumerados       : " << rec#"nStrata" << endl;
stdio << "  puntos aislados         : " << bbres#"nIsolated" << endl;
stdio << "  componentes (genericos) : " << bbres#"nComponents" << endl;
stdio << "  estratos de BORDE       : " << bbres#"nBoundary"
      << "   (descartados: ya contados en su componente)" << endl;
stdio << "P_t(M) = " << fmtBetti bbres#"betti" << endl;
stdio << "chi    = " << bbres#"chi"
      << "   palindromico: " << bbres#"palindromic" << endl;
for cp in bbres#"components" do (
    stdio << "  componente: dim " << cp#"dim" << "  n_+ " << cp#"nPlus"
          << "  b " << cp#"b" << "  w " << cp#"w"
          << "  P_t(F) " << fmtBetti cp#"betti" << "   [" << cp#"how" << "]"
          << endl;
    );

-- ---------------------------------------------------------------------------
line "capa 4  grafo GKM: P^2 a mano";

-- P^2 con la accion estandar: tres puntos fijos, pesos de los ejes.
P2fps = {
    tFixedPoint("p0", {{1,0},{0,1}}),
    tFixedPoint("p1", {{-1,0},{-1,1}}),
    tFixedPoint("p2", {{0,-1},{1,-1}})
    };
xi = generalWeight 2;
stdio << "independientes 2 a 2 : " << first pairwiseIndependent P2fps << endl;
(vol, vals) = minusKTop(P2fps, 2, {xi, altGeneralWeight 2});
stdio << "(-K)^2 por Atiyah-Bott : " << vol << "   (esperado 9)" << endl;
stdio << "P_t por BB             : " << bbPoincare(P2fps, xi) << endl;
be = buildEdges(P2fps, xi);
stdio << "grafo unico            : " << be#"unique" << endl;
for ed in be#"edges" do (
    stdio << "  arista " << ed#"names" << "  chi " << ed#"chi"
          << "  deg N " << ed#"degN" << "  K.C " << ed#"KC" << endl;
    );
stdio << "-K             : " << fanoVerdict be#"edges" << endl;
stdio << "indice de Fano : " << fanoIndex be#"edges" << "   (esperado 3)" << endl;

-- ---------------------------------------------------------------------------
line "capa 4  un caso real, y el diagnostico de ambiguedad";

grec = (fx#"gkm")#1;                     -- caso de dim 3 con grafo ambiguo
gfps = fixedPointsFromFixture grec;
stdio << "rayos " << grec#"rays" << "  c1 " << grec#"c1"
      << "  c2 " << grec#"c2" << "  H " << grec#"H" << endl;
stdio << "puntos fijos : " << #gfps << "   dim M : " << grec#"dimM" << endl;
(gvol, gvals) = minusKTop(gfps, grec#"dimM", {xi, altGeneralWeight 2});
stdio << "(-K)^3   : " << gvol << endl;
gpoin = bbPoincare(gfps, xi);
stdio << "rho      : " << (if gpoin#?2 then gpoin#2 else 0) << endl;
gbe = buildEdges(gfps, xi);
amb = ambiguityReport gbe;
stdio << "completaciones        : " << amb#"nCompletions" << endl;
stdio << "multiconjuntos K.C    : " << amb#"nDistinctKC" << endl;
stdio << "veredicto             : " << amb#"verdict" << endl;
stdio << endl
      << "  OJO: el volumen y rho SI estan determinados (Atiyah-Bott y BB" << endl
      << "  solo necesitan los puntos fijos, no el grafo).  Lo que queda" << endl
      << "  indeterminado es Fano/indice." << endl;

-- ---------------------------------------------------------------------------
line "capa 5  componentes fijas de dimension positiva";

-- P^3 con C^* de pesos (0,0,1,1): el locus fijo son DOS RECTAS, no puntos.
-- Los pesos normales en cada recta son {1,1}, pero el fibrado es O(1)+O(1),
-- de grado 2: ese grado NO esta en la tabla de pesos y sin el la
-- localizacion daria 48 en vez de 64.
L1 = normalComponent("L1", {{0},{1},{1}}, 1, 0, "recta");
L2 = normalComponent("L2", {{0},{-1},{-1}}, 1, 0, "recta");
stdio << "normal de L1 : " << L1#"normal"
      << "   (caracter, multiplicidad)" << endl;
for z in {{1},{3},{-5}} do (
    (k1, c1m) := normalContribution(L1, 3, z, "c1n");
    (k2, c2m) := normalContribution(L2, 3, z, "c1n");
    bien := k1 + k2 + 2*(c1m#{1}) + 2*(c2m#{-1});
    mal  := k1 + k2;                     -- como si deg c_1(N) fuera 0
    stdio << "  xi = " << z << "   con los grados correctos: " << bien
          << "    ignorandolos: " << mal << endl;
    );
stdio << "  (-K_{P^3})^3 = 4^3 = 64" << endl;

stdio << endl << "  y el criterio de amplitud sobre la componente:" << endl;
nrec = ((fx#"normal")#"real")#0;
ncomps = apply(nrec#"components", cc -> normalComponent(
    cc#"name",
    flatten(apply(cc#"normal", pr -> toList((pr#1) : (pr#0)))
            | toList((cc#"nZero") : {{0, 0}})),
    cc#"nZero", 0, cc#"kind"));
nres = solveNormalDegrees(ncomps, nrec#"dimM");
stdio << "  " << nrec#"label" << endl;
stdio << "  estado   : " << nres#"status" << endl;
for pp in pairs(nres#"degrees") do (
    stdio << "  deg c_1(N_" << pp#0#1 << ") en " << pp#0#0
          << " = " << pp#1 << endl;
    );
for pp in pairs(nres#"degK") do (
    veredicto := (
        if pp#1 > 0 then "AMPLIO en F"
        else if pp#1 == 0 then "trivial (curva flopping)"
        else "NO amplio");
    stdio << "  deg(-K_M|_" << pp#0 << ") = " << pp#1
          << "   -> " << veredicto << endl;
    );
stdio << "  (-K_M)^3 : " << nres#"volume" << endl;

stdio << endl << "=== fin del demo ===" << endl;

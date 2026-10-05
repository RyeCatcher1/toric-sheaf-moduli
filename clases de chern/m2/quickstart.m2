-- quickstart.m2 -- the whole pipeline on one example, in six short steps.
--
--     M2 --script quickstart.m2          (run from this m2/ directory)
--
-- The same six steps, in Python notation, are in  ../quickstart.py .
--
-- THE EXAMPLE
--     X  = Bl_2 P^2, the toric surface with rays (1,0),(0,1),(-1,1),(0,-1),(1,-1)
--     M  = M_H(2, c1, c2), stable rank-2 sheaves on X with
--          c1 = (1,1,0)  in the Picard basis {D3, D4, D5}
--          c2 = 2
--          H  = (1,3,1)
--
-- The answer is the del Pezzo threefold V_7 = Bl_pt P^3: a Fano threefold
-- with Picard rank 2, Fano index 2 and (-K)^3 = 56.

needsPackage("ToricSheafModuli", FileName => "ToricSheafModuli.m2");

S  = toricSurface {{1,0},{0,1},{-1,1},{0,-1},{1,-1}};
c1 = {1,1,0};
c2 = 2;
H  = {1,3,1};

-- ---------------------------------------------------------------------------
stdio << "1. The surface" << endl;
mK = minusCanonical S;
stdio << "   rho = " << S#"rho"
      << "   intersection form on {D3,D4,D5} = " << S#"intMatrix" << endl;
stdio << "   D_i^2 = " << S#"selfInt" << endl;
stdio << "   -K = " << mK << "   (-K)^2 = " << intersectionForm(S, mK, mK) << endl;

-- ---------------------------------------------------------------------------
stdio << endl << "2. The moduli numbers" << endl;
md = modulusData(S, c1, c2, H);
stdio << "   c1^2 = " << md#"c1Sq" << "   c1.H = " << md#"c1DotH"
      << "   (odd: " << md#"c1DotHodd" << ")" << endl;
stdio << "   dim M = " << md#"dimM" << "   H ample: " << md#"ample" << endl;

-- ---------------------------------------------------------------------------
stdio << endl << "3. Walls and chambers (exact, no grid)" << endl;
ec = exactChambers(S, c1, c2);
stdio << "   " << ec#"nWalls" << " numerical wall(s): " << ec#"walls" << endl;
stdio << "   wall list stabilised: " << ec#"wallsStabilized" << endl;
stdio << "   " << ec#"nChambers" << " chamber(s); one H per chamber: "
      << ec#"representatives" << endl;

-- ---------------------------------------------------------------------------
-- The ENUMERATION of torus-fixed sheaves (Klyachko-Kool) is not ported to M2:
-- these tangent weights are the output of step 4 of ../quickstart.py, typed
-- in.  From here on everything is computed in M2.
stdio << endl << "4. Torus-fixed points and their tangent weights Ext^1(E,E)" << endl;
fps = {
    tFixedPoint("d0.0", {{1,0},{0,-1},{1,1}}),
    tFixedPoint("d0.1", {{0,1},{-1,0},{1,1}}),
    tFixedPoint("d0.2", {{1,0},{0,1},{1,1}}),
    tFixedPoint("d0.3", {{1,0},{0,-1},{-1,-1}}),
    tFixedPoint("d0.4", {{-1,0},{2,1},{-1,-1}}),
    tFixedPoint("d0.5", {{-1,0},{-1,-1},{-2,-1}})
    };
stdio << "   " << #fps << " fixed points, pairwise independent weights: "
      << first pairwiseIndependent fps << endl;

-- ---------------------------------------------------------------------------
stdio << endl << "5. Betti numbers (Bialynicki-Birula)" << endl;
xi = generalWeight 2;
poin = bbPoincare(fps, xi);          -- HashTable  degree 2k => b_{2k}
stdio << "   P_t(M) = " << fmtBetti apply(4, k -> if poin#?(2*k) then poin#(2*k) else 0)
      << endl;
stdio << "   rho(M) = b_2 = " << poin#2 << endl;

-- ---------------------------------------------------------------------------
stdio << endl << "6. GKM graph and the anticanonical class" << endl;
be = buildEdges(fps, xi);
stdio << "   graph forced (unique): " << be#"unique" << endl;
stdio << "   K_M.C over the " << #(be#"edges") << " invariant curves: "
      << sort apply(be#"edges", ed -> ed#"KC") << endl;
(vol, vals) = minusKTop(fps, 3, {xi, altGeneralWeight 2});
stdio << "   -K_M is " << fanoVerdict be#"edges"
      << "   Fano index = " << fanoIndex be#"edges"
      << "   (-K_M)^3 = " << vol << endl;
stdio << endl << "   rho 2, index 2, (-K)^3 = 56: this is V_7 = Bl_pt P^3." << endl;

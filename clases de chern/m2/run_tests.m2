-- run_tests.m2 -- verificacion completa de ToricSheafModuli.
--
--     M2 --script run_tests.m2
--
-- Dos niveles:
--   1) los bloques TEST del paquete (autonomos, sin datos externos)
--   2) runSelfTest: contraste contra los valores calculados por el Python,
--      en m2_fixtures.m2.  Regenerarlos con:  python ../gen_m2_fixtures.py
needsPackage("ToricSheafModuli", FileName => "ToricSheafModuli.m2");

stdio << "### 1) bloques TEST del paquete" << endl;
check "ToricSheafModuli";
stdio << "    TESTs: PASAN" << endl;

stdio << endl << "### 2) contraste contra el Python" << endl;
ok = runSelfTest "m2_fixtures.m2";
if ok then (
    stdio << endl << "TODO PASA" << endl;
    exit 0;
    ) else (
    stdio << endl << "HAY FALLOS" << endl;
    exit 1;
    );

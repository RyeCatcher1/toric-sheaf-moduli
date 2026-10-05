-- Contrasta ToricSheafModuli.m2 contra los valores calculados por el Python.
-- Regenera los fixtures con:  python gen_m2_fixtures.py
needsPackage("ToricSheafModuli", FileName => "ToricSheafModuli.m2");
ok = runSelfTest "m2_fixtures.m2";
if ok then (print "SELFTEST: PASA"; exit 0) else (print "SELFTEST: FALLA"; exit 1);

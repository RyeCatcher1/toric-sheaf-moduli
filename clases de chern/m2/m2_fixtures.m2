-- m2_fixtures.m2  --  GENERADO por gen_m2_fixtures.py
-- NO editar a mano: se regenera con
--     python gen_m2_fixtures.py
--
-- Valores de referencia calculados por el codigo Python del
-- proyecto.  El selftest de ToricSheafModuli.m2 compara sus
-- resultados contra estos, asi que un cambio de convencion
-- en cualquiera de los dos lados salta inmediatamente.

fixtures = new HashTable from {
  "surfaces" => {
    new HashTable from {
      "name" => "P2",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, -1}
      },
      "normalized" => {
        {1, 0},
        {0, 1},
        {-1, -1}
      },
      "rho" => 1,
      "nrays" => 3,
      "intMatrix" => {
        {1}
      },
      "DinBasis" => {
        {1},
        {1},
        {1}
      },
      "selfInt" => {1, 1, 1},
      "minusK" => {3},
      "minusKSq" => 9
    },
    new HashTable from {
      "name" => "P1xP1",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 0},
        {0, -1}
      },
      "normalized" => {
        {1, 0},
        {0, 1},
        {-1, 0},
        {0, -1}
      },
      "rho" => 2,
      "nrays" => 4,
      "intMatrix" => {
        {0, 1},
        {1, 0}
      },
      "DinBasis" => {
        {1, 0},
        {0, 1},
        {1, 0},
        {0, 1}
      },
      "selfInt" => {0, 0, 0, 0},
      "minusK" => {2, 2},
      "minusKSq" => 8
    },
    new HashTable from {
      "name" => "F1",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {0, -1}
      },
      "normalized" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {0, -1}
      },
      "rho" => 2,
      "nrays" => 4,
      "intMatrix" => {
        {0, 1},
        {1, 1}
      },
      "DinBasis" => {
        {1, 0},
        {-1, 1},
        {1, 0},
        {0, 1}
      },
      "selfInt" => {0, -1, 0, 1},
      "minusK" => {1, 2},
      "minusKSq" => 8
    },
    new HashTable from {
      "name" => "dP7",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 0},
        {-1, -1},
        {0, -1}
      },
      "normalized" => {
        {1, 0},
        {0, 1},
        {-1, 0},
        {-1, -1},
        {0, -1}
      },
      "rho" => 3,
      "nrays" => 5,
      "intMatrix" => {
        {-1, 1, 0},
        {1, -1, 1},
        {0, 1, -1}
      },
      "DinBasis" => {
        {1, 1, 0},
        {0, 1, 1},
        {1, 0, 0},
        {0, 1, 0},
        {0, 0, 1}
      },
      "selfInt" => {0, 0, -1, -1, -1},
      "minusK" => {2, 3, 2},
      "minusKSq" => 7
    },
    new HashTable from {
      "name" => "dP6",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {-1, 0},
        {0, -1},
        {1, -1}
      },
      "normalized" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {-1, 0},
        {0, -1},
        {1, -1}
      },
      "rho" => 4,
      "nrays" => 6,
      "intMatrix" => {
        {-1, 1, 0, 0},
        {1, -1, 1, 0},
        {0, 1, -1, 1},
        {0, 0, 1, -1}
      },
      "DinBasis" => {
        {1, 1, 0, -1},
        {-1, 0, 1, 1},
        {1, 0, 0, 0},
        {0, 1, 0, 0},
        {0, 0, 1, 0},
        {0, 0, 0, 1}
      },
      "selfInt" => {-1, -1, -1, -1, -1, -1},
      "minusK" => {1, 2, 2, 1},
      "minusKSq" => 6
    },
    new HashTable from {
      "name" => "P2+3",
      "rays" => {
        {1, 0},
        {2, 1},
        {1, 1},
        {0, 1},
        {-1, -1},
        {0, -1}
      },
      "normalized" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {-2, 1},
        {1, -1},
        {2, -1}
      },
      "rho" => 4,
      "nrays" => 6,
      "intMatrix" => {
        {-2, 1, 0, 0},
        {1, 0, 1, 0},
        {0, 1, 0, 1},
        {0, 0, 1, -1}
      },
      "DinBasis" => {
        {1, 2, -1, -2},
        {-1, -1, 1, 1},
        {1, 0, 0, 0},
        {0, 1, 0, 0},
        {0, 0, 1, 0},
        {0, 0, 0, 1}
      },
      "selfInt" => {-2, -1, -2, 0, 0, -1},
      "minusK" => {1, 2, 1, 0},
      "minusKSq" => 6
    },
    new HashTable from {
      "name" => "P2+3b",
      "rays" => {
        {1, 0},
        {1, 1},
        {1, 2},
        {0, 1},
        {-1, 0},
        {-1, -1}
      },
      "normalized" => {
        {1, 0},
        {0, 1},
        {-1, 2},
        {-1, 1},
        {-1, 0},
        {0, -1}
      },
      "rho" => 4,
      "nrays" => 6,
      "intMatrix" => {
        {-1, 1, 0, 0},
        {1, -2, 1, 0},
        {0, 1, -1, 1},
        {0, 0, 1, 0}
      },
      "DinBasis" => {
        {1, 1, 1, 0},
        {-2, -1, 0, 1},
        {1, 0, 0, 0},
        {0, 1, 0, 0},
        {0, 0, 1, 0},
        {0, 0, 0, 1}
      },
      "selfInt" => {0, -2, -1, -2, -1, 0},
      "minusK" => {0, 1, 2, 2},
      "minusKSq" => 6
    }
  },
  "moduli" => {
    new HashTable from {
      "surface" => "P2+3",
      "rays" => {
        {1, 0},
        {2, 1},
        {1, 1},
        {0, 1},
        {-1, -1},
        {0, -1}
      },
      "c1" => {1, 0, 0, 0},
      "c2" => 1,
      "H" => {1, 3, 2, 1},
      "c1Sq" => -2,
      "c1DotH" => 1,
      "dimM" => 3,
      "disc" => 6,
      "HdotD" => {1, 1, 1, 3, 4, 1},
      "ample" => true
    },
    new HashTable from {
      "surface" => "P2+3",
      "rays" => {
        {1, 0},
        {2, 1},
        {1, 1},
        {0, 1},
        {-1, -1},
        {0, -1}
      },
      "c1" => {0, 0, 0, 1},
      "c2" => 3,
      "H" => {1, 3, 2, 1},
      "c1Sq" => -1,
      "c1DotH" => 1,
      "dimM" => 10,
      "disc" => 13,
      "HdotD" => {1, 1, 1, 3, 4, 1},
      "ample" => true
    },
    new HashTable from {
      "surface" => "P2+3b",
      "rays" => {
        {1, 0},
        {1, 1},
        {1, 2},
        {0, 1},
        {-1, 0},
        {-1, -1}
      },
      "c1" => {0, 1, 0, 1},
      "c2" => 1,
      "H" => {1, 2, 4, 4},
      "c1Sq" => -2,
      "c1DotH" => 5,
      "dimM" => 3,
      "disc" => 6,
      "HdotD" => {4, 1, 1, 1, 2, 4},
      "ample" => true
    },
    new HashTable from {
      "surface" => "F1",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {0, -1}
      },
      "c1" => {1, 1},
      "c2" => 2,
      "H" => {1, 2},
      "c1Sq" => 3,
      "c1DotH" => 5,
      "dimM" => 2,
      "disc" => 5,
      "HdotD" => {2, 1, 2, 3},
      "ample" => true
    },
    new HashTable from {
      "surface" => "dP6",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {-1, 0},
        {0, -1},
        {1, -1}
      },
      "c1" => {0, 1, 0, 1},
      "c2" => 1,
      "H" => {2, 3, 3, 2},
      "c1Sq" => -2,
      "c1DotH" => 3,
      "dimM" => 3,
      "disc" => 6,
      "HdotD" => {2, 2, 1, 2, 2, 1},
      "ample" => true
    },
    new HashTable from {
      "surface" => "dP7",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 0},
        {-1, -1},
        {0, -1}
      },
      "c1" => {0, 1, 0},
      "c2" => 1,
      "H" => {2, 3, 2},
      "c1Sq" => -1,
      "c1DotH" => 1,
      "dimM" => 2,
      "disc" => 5,
      "HdotD" => {2, 2, 1, 1, 1},
      "ample" => true
    },
    new HashTable from {
      "surface" => "P2",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, -1}
      },
      "c1" => {1},
      "c2" => 2,
      "H" => {1},
      "c1Sq" => 1,
      "c1DotH" => 1,
      "dimM" => 4,
      "disc" => 7,
      "HdotD" => {1, 1, 1},
      "ample" => true
    }
  },
  "walls" => {
    new HashTable from {
      "surface" => "F1",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {0, -1}
      },
      "c1" => {1, 1},
      "c2" => 2,
      "nWalls" => 1,
      "walls" => {
        {1, -2}
      },
      "nChambers" => 2,
      "chambers" => {
        {1, 1},
        {3, 1}
      },
      "nChambersNoOddH" => 0
    },
    new HashTable from {
      "surface" => "dP6",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {-1, 0},
        {0, -1},
        {1, -1}
      },
      "c1" => {0, 1, 0, 1},
      "c2" => 1,
      "nWalls" => 8,
      "walls" => {
        {1, -3, 0, 1},
        {1, -3, 2, -1},
        {1, -1, 0, 1},
        {1, 1, -2, 1},
        {1, 1, -2, 3},
        {1, 1, 0, -1},
        {3, -1, 0, 1},
        {3, -1, 0, 3}
      },
      "nChambers" => 12,
      "chambers" => {
        {1, 2, 3, 2},
        {1, 2, 5, 4},
        {1, 2, 7, 6},
        {1, 3, 3, 1},
        {1, 3, 6, 5},
        {1, 5, 5, 1},
        {1, 6, 6, 2},
        {1, 7, 7, 1},
        {2, 3, 3, 2},
        {2, 3, 6, 4},
        {2, 4, 3, 1},
        {2, 6, 6, 1}
      },
      "nChambersNoOddH" => 0
    },
    new HashTable from {
      "surface" => "dP7",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 0},
        {-1, -1},
        {0, -1}
      },
      "c1" => {0, 1, 0},
      "c2" => 1,
      "nWalls" => 0,
      "walls" => {},
      "nChambers" => 1,
      "chambers" => {
        {2, 3, 2}
      },
      "nChambersNoOddH" => 0
    },
    new HashTable from {
      "surface" => "P2",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, -1}
      },
      "c1" => {1},
      "c2" => 2,
      "nWalls" => 0,
      "walls" => {},
      "nChambers" => 1,
      "chambers" => {
        {1}
      },
      "nChambersNoOddH" => 0
    },
    new HashTable from {
      "surface" => "P2+3",
      "rays" => {
        {1, 0},
        {2, 1},
        {1, 1},
        {0, 1},
        {-1, -1},
        {0, -1}
      },
      "c1" => {1, 0, 0, 0},
      "c2" => 1,
      "nWalls" => 4,
      "walls" => {
        {0, 1, -2, 2},
        {2, -1, 2, -2},
        {2, -1, 2, 0},
        {4, -1, 2, 0}
      },
      "nChambers" => 5,
      "chambers" => {
        {1, 3, 2, 1},
        {1, 3, 3, 1},
        {1, 5, 2, 1},
        {1, 7, 2, 1},
        {1, 9, 2, 1}
      },
      "nChambersNoOddH" => 0
    }
  },
  "polygons" => new HashTable from {
    "polygon" => {
      new HashTable from {
        "b" => 3,
        "w" => {1, 1, 1},
        "betti" => {1},
        "how" => "point"
      },
      new HashTable from {
        "b" => 4,
        "w" => {1, 3, 4, 1},
        "betti" => {1, 1},
        "how" => "Mbar_0,4 = P^1  (exact, any generic w)"
      },
      new HashTable from {
        "b" => 4,
        "w" => {1, 1, 3, 4},
        "betti" => {1, 1},
        "how" => "Mbar_0,4 = P^1  (exact, any generic w)"
      },
      new HashTable from {
        "b" => 5,
        "w" => {1, 1, 1, 1, 1},
        "betti" => {1, 5, 1},
        "how" => "pentagon space, 0 long pair(s) -> Mbar_0,5 = dP5  (exact)"
      },
      new HashTable from {
        "b" => 5,
        "w" => {1, 2, 2, 3, 3},
        "betti" => {1, 4, 1},
        "how" => "pentagon space, 1 long pair(s) -> P^2 # 3 P^2bar  (exact)"
      },
      new HashTable from {
        "b" => 5,
        "w" => {1, 1, 2, 2, 3},
        "betti" => {1, 3, 1},
        "how" => "pentagon space, 2 long pair(s) -> P^2 # 2 P^2bar  (exact)"
      },
      new HashTable from {
        "b" => 5,
        "w" => {1, 1, 1, 2, 4},
        "betti" => {1, 1, 1},
        "how" => "pentagon space, 4 long pair(s) -> P^2  (exact)"
      },
      new HashTable from {
        "b" => 6,
        "w" => {1, 1, 1, 1, 1, 1},
        "betti" => {1, 16, 16, 1},
        "how" => "Mbar_0,6 value (DM chamber). Upper bound: off-chamber F is a blow-down with smaller Betti; exact value needs Hausmann-Knutson at w=[1, 1, 1, 1, 1, 1]"
      }
    },
    "m0n" => {
      new HashTable from {
        "n" => 4,
        "betti" => {1, 1}
      },
      new HashTable from {
        "n" => 5,
        "betti" => {1, 5, 1}
      },
      new HashTable from {
        "n" => 6,
        "betti" => {1, 16, 16, 1}
      },
      new HashTable from {
        "n" => 7,
        "betti" => {1, 42, 127, 42, 1}
      },
      new HashTable from {
        "n" => 8,
        "betti" => {1, 99, 715, 715, 99, 1}
      },
      new HashTable from {
        "n" => 9,
        "betti" => {1, 219, 3292, 7723, 3292, 219, 1}
      }
    }
  },
  "bb" => {
    new HashTable from {
      "label" => "worked_dim3",
      "rays" => {
        {1, 0},
        {2, 1},
        {1, 1},
        {0, 1},
        {-1, -1},
        {0, -1}
      },
      "c1" => {1, 0, 0, 0},
      "c2" => 1,
      "H" => {1, 3, 2, 1},
      "maxDelta" => 4,
      "dimM" => 3,
      "HdotD" => {1, 1, 1, 3, 4, 1},
      "nStrata" => 10,
      "strata" => {
        new HashTable from {
          "d" => 0,
          "nPlus" => 1,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 0, 1, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 1,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 5},
            {3},
            {4}
          },
          "deltas" => {0, 1, 0, 1, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 1,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {3, 5},
            {4}
          },
          "deltas" => {0, 1, 0, 1, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 1,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 0, 1, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {5}
          },
          "deltas" => {1, 1, 1, 1, 0, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {3}
          },
          "deltas" => {1, 1, 1, 1, 0, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {3}
          },
          "deltas" => {1, 1, 1, 1, 0, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 1,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {4}
          },
          "deltas" => {1, 2, 0, 2, 1, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 1,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 0, 1, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 0,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {3},
            {4}
          },
          "deltas" => {2, 3, 0, 1, 1, 1}
        }
      },
      "betti" => {1, 3, 3, 1},
      "nIsolated" => 6,
      "nComponents" => 1,
      "nBoundary" => 3
    },
    new HashTable from {
      "label" => "worked_dim10",
      "rays" => {
        {1, 0},
        {2, 1},
        {1, 1},
        {0, 1},
        {-1, -1},
        {0, -1}
      },
      "c1" => {0, 0, 0, 1},
      "c2" => 3,
      "H" => {1, 3, 2, 1},
      "maxDelta" => 7,
      "dimM" => 10,
      "HdotD" => {1, 1, 1, 3, 4, 1},
      "nStrata" => 761,
      "strata" => {
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 0, 2, 2, 2, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3, 5},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 4},
            {2, 3},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {2},
            {4}
          },
          "deltas" => {1, 0, 1, 0, 1, 3}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {2, 4},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0},
            {2, 4, 5},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {2},
            {3},
            {4}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0},
            {2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 0, 1, 2, 1, 3}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 0, 1, 2, 1, 3}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0},
            {1, 5},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0},
            {1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {4}
          },
          "deltas" => {1, 1, 0, 3, 2, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {4, 5}
          },
          "deltas" => {1, 1, 0, 3, 2, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0},
            {1, 2},
            {3}
          },
          "deltas" => {1, 1, 2, 1, 0, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {3}
          },
          "deltas" => {1, 1, 2, 1, 0, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 5},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0},
            {1, 2, 5},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0},
            {1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3, 5},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 4},
            {2, 3},
            {5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1, 2},
            {3}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1, 2},
            {3}
          },
          "deltas" => {1, 2, 1, 2, 1, 3}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 2, 1, 2, 1, 3}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 3, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0},
            {1, 2, 3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 5, 2, 1, 2, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 4},
            {3}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0},
            {1, 2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 4},
            {3}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 4, 5},
            {2},
            {3}
          },
          "deltas" => {2, 1, 1, 3, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 3, 5, 3, 4}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {3},
            {4}
          },
          "deltas" => {2, 2, 0, 2, 2, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {4, 5}
          },
          "deltas" => {2, 2, 0, 2, 2, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {2, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {3, 4}
          },
          "deltas" => {2, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 3, 1, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 3, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 3, 1, 3, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {2, 4, 0, 2, 0, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 5, 3, 1, 3, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {3, 1, 2, 5, 2, 6}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {3, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 2, 1, 2, 1, 3}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {3, 2, 1, 2, 1, 3}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {4}
          },
          "deltas" => {3, 3, 0, 1, 2, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {3},
            {4}
          },
          "deltas" => {3, 3, 0, 1, 2, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 3, 2, 1, 2, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {3, 6, 3, 0, 3, 1}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {4, 5, 1, 3, 1, 2}
        },
        new HashTable from {
          "d" => 0,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {4, 7, 3, 1, 3, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 2,
          "nFree" => 1,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 3},
            {2},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 2,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2, 3},
            {4},
            {5}
          },
          "deltas" => {0, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {0, 3, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {2},
            {3}
          },
          "deltas" => {1, 0, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {3},
            {5}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {1, 1, 2, 3, 2, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1, 2},
            {4}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4, 5}
          },
          "deltas" => {1, 2, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {1, 3, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 5},
            {2, 3},
            {4}
          },
          "deltas" => {2, 1, 1, 1, 1, 2}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 9,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 4, 5},
            {1},
            {2, 3}
          },
          "deltas" => {2, 1, 1, 3, 1, 4}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {2, 4, 2, 0, 2, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 1,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2, 5},
            {3},
            {4}
          },
          "deltas" => {3, 4, 1, 2, 1, 1}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 1,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {3, 5, 2, 1, 2, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 1,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 2,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 9,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1, 2},
            {3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 1,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 2,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 9,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {1},
            {2, 3},
            {4}
          },
          "deltas" => {0, 1, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 9,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 10,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 8,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 9,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 5},
            {1},
            {3}
          },
          "deltas" => {1, 1, 0, 1, 0, 2}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 1,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 7,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 1,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {4},
            {5}
          },
          "deltas" => {1, 2, 1, 0, 1, 1}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 1,
          "nFree" => 1,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 1,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 0,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 2,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 3,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 4,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 6,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        },
        new HashTable from {
          "d" => 2,
          "nPlus" => 5,
          "nZero" => 0,
          "nFree" => 0,
          "blocks" => {
            {0, 1, 2},
            {3},
            {4}
          },
          "deltas" => {2, 3, 1, 1, 1, 0}
        }
      },
      "betti" => {1, 5, 21, 67, 161, 242, 161, 67, 21, 5, 1},
      "nIsolated" => 640,
      "nComponents" => 55,
      "nBoundary" => 66
    }
  },
  "gkm" => {
    new HashTable from {
      "label" => "dim3_48",
      "rays" => {
        {1, 0},
        {1, 1},
        {1, 2},
        {0, 1},
        {-1, 0},
        {-1, -1}
      },
      "c1" => {0, 1, 0, 1},
      "c2" => 1,
      "H" => {1, 2, 4, 4},
      "maxDelta" => 4,
      "dimM" => 3,
      "nFixed" => 10,
      "points" => {
        new HashTable from {
          "nPlus" => 0,
          "nZero" => 1,
          "weights" => {
            {-1, 0},
            {0, -1},
            {0, 0}
          }
        },
        new HashTable from {
          "nPlus" => 0,
          "nZero" => 1,
          "weights" => {
            {-1, 0},
            {0, -1},
            {0, 0}
          }
        },
        new HashTable from {
          "nPlus" => 0,
          "nZero" => 1,
          "weights" => {
            {-1, 0},
            {0, -1},
            {0, 0}
          }
        },
        new HashTable from {
          "nPlus" => 0,
          "nZero" => 1,
          "weights" => {
            {-1, 0},
            {0, -1},
            {0, 0}
          }
        },
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-2, 0},
            {0, -1},
            {1, 0}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {0, -1},
            {1, 0},
            {2, 0}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {-1, -1},
            {0, 1},
            {0, 1}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {-2, -1},
            {0, 1},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 3,
          "nZero" => 0,
          "weights" => {
            {0, 1},
            {1, 1},
            {2, 1}
          }
        },
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-1, -1},
            {0, -1},
            {0, 1}
          }
        }
      },
      "xi" => {1, 1009},
      "xiAlt" => {1, 9973}
    },
    new HashTable from {
      "label" => "dim3_ambiguo",
      "rays" => {
        {1, 0},
        {2, 1},
        {1, 1},
        {1, 2},
        {0, 1},
        {-1, -1}
      },
      "c1" => {1, 0, 0, 1},
      "c2" => 1,
      "H" => {1, 4, 4, 2},
      "maxDelta" => 4,
      "dimM" => 3,
      "nFixed" => 8,
      "points" => {
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-2, -3},
            {-1, -1},
            {1, 2}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {-1, -1},
            {1, 2},
            {2, 3}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {-1, 0},
            {0, 1},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 3,
          "nZero" => 0,
          "weights" => {
            {0, 1},
            {1, 0},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-1, 0},
            {0, -1},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {0, -1},
            {1, 0},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 0,
          "nZero" => 0,
          "weights" => {
            {-2, -3},
            {-1, -2},
            {-1, -1}
          }
        },
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-1, -2},
            {-1, -1},
            {2, 3}
          }
        }
      },
      "xi" => {1, 1009},
      "xiAlt" => {1, 9973},
      "pairwiseIndependent" => true,
      "minusKTop" => "48",
      "bbPoincare" => new HashTable from {
        "0" => 1,
        "2" => 3,
        "4" => 3,
        "6" => 1
      },
      "rho" => 3,
      "nCompletions" => 2,
      "unique" => false
    },
    new HashTable from {
      "label" => "dim3_dP6",
      "rays" => {
        {1, 0},
        {0, 1},
        {-1, 1},
        {-1, 0},
        {0, -1},
        {1, -1}
      },
      "c1" => {0, 1, 0, 1},
      "c2" => 1,
      "H" => {2, 3, 3, 2},
      "maxDelta" => 4,
      "dimM" => 3,
      "nFixed" => 8,
      "points" => {
        new HashTable from {
          "nPlus" => 0,
          "nZero" => 0,
          "weights" => {
            {-1, -1},
            {-1, 0},
            {0, -1}
          }
        },
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-1, 0},
            {0, -1},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-1, -1},
            {-1, 0},
            {0, 1}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {-1, 0},
            {0, 1},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {-1, -1},
            {0, 1},
            {1, 0}
          }
        },
        new HashTable from {
          "nPlus" => 3,
          "nZero" => 0,
          "weights" => {
            {0, 1},
            {1, 0},
            {1, 1}
          }
        },
        new HashTable from {
          "nPlus" => 1,
          "nZero" => 0,
          "weights" => {
            {-1, -1},
            {0, -1},
            {1, 0}
          }
        },
        new HashTable from {
          "nPlus" => 2,
          "nZero" => 0,
          "weights" => {
            {0, -1},
            {1, 0},
            {1, 1}
          }
        }
      },
      "xi" => {1, 1009},
      "xiAlt" => {1, 9973},
      "pairwiseIndependent" => true,
      "minusKTop" => "48",
      "bbPoincare" => new HashTable from {
        "0" => 1,
        "2" => 3,
        "4" => 3,
        "6" => 1
      },
      "rho" => 3,
      "nCompletions" => 4,
      "unique" => false
    }
  },
  "normal" => new HashTable from {
    "synthetic" => {
      new HashTable from {
        "label" => "P2_weights_001",
        "n" => 2,
        "expectedVol" => "9",
        "components" => {
          new HashTable from {
            "name" => "L",
            "weights" => {
              {0},
              {1}
            },
            "nZero" => 1,
            "d" => new HashTable from {
              "1" => 1
            }
          },
          new HashTable from {
            "name" => "pt",
            "weights" => {
              {-1},
              {-1}
            },
            "nZero" => 0,
            "d" => new HashTable from {}
          }
        }
      },
      new HashTable from {
        "label" => "P3_weights_0011",
        "n" => 3,
        "expectedVol" => "64",
        "expectedC1C2" => "24",
        "components" => {
          new HashTable from {
            "name" => "L1",
            "weights" => {
              {0},
              {1},
              {1}
            },
            "nZero" => 1,
            "d" => new HashTable from {
              "1" => 2
            }
          },
          new HashTable from {
            "name" => "L2",
            "weights" => {
              {0},
              {-1},
              {-1}
            },
            "nZero" => 1,
            "d" => new HashTable from {
              "-1" => 2
            }
          }
        }
      }
    },
    "real" => {
      new HashTable from {
        "label" => "P2+3_H1321",
        "rays" => {
          {1, 0},
          {2, 1},
          {1, 1},
          {0, 1},
          {-1, -1},
          {0, -1}
        },
        "c1" => {1, 0, 0, 0},
        "c2" => 1,
        "H" => {1, 3, 2, 1},
        "dimM" => 3,
        "components" => {
          new HashTable from {
            "name" => "F0",
            "nZero" => 1,
            "kind" => "poligono b=4",
            "normal" => {
              {
                {-1, -2},
                1
              },
              {
                {1, 1},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p1",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {0, -1},
                1
              },
              {
                {1, 2},
                2
              }
            }
          },
          new HashTable from {
            "name" => "p2",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-1, 0},
                1
              },
              {
                {0, 1},
                1
              },
              {
                {1, 2},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p3",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {0, 1},
                1
              },
              {
                {1, 0},
                1
              },
              {
                {1, 2},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p4",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-1, -1},
                1
              },
              {
                {0, -1},
                1
              },
              {
                {1, 1},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p5",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-1, -2},
                1
              },
              {
                {-1, -1},
                1
              },
              {
                {2, 2},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p6",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-2, -2},
                1
              },
              {
                {-1, -2},
                1
              },
              {
                {-1, -1},
                1
              }
            }
          }
        },
        "status" => "determinado",
        "degreeList" => {
          new HashTable from {
            "comp" => "F0",
            "chi" => {-1, -2},
            "value" => "1"
          },
          new HashTable from {
            "comp" => "F0",
            "chi" => {1, 1},
            "value" => "-1"
          }
        },
        "degK" => new HashTable from {
          "F0" => "2"
        },
        "volume" => "48"
      },
      new HashTable from {
        "label" => "P2+3_H1331",
        "rays" => {
          {1, 0},
          {2, 1},
          {1, 1},
          {0, 1},
          {-1, -1},
          {0, -1}
        },
        "c1" => {1, 0, 0, 0},
        "c2" => 1,
        "H" => {1, 3, 3, 1},
        "dimM" => 3,
        "components" => {
          new HashTable from {
            "name" => "F0",
            "nZero" => 1,
            "kind" => "poligono b=4",
            "normal" => {
              {
                {-1, -2},
                1
              },
              {
                {1, 1},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p1",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {0, -1},
                1
              },
              {
                {1, 2},
                2
              }
            }
          },
          new HashTable from {
            "name" => "p2",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-1, 0},
                1
              },
              {
                {0, 1},
                1
              },
              {
                {1, 2},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p3",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {0, 1},
                1
              },
              {
                {1, 0},
                1
              },
              {
                {1, 2},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p4",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-1, -2},
                1
              },
              {
                {0, -1},
                1
              },
              {
                {1, 2},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p5",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-1, -2},
                1
              },
              {
                {-1, -1},
                1
              },
              {
                {2, 2},
                1
              }
            }
          },
          new HashTable from {
            "name" => "p6",
            "nZero" => 0,
            "kind" => "punto",
            "normal" => {
              {
                {-2, -2},
                1
              },
              {
                {-1, -2},
                1
              },
              {
                {-1, -1},
                1
              }
            }
          }
        },
        "status" => "determinado",
        "degreeList" => {
          new HashTable from {
            "comp" => "F0",
            "chi" => {-1, -2},
            "value" => "0"
          },
          new HashTable from {
            "comp" => "F0",
            "chi" => {1, 1},
            "value" => "0"
          }
        },
        "degK" => new HashTable from {
          "F0" => "2"
        },
        "volume" => "48"
      }
    }
  }
}

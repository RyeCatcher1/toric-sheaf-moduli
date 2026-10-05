# Resumen de la conversación — Cálculo de números de Betti

## Objetivo

Calcular los números de Betti del espacio de moduli M(D) de haces torsion-free de rango 2 sobre P² con c₁ = -H, usando la descomposición de Białynicki-Birula y la clasificación de Klyachko de haces tóricos.

## Fórmula principal

La fórmula de Ext¹ (fórmula (40) del paper) es:

```
Ext¹(E,E) = 1 - Σ_σ  E(x_σ)·Ē(x_σ) / ((1-ω_opp/ω_ρ₁)(1-ω_opp/ω_ρ₂))
```

donde E(x_σ) = Σ_{i,j} (ω_ρ₁/ω_opp)^i · (ω_ρ₂/ω_opp)^j · m_σ(i,j), y m_σ(i,j) es la alternante de las dimensiones de intersección E^{ρ₁ρ₂}(i,j).

## Acción del toro

Acción estándar: (t₁,t₂)·[x:y:z] = [t₁x:t₂y:z]. Pesos: ω_α=t₁, ω_β=t₂, ω_γ=1.

## Estructura del espacio de moduli

Los puntos fijos de M(D) se estratifican por profundidad de singularidad d:

```
M(D)^T = ∐_{d=0}^{⌊D/4⌋} { haces tóricos con singularidad de longitud d }
```

- d=0: fibrados vectoriales tóricos en M(D)
- d≥1: haces cuyo doble dual está en M(D-4d), con singularidades

## Fibrados vectoriales

Vienen de sucesiones exactas equivariantes:
```
0 → O(-2D_α-D_β-D_γ) → O((a-2)D_α+(-1)D_β+(-1)D_γ) ⊕ ... → E(a,b,c) → 0
```

Las soluciones estables (a,b,c) satisfacen: f(a,b,c) = c₂ con 2·max(a,b,c) < a+b+c.

Las filtraciones resultantes:
- Rayo α: C² para i≤-2, línea (1,0) para i=-1..a-2, 0 después
- Rayo β: C² para i≤-1, línea (0,1) para i=0..b-1, 0 después
- Rayo γ: C² para i≤-1, línea (-1,-1) para i=0..c-1, 0 después

## Singularidades

Una singularidad en la posición (i₀,j₀) del cono σ reduce E^{ρ₁ρ₂}(i₀,j₀) en 1.

### Enumeración válida (dos pasos)

1. **Chequeo dimensional**: la tabla modificada debe seguir siendo un "staircase" (no-negativa, decreciente en i y j).

2. **Chequeo de inclusión de líneas**: cuando una celda pasa de dim 2 a dim 1, se debe elegir una línea. La restricción viene de los 4 vecinos (arriba, abajo, izquierda, derecha). Se propaga iterativamente. Si ningún vecino fuerza → la celda es "libre" (ℙ¹ en el locus fijo). Si dos vecinos fuerzan líneas diferentes → configuración inválida.

**Punto clave descubierto**: La propagación debe considerar las 4 direcciones, no solo abajo y derecha. Dos celdas adyacentes que ambas van 2→1 se fuerzan mutuamente si una tiene un vecino con línea fija.

**Punto clave 2**: Una reducción doble (2→0 en la misma celda) da un PUNTO, no un ℙ¹.

### Conteos por cono (para T_{P²}(-2)):

| d | Same-cone | Points | ℙ¹ |
|---|-----------|--------|-----|
| 1 | 2 | 2 | 0 |
| 2 | 5 | 5 | 0 |
| 3 | 9 | 8 | 1 |
| 4 | 18 | 14 | 4 |

## Resultados confirmados

| D | dim_C | loci | χ | Palindrómico |
|---|-------|------|---|---|
| 3 | 0 | 1 | 1 | ✓ |
| 7 | 4 | 9 | 9 | ✓ |
| 11 | 8 | 48 | 48 | ✓ |
| 15 | 12 | 200 | 203 | ✓ |
| 19 | 16 | 711 | 729 | ✓ |
| 23 | 20 | 2259 | 2346 | ✓ |
| 27 | 24 | 6588 | 6918 | ✓ |
| 31 | 28 | 17949 | 19062 | ✓ |

### Polinomios de Poincaré:

- M(7): 1 + 2t² + 3t⁴ + 2t⁶ + t⁸
- M(11): 1 + 2t² + 6t⁴ + 9t⁶ + 12t⁸ + 9t¹⁰ + 6t¹² + 2t¹⁴ + t¹⁶
- M(15): 1 + 2t² + 6t⁴ + 13t⁶ + 24t⁸ + 35t¹⁰ + 41t¹² + 35t¹⁴ + 24t¹⁶ + 13t¹⁸ + 6t²⁰ + 2t²² + t²⁴
- M(19): 1 + 2t² + 6t⁴ + 13t⁶ + 29t⁸ + 51t¹⁰ + 85t¹² + 113t¹⁴ + 129t¹⁶ + 113t¹⁸ + 85t²⁰ + 51t²² + 29t²⁴ + 13t²⁶ + 6t²⁸ + 2t³⁰ + t³²

## Estado de M(23) y superiores (RESUELTO)

Todos los moduli están correctamente calculados hasta M(31). Los datos precomputados en JSON no tienen mismatches (n_free == n_zero para todos los loci):

| D | dim_C | loci | χ | Palindrómico |
|---|-------|------|---|---|
| 23 | 20 | 2259 | 2346 | ✓ |
| 27 | 24 | 6588 | 6918 | ✓ |
| 31 | 28 | 17949 | 19062 | ✓ |

El bug histórico de `check_line_inclusion` (falsos ℙ¹ por propagación incompleta) fue corregido implementando propagación en las 4 direcciones. Ya no hay discrepancias entre el line-check geométrico y el Ext¹ algebraico.

## Estructura del código

```
calculo numeros de betti/
├── README.md                ← documentación completa
├── RESUMEN_CONVERSACION.md  ← este archivo
├── betti_helpers.py         ← funciones core (Ext¹, pesos, E-intersección, m matrices)
├── singularity_enum.py      ← enumeración de singularidades con tracking de líneas
├── betti_D3_P2.py           ← M(3) y M(7)
├── betti_D11_P2.py          ← M(11) (parcial, versión anterior)
├── betti_D11_d2.py          ← M(11) capa d=2
├── betti_D15_P2.py          ← M(15) completo
├── betti_D19_P2.py          ← M(19) completo ✓
├── betti_D23_P2.py          ← M(23) (casi correcto, falta fix ℙ¹)
├── check_p1.py              ← script para verificar ℙ¹ vs Ext¹
├── viewer_gui.py            ← GUI para inspeccionar configuraciones
├── save_tables.py           ← guardar datos a JSON
├── tables_reference.py      ← tablas de referencia
├── tables_data.json         ← datos persistentes
└── count_solutions.py       ← (en raíz) contar soluciones (a,b,c)
```

## Funciones principales

- `bundle_from_L(a,b,c)`: construye el fibrado E(a,b,c) con twist por O(-2α-β-γ)
- `compute_E_intersection(bundle, cone, padding)`: tabla E^{ρ₁ρ₂}(i,j). Usar padding=d+1.
- `m_from_E_intersection(E_int)`: alternante m(i,j)
- `compute_ext1(bundle, weights, m_dicts)`: Ext¹ vía sympy
- `classify_weights(ext1_expr, t_vars)`: n⁺, n⁻, n⁰ → n_i = n⁺
- `enumerate_all_d_configs(bundle, d)`: todas las configs de singularidad depth d
- `check_line_inclusion(...)`: validación por inclusión de líneas con propagación 4-direccional

## Bug histórico (RESUELTO)

La función `check_line_inclusion` originalmente marcaba como "free" (ℙ¹) algunas celdas que en realidad estaban forzadas por propagación indirecta a través de cadenas de celdas 2→1 adyacentes. Esto se corrigió implementando propagación en las 4 direcciones (no solo abajo y derecha). El script `check_p1.py` sirve para verificar que n₀ (Ext¹) == n_free (line-check). Actualmente todos los moduli calculados (hasta M(31)) tienen 0 mismatches.

## Parámetros para futuras ejecuciones

Para M(D) con c₁=-H:
- c₂ = (D+1)/4
- dim_C = D-3
- max d = ⌊D/4⌋
- Capa d usa fibrados de M(D-4d)
- Acción: [[1,0,0],[0,1,0]]
- padding para E-intersection: al menos d+1 (para la enumeración), y al menos max_d+1 para Ext¹
- χ conocidos: M(3)=1, M(7)=9, M(11)=48, M(15)=203, M(19)=729, M(23)=2346, M(27)=6918, M(31)=19062

## Conversión Klyachko ↔ Kool (filtraciones decrecientes vs crecientes)

La conversión es simplemente un cambio de signo en el índice:

```
E_ρ(j)  [Kool, creciente]  =  E^ρ(-j)  [Klyachko, decreciente]
```

Equivalentemente: E^ρ(i) = E_ρ(-i).

### Ejemplo: TP² en rayo 0

Klyachko (decreciente, como usa este código):
- E^ρ₀(0) = C² (completo)
- E^ρ₀(1) = span{e₂} (1-dim)
- E^ρ₀(2) = 0

Kool (creciente):
- E_ρ₀(-2) = 0
- E_ρ₀(-1) = span{e₂}
- E_ρ₀(0) = C² (completo)

### Ejemplo: E(a,b,c) en rayo β

Klyachko (este código): C² para i≤-1, línea (0,1) para i=0..b-1, 0 para i≥b.

Kool (j = -i): 0 para j≤-b, línea (0,1) para j=-(b-1)..0, C² para j≥1.

### Efecto en clases de Chern

Las fórmulas son las mismas con el signo propagado. En Klyachko: c₁ = Σ_{ρ,i} i·gr_ρ(i)·D_ρ. En Kool con crecientes: c₁ = -Σ_{ρ,j} j·gr_ρ(j)·D_ρ. El check de sanidad es siempre: TP² debe dar c₁ = 3H, c₂ = 3.

# Ambigüedad del grafo GKM: un caso donde las cámaras no bastan (y qué sí lo resuelve)

## Resumen ejecutivo

Los datos de puntos fijos (pesos tangentes de `Ext^1(E,E)`) no siempre determinan
el grafo GKM de `M(r=2,c1,c2)`. El axioma de compatibilidad es **necesario pero no
suficiente**: una ranura de peso puede admitir varios socios y sobrevivir más de una
*completion* global.

Tres herramientas, en orden creciente de potencia:

| herramienta | alcance | estado |
|---|---|---|
| axioma de compatibilidad GKM | local, por peso | insuficiente en general |
| transferencia entre cámaras | aristas entre haces estables a ambos lados | **proposición demostrada**; a veces no aporta nada |
| automorfías de la superficie | todo el grafo | resuelve el caso difícil |

**Caso de estudio** (`dP6`, `c1=[1,0,0,1]`, `c2=1`, `dim M=3`, 8 puntos fijos):
4 completions, 2 multiconjuntos distintos de `K_M·C`, y **ninguna de las 10 cámaras
GKM está forzada**, así que la transferencia entre cámaras no decide. Las automorfías
del abanico sí: sobrevive una sola completion, con `K_M·C = {-2 ×12}`, luego
`-K_M` es **amplio** y `M` **es Fano**.

## Replicación

```bash
# el caso completo: puntos fijos, pesos, las 4 completions con cada arista y su K.C
python explore_unresolved_case.py --dump

# panorama de cámaras para este (c1,c2)
python explore_unresolved_case.py --chambers

# el argumento de simetría que lo decide
python explore_unresolved_case.py --symmetry

# la transferencia entre cámaras (aquí no aporta; sí en c1=[1,0,1,0])
python gkm_chamber_transfer.py --rays "(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)" \
    --c1 1,0,0,1 --c2 1 --H1 1,3,3,2 --H2 2,3,3,1

# búsqueda sistemática de ambigüedades irreducibles por cámaras
python scan_gkm_unresolved.py --surfaces dP6,dP7 --max-dim 4 --hbox 4 --budget 520
```

Datos del caso: rayos `(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)`; base de Pic
`{D3,D4,D5,D6}`; `c1=[1,0,0,1]`; `c2=1`; `H=[1,3,3,2]`; `max_delta=3`.
`c1·H = 3` (impar), `dim M = 4c2 - c1² - 3 = 3`.

## Los 8 puntos fijos

Todos comparten `A=(0,0,-1,-1,-1,-1)` y `Δ=(1,1,1,1,1,1)`: los seis rayos están
activos y se agrupan en 3 bloques. **Lo único que los distingue es el patrón de
rectas**, es decir las 8 formas de cortar el hexágono de rayos en 3 bloques
contiguos. Esa simetría es exactamente la causa de la ambigüedad.

## Por qué las cámaras no ayudan

Hay 10 cámaras GKM para este `(c1,c2)` pero solo **2 conjuntos de puntos fijos**:

- Las del primer tipo son *el mismo* moduli (mismos 8 haces, mismas 4 completions).
- Las del segundo comparten solo **2** haces. Esa pareja sí discriminaría, pero
  la otra cámara es ambigua igual y sus completions se reparten entre tener y no
  tener esa arista, así que ambas opciones quedan abiertas.
- **Ninguna cámara está forzada**: no hay ancla desde donde transferir.

La razón estructural: la rotación de 180° del abanico (`g=(-1,0,0,-1)`,
permutación de rayos `(3,4,5,0,1,2)`) es un **isomorfismo entre los dos tipos de
cámara** — manda los 8 puntos fijos de `H=[1,3,3,2]` sobre los 8 de `H=[2,3,3,1]`.
Por eso comparten la misma ambigüedad.

## Lo que sí lo resuelve: automorfías de la superficie

Sea `g ∈ Aut(abanico) ⊂ GL_2(Z)`. La composición

    sigma = (twist por L) o g*

es un automorfismo de `M_H(c1,c2)` cuando `g*H` está en la misma cámara que `H`,
`g*c1 ≡ c1 (mod 2)` — de modo que `L := (c1 - g*c1)/2` es entero — y el twist
preserva `c2`, es decir `(g*c1)·L + L² = 0`.

`sigma` es equivariante respecto del automorfismo de `T` inducido por `g`, luego
manda órbitas 1-dimensionales en órbitas 1-dimensionales y puntos fijos en puntos
fijos. **El grafo GKM verdadero tiene que ser invariante** bajo la permutación de
vértices inducida; una completion que no lo sea queda descartada.

El twist no cambia `Δ` ni el patrón (solo `A`, que de todas formas está definido
módulo el twist por caracteres), así que la permutación de vértices es simplemente
la permutación de rayos actuando sobre el patrón.

**Resultado:** 6 simetrías utilizables, y

| completion | `K_M·C` | invariante |
|---|---|---|
| 1 | `{-2 ×10, -4, 0}` | no |
| **2** | **`{-2 ×12}`** | **sí** |
| 3 | `{-2 ×10, -4, 0}` | no |
| 4 | `{-2 ×10, -4, 0}` | no |

Decidido: `K_M·C = -2` en las 12 aristas, `-K_M` amplio, `M` es Fano.

**Trampa evitada:** exigir `g*c1 = c1` exactamente deja solo 2 simetrías y no
decide nada. Hay que permitir el twist y comparar `c1` **módulo 2**, porque
`M(c1) ≅ M(c1+2L)`. Las 12 automorfías del hexágono preservan `c2` tras el twist.

## Qué queda abierto

- ¿Existe un caso donde **ni** las cámaras **ni** las automorfías decidan? Sería
  un caso con poca simetría en el abanico y todas las cámaras ambiguas.
  `scan_gkm_unresolved.py` busca la primera mitad; falta añadirle el filtro de
  simetría para buscar la segunda.
- Otras fuentes de información, no exploradas: la conexión de Guillemin–Zara
  (condición de holonomía/flatness), y los grados de fibrados de línea
  equivariantes sobre las curvas invariantes, `deg(L|_C) = (l(p) - l(q))/chi`,
  que dan condiciones de integralidad y positividad si se conocen los pesos de
  `L` en los puntos fijos.

## Scripts

| archivo | qué hace |
|---|---|
| `gkm_failure_examples.py` | los 3 modos de fallo de GKM con datos explícitos |
| `scan_gkm_ambiguity.py` | busca cámaras con grafo no forzado |
| `gkm_chamber_transfer.py` | la proposición de transferencia entre cámaras |
| `scan_gkm_unresolved.py` | busca ambigüedades que sobreviven a todas las cámaras |
| `explore_unresolved_case.py` | este caso: dump, cámaras y simetría |

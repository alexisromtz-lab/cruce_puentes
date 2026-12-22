# visión_isomórfica_cruce.md

Freebuff — análisis de conexiones isomórficas entre las ramas del cruce
inter-bloque después del cierre del Grupo 1 en Z.

## 1. Estado base
- Grupo 1: cerrado en Z con H₂ (1×2, det=-2, def2=1, acoplamiento_Q=0) y con el
  invariante unificado verificado (ver `NOTA_SNF_CIERRE_GRUPO1.md`).
- Grupo 2: torsión profunda p² demostrada con ejemplo y contraejemplo.
- Grupo 3: caso p=2 (2p=p²) demostrado como identidad aritmética.
- Extensión Z[φ]: casos mínimos simétricos dan def2=0; abierto el caso con
  defecto no trivial.
- Condición N&S Grupo 1 (unificada): para dos bloques balanceados de rango
  completo en la unión, `def_p>0 ∧ acoplamiento_Q=0` equivale exactamente a
  que `p` divida al último factor invariante de Smith de `A∪B`, y en el caso
  cuadrado a que `p` divida al determinante; en 1×N equivale a
  `(L_A mod p) ∩ (L_B mod p) ≠ {0}`.

## 2. Conexiones isomórficas
### 2.1 Paridad y determinante como puente
El mecanismo del Grupo 1 (p=2 divide al det ⇒ colapso mod 2) es isomorfo al
del Grupo 2 (intersección mod p no trivial ⇒ salto p²). Ambos se reducen a
una condición sobre la intersección mod p de las imágenes. La diferencia es el
resultado: en Grupo 1 el salto es un déficit de rango en F2 (defecto de
acoplamiento), en Grupo 2 es un salto de torsión en la unión.

### 2.2 Forma normal de Smith como lenguaje unificado (verificado en Z)
Para bloques balanceados, `def_p = rank_Q_union − rank_Fp_union` se puede
reformular en términos de los factores invariantes de Smith de `A∪B`:
`def_p>0` ocurre cuando `p` divide al último factor invariante.
Esto ya se verificó en Z para H₂ (p=2, último factor -2) y para p=3
(último factor -3) con `smith_cierre_grupo1.py`; las tres equivalencias se
cumplen al mismo tiempo:
- `def_p>0`,
- `p` divide al último factor invariante,
- intersección mod p no trivial,
- `acoplamiento_Q = 0`.
Eso unifica Grupo 1 y Grupo 2 bajo el mismo invariante algebraico.

### 2.3 Idempotencia del colapso en p=2
Grupo 3 no es una rama aparte: es el límite donde la distinción entre
"intersección mod p" y "salto de torsión" se colapsa por 2p=p². Eso explica
por qué en p=2 el testigo mínimo H₂ tiene def2=1 sin crear p²: el salto de
torsión y el déficit de acoplamiento son indistinguibles.

### 2.4 Proyección hacia tres bloques
La condición N&S actual es para dos bloques. La proyección natural es a tres
bloques: el acoplamiento_Q=0 se mantiene cuando las imágenes son linealmente
independientes en Q, y el defecto crece si más de un bloque comparte la
intersección mod p. Eso amplía la familia sin salir de Z.

### 2.5 Familia M_d(p) (nueva extensión sellada)
Se añade la familia exacta `M_d(p)` (ver `familia_mdp.py`) que muestra cómo
la proyección hacia rangos mayores se cierra dentro de Z y sin salir de la
condición N&S:

- Construcción: d filas, d columnas (cuadrada).
    - Fila 1 = (1, ..., 1)
    - Fila i (2..d) = (1, ..., 1-p, ..., 1) con 1-p en la columna i.
- Propiedades (verificadas para p ∈ {2,3,5} y d ∈ {2,3,4}):
    - cada fila es balanceada: rank_Q = rank_Fp = 1;
    - acoplamiento_Q = 0;
    - def_p = d - 1 = acoplamiento_Fp - acoplamiento_Q;
    - SNF exacta = [1, p, ..., p] con (d-1) factores p, y det = ±p^(d-1).

- Lema de columna necesaria (ver NOTA_TRES_BLOQUES_1x2.md):
    - Para d bloques 1×d balanceados con acoplamiento_Q = 0 y def_p = d-1,
      se necesitan d columnas. La familia M_d(p) alcanza ese extremo con
exactamente d columnas, por lo tanto es el testigo limítrofe que muestra
      por qué el límite de columna es real y no se puede comprimir más.

- Caso 2×4 con dos bloques 2×2 (ver familia_mdp.py, sección
  `verificar_bloques_2x4`): se construye como dos copias de M_2(2) en
  columnas disjuntas, y la verificación explícita de la unión da
    - acoplamiento_Q_union = 0,
    - acoplamiento_Fp_union = 2,
    - def_p_union = 2,
  sin chocar contra el límite de rango porque los bloques son disjuntos
  en columnas. Esto complementa la búsqueda 2×4 previamente documentada
  (hubo_2x2_balanceados.py) y cierra la extensión como verificada.

- Conexión con la nota de tres bloques 1×2:
    - NOTA_TRES_BLOQUES_1x2.md muestra que tres bloques 1×2 no pueden dar
      def2 > 1 con acoplamiento_Q = 0 en dos columnas (límite de rango
      máximo = 2). Con la familia M_d(p) y el lema de columna, ahora se
      entiende que el obstáculo no es la cantidad de bloques sino la cantidad
      de columnas: se necesitan tantas columnas como bloques 1×d con
      def_p = d-1 y acoplamiento_Q = 0.

### 2.5b Familia M_d(p^k) (profundidad p^k, celda sobre def_p)

La familia `M_d(p^k)` (ver `familia_mdpk.py`) es el mismo esqueleto que
`M_d(p)`, pero con la entrada desplazada en profundidad `p^k` en lugar de
solo `p`.

- Construcción: igual que `M_d(p)` pero con `1-p^k` en la columna i de la
  fila i (para `i ≥ 2`).
- Propiedades verificadas para `p ∈ {2,3}`, `d ∈ {2,3,4}`, `k ∈ {1,2,3}`:
    - cada fila sigue balanceada: `rank_Q = rank_Fp = 1`;
    - `acoplamiento_Q = 0`;
    - `def_p = d - 1` NO cambia con `k` (proyección gruesa ciega a `k`);
    - SNF registra la profundidad exacta:
      `[1, p^k, ..., p^k]` con `d-1` factores `p^k`, y `det = ±p^(k(d-1))`.

- Lectura isomórfica:
    - `M_d(p)` y `M_d(p^k)` comparten el mismo punto grueso `def_p = d-1`
      y el mismo estado de balance; difieren solo en la profundidad p-ádica
      que registra SNF.
    - Esto convierte a `def_p` en un invariante de celda/fibra: una familia
      entera parametrizada por `k` vive en el mismo valor grueso.
    - El segundo invariante necesario para distinguir estratos es la
      profundidad en SNF (`k` aquí); esto conecta directamente con la
      segunda capa de ceguera ya señalada en `NOTA_TRES_BLOQUES_1x2.md`.
    - El puente con el bloque 1×2 es que `M_d(p) = M_d(p^1)` y que la
      familia `p^k` sigue siendo un caso mínimo dentro de la misma celda,
      no una nueva rama del invariante.

- Límite de la fibra (lo que la celda no ve):
    - La proyección `def_p` no distingue `p` de `p^k`, porque mod `p`
      una fila con `1-p^k` cae en el mismo subespacio que una fila con
      `1-p`.
    - La profundidad se lee solo con SNF; ver `NOTA_MDPK_PROFUNDIDAD.md`.

### 2.5c Doble columna acoplada (puente con Lw=n, límite de la fibra)

La variante de doble columna acoplada (ver `familia_mdpk.py`) pone `1-p` en
dos columnas distintas de una misma fila, en `d=3`, para reproducir la
bifurcación entre rango mod p y profundidad SNF que ya aparece en `Lw=n`
(Corte 13) y en los contraejemplos de `rama_cientifica`.

- Casos mínimos revisados:
    - `p=2, k1=1, k2=1`: filas `[[1,1,1],[1,-1,-1],[1,1,-1]]`;
      `def_2=2`, SNF `[1,2,2]`, `det=4`.
    - `p=2, k1=1, k2=2`: filas `[[1,1,1],[1,-1,-3],[1,1,-1]]`;
      `def_2=2`, SNF `[1,2,2]`, `det=4`.
    - `p=3, k1=1, k2=1`: filas `[[1,1,1],[1,-2,-2],[1,1,-2]]`;
      `def_3=2`, SNF `[1,3,3]`, `det=9`.
    - `p=3, k1=1, k2=2`: filas `[[1,1,1],[1,-2,-8],[1,1,-2]]`;
      `def_3=2`, SNF `[1,3,3]`, `det=9`.

- Qué se mantiene: `def_p = d-1`. La doble columna triangular no rompe la
  fibra gruesa en estos casos, porque el bloque desplazado se vuelve diagonal
  por una sola operación de columna.

- Qué salta en el límite: cuando el perfil deja de ser triangular, la SNF
  puede subir a `[1, p, p^2]` o a factores mezclados sin cambiar `def_p`.
  Eso confirma que `def_p` es el invariante de celda y la SNF es el
  invariante de profundidad; ver `NOTA_MDPK_PROFUNDIDAD.md`.

### 2.6 Proyección hacia rango mayor (2×4)
H₂ es 1×2. La familia de testigos de rango mayor (ej. 2×4 con dos bloques
2×2 de rango 2 y def2>0) requiere que cada bloque sea balanceado y que la
unión tenga unión de rango completo en Q y un déficit de rango en F2.

La búsqueda actual (`buscar_2x2_balanceados.py` y `smith_cierre_grupo1.py`,
espacio en `{-2,-1,0,1,2}` con rangos y balance requeridos) exploró 7056
pares 2×2 candidatos y no encontró ninguno con `acoplamiento_Q=0` y
`def2>0`. Eso delimita la búsqueda; no prueba que no exista ninguno.

Decisión adoptada: mantener H₂ como testigo mínimo verificado y registrar el
2×4 como extensión no minimal o como ejercicio abierto con la misma
condición unificada, sin forzar un valor esperado de `def2` que no se ha
verificado. Si se quiere afirmar un testigo 2×4 concreto, primero hay que
encontrarlo y sellarlo con la misma estructura.

(Nota: la sección 2×4 ahora tiene una verificación explícita de la unión de
dos bloques 2×2 en columnas disjuntas — ver `familia_mdp.py` — que sí
cumple acoplamiento_Q=0 y def2=2. Esto no invalida la búsqueda previa de
pares 2×2 individuales con esa propiedad, porque la búsqueda explora la
existencia de un bloque 2×2 que por sí solo tenga def2>0 y acoplamiento_Q=0;
el caso 2×4 usa dos bloques 2×2 disjuntos, cada uno con def2=1, cuya unión
da def2=2.)

### 2.7 Anillo de perfiles de Smith y cierre tensorial (nuevo camino)

Extensión posterior: el invariante `lambda(p)` se eleva a un polinomio
`Z_M(t) = sum_i t^{v_p(s_i)}` (perfil de valoraciones de la SNF). Ver
`NOTA_PERFIL_SMITH.md` y `perfil_smith_anillo.py`.

- Leyes exactas: `Z_{A+B} = Z_A + Z_B` (suma directa) y
  `Z_{A x B} = Z_A * Z_B` (producto tensorial de Kronecker).
- El perfil recupera `rank_Q = Z(1)`, `rank_Fp = Z(0)`,
  `lambda_j = colas de coeficientes`, `Delta_p = Z'(1) - (Z(1)-Z(0))`
  y `v_p(det) = Z'(1)`; en particular
  `def_p_via_rango = Z(1) - Z(0)`.
- Nueva familia tensorial `T_{d,e}(p) = M_d(p) x M_e(p)` con
  `Z = (1+(d-1)t)(1+(e-1)t)`,
  `SNF = [1, p^{d+e-2}, p^{2(d-1)(e-1)}]`,
  `lambda = (de-1, (d-1)(e-1))` y `Delta_p = (d-1)(e-1) > 0`:
  el tensor de dos familias p-planas crea `p^2` sin acoplamiento sobre Q.
- `M_d(p)^{tensor n}` da coeficientes `C(n,k)(d-1)^k` y
  `U_p x U_p` da `Z = (2+t+t^2)^2 = 4+4t+5t^2+2t^3+t^4`
  (`lambda = (12,8,3,1)`, `Delta = 12`, profundidad 4).
- Conexión nueva: para `p=2`, `M_2(2) = H_2` y sus potencias tensoriales
  son las matrices de Sylvester-Hadamard `H_{2^n}`;
  `Z = (1+t)^n`, SNF con `2^k` repetido `C(n,k)` y
  `Delta_2 = n 2^{n-1} - (2^n-1)`.

### 2.8 Proyección general del producto tensorial

Para un producto de `r` familias `M_{d_i}(p)`:

```
Z(t) = prod_i (1 + (d_i - 1) t)
```

y los coeficientes son las funciones simétricas elementales
`e_k(d_1-1, ..., d_r-1)`. La profundidad y `lambda` salen de las colas del
polinomio. La realizabilidad general en `Z` es trivial (`diag(p^k)`); la
pregunta útil se reformula al subsemianillo restringido: qué perfiles `Z`
son realizables con entradas en `{0,±1}` o `{+1,-1}`. Ver
`perfil_raices_realizabilidad.py` y `NOTA_PERFIL_SMITH.md` §6:

- micro-chequeo A/B: `SNF=[1,2] -> Z=(1,1)` y `Z(1)-Z(0)=1=lambda_1`; la
  cifra vieja `2` era `#(filas no nulas mod 2)-rank_F2`;
- detector de raíces: en el semianillo de generadores, `Z` tiene raíz no real
  `<=>` aparece algún `U_p` (falsador de "profundidad >=2 ==> raíz no real":
  `H_4` con `Z=(1+t)^2`);
- barrera determinantal: `|d_k| <= maxdet(k) <= k^{k/2}`; para `k=3`,
  `maxdet(3)=4`, luego `1+t+t^2` (valoraciones `0,1,2`) NO es realizable con
  entradas en `{0,±1}` (ni `{+1,-1}`) para ningún tamaño;
- conos exactos en `p=2`: `{+1,-1}` hasta n=4 y `{0,±1}` hasta n=3;
  `M_d(2)` vive en `{+1,-1}` para todo `d` (`(1,d-1)` realizables).

### 2.9 Familias, factorización y clasificación exacta por rango

Corte nuevo: `perfil_familias_invariantes.py` y `NOTA_PERFIL_FAMILIAS.md`.

- **Torre de rangos** `rho_k(M)=rank_{Z/p^k}(M)=sum_{j<k} c_j`: identidades
  `c_j=rho_{j+1}-rho_j`, `rho_1=Z(0)`, `rho_infty=Z(1)`,
  `Z'(1)=sum_{k>=1}(Z(1)-rho_k)`, `Delta_p=sum_{k>=2}(Z(1)-rho_k)`;
  submultiplicatividad `rho_k(A x B) <= rho_k(A) rho_k(B)` (estricta para
  `U_2 x U_2` en `k=2`: `8 < 9`); la derivada logarítmica media
  `mu=Z'(1)/Z(1)` es aditiva en tensor (`mu(L_m)=m/(1+m)`, `mu(Q)=3/4`).
- **Factorización única**: `L_m=1+mt` y `Q=2+t+t^2` (disc `-7`)
  irreducibles primitivos; firma `(multiconjunto de m, cuenta u de Q)`
  inyectiva en perfiles de grado <= 6 (94 casos); bajo tensor la firma es
  unión de multiconjuntos; `Z(0)=2^u`, `Z(1)=prod d_i * 4^u`,
  profundidad `= deg = #M + 2u`. Átomo acotado nuevo `A=2+t^2`
  (disc `-8`, raíces `±i sqrt2`), realizado por 3x3 ternario
  `SNF [1,1,4]`, fuera del monoide generador.
- **Barrera determinantal** `p^{v_1+...+v_k} <= maxdet(k)`: rango 2 da
  `(2,),(1,1)` en `p=2` y solo `(2,)` en `p>=3`; rango 3 ternario `p=2`
  da exactamente `(3,),(2,1),(1,2),(2,0,1)`; rango 3 con `p=3` da
  `(3,),(2,1)` y con `p>=5` solo `(3,)`.
- **Teorema de saturación (rango 4)**: si `M` ternaria tiene rango 4 y
  `sum v_i=4`, entonces `d_4=16`, todo 4-menor es `0` o `±16`, una
  submatriz es `H_4` y la reducción unimodular de bloques da
  `SNF=[1,2,2,4]` para todo tamaño. Quedan excluidos para todo tamaño
  `(3,0,0,0,1)`, `(2,0,2)` y `(2,1,0,1)`; son realizables exactamente 8
  perfiles con testigos 4x4: `(4,),(3,1),(3,0,1),(3,0,0,1),(2,2),(2,1,1),
  (1,3),(1,2,1)`.
- **Escalera de Hadamard y rigidez `{±1}`**: todo menor de orden 1 es
  impar, luego `v_1=0` y (barrera `k=2,3`) `v_2=v_3=1`. Con
  `L_k=floor((k/2) log_2 k)` (`0,1,2,4,5,7` para `k=1..6`), los perfiles
  posibles por rango son únicamente: r1 `(1,)`; r2 `(1,1)`; r3 `(1,2)`;
  r4 `(1,3),(1,2,1)`; r5 `(1,4),(1,3,1)`; r6 `(1,5),(1,4,1),(1,4,0,1),
  (1,3,2)`. Todos con testigos `±1` explícitos.

### 2.10 Espectro determinantal y cierre por primo

Corte nuevo: `perfil_espectro_primos.py` y `NOTA_PERFIL_ESPECTRO.md`.

- **Espectro exacto de `|det|` ternario**: `k=1..4` da
  `{0,1}`, `{0,1,2}`, `{0..4}` y
  `{0,1,2,3,4,5,6,7,8,9,10,12,16}`. Para `k=4` se usa la reducción exacta
  por 40 clases de filas (`C(43,4)=123410` multiconjuntos). **Hueco
  espectral**: `11, 13, 14, 15` no son determinantes 4x4 ternarios.
- **Escalera de valoraciones**: `k=2`: `v_2<=1`; `k=3`: `v_2<=2, v_3<=1`;
  `k=4`: `v_2<=4, v_3<=2, v_5<=1, v_7<=1`. Primos de torsión por rango:
  `r2 {2}`, `r3 {2,3}`, `r4 {2,3,5,7}`.
- **Cierre rango 4 por primo**: `p=2` 8 perfiles; `p=3`
  `(4,),(3,1),(3,0,1),(2,2)`; `p=5,7` `(4,),(3,1)`; `p=11,13` solo `(4,)`
  (la barrera de tamaño permite `(3,1)`, pero el espectro prohíbe un
  4-menor divisible por `11` o `13`: **barrera espectral**); `p>=17`
  solo `(4,)` porque `maxdet(4)=16<p`.
- **Cuadro unificado rango `<=4` para todo primo** y saturación de
  `maxdet`: unicidad en `k=2` y `k=4`; en `k=3`, `|det|=4` tiene dos
  perfiles (`M_3(2)` con `[1,2,2]` y `T_3` con `[1,1,4]`).

### 2.11 Testigos ternarios en rango 5 y frontera de primos

Corte nuevo: `perfil_testigos_rango5.py` y `NOTA_TESTIGOS_RANGO5.md`.

- **Espectro exacto `{+1,-1}` de orden 5** (normalizando fila 1 y columna 1
a `+1`, `2^16` matrices): `|det|` solo toma `{0,16,32,48}`, con
  multiplicidades `(42976, 20040, 2400, 120)`. Todo `±1` de orden 5 tiene
  `16 | det`; cada `|det|` tiene una única SNF. Por tanto `11` y `13` no
  aparecen en `±1` de orden 5.
- **Testigos ternarios `5x5`** para `p = 11, 13` (y también `17, 19, 23`):
  `SNF = [1,1,1,1,p]`, `Z_p = (4,1) = 4 + t`, `Delta_p = 0`. Esto cierra la
  predicción `H3`: el rango mínimo donde aparecen `11` y `13` es `5`.
- **Cotas en rango 5**: Hadamard da `|det| <= 55`; la cota de paridad da
  `|det| impar <= 35`; por tanto ningún primo `p >= 37` divide un
determinante ternario `5x5` no nulo. Los únicos primos `> 23` posibles son
  `29` y `31` (sin testigo; abiertos).
- **Barrera con `maxdet(1..4)=(1,2,4,16)` y `maxdet(5)<=55`**: para
  `p in {11,13,17,19,23}` los perfiles realizables en rango 5 son
  exactamente `(5,)` y `(4,1)`; para `p >= 37` solo `(5,)`.

### 2.12 Hadamard 16: `Z` separa clases con igual determinante máximo

Corte nuevo: `perfil_hadamard16.py` y `NOTA_HADAMARD16.md`.

- `H_8` de Sylvester: `SNF=[1,2^3,4^3,8]`, `Z_2=(1,3,3,1)`, `|det|=2^12`,
  `Delta_2=5`.
- `H_16` de Sylvester: `SNF=[1,2^4,4^6,8^4,16]`, `Z_2=(1,4,6,4,1)=(1+t)^4`,
  `rho_1..rho_5=[1,5,11,15,16]`, `|det|=2^32`, `Delta_2=17`.
- `H_16` de Williamson (`P,P,P,Q`, núcleos circulantes simétricos `4x4`):
  `SNF=[1,2^6,4^2,8^6,16]`, `Z_2=(1,6,2,6,1)`, `rho_1..rho_5=[1,7,9,15,16]`,
  `|det|=2^32`, `Delta_2=17`. La SNF es invariante por permutaciones y
  cambios de signo de fila/columna, luego ambas matrices son inequivalentes.
- **Qué separa**: mismo tamaño, mismo `|det|`, mismo rango, mismo `Z(0)=1`,
  mismo `Z'(1)=32` y mismo `Delta_2=17`; lo que las separa es el perfil
  completo `Z_2` (`c_1, c_2`). Para toda matriz `±1`, `Z(0)=rank_F2=1`: el
  `2`-rango trivial no distingue clases de Hadamard.
- Las 16 elecciones `P/Q` del constructor de Williamson `n=4` dan
  exactamente 8 matrices con `(1,4,6,4,1)` y 8 con `(1,6,2,6,1)`. El resto
  de clases de orden 16 queda abierto.

### 2.13 Laplacianos: grupo crítico y perfil de Smith

Corte nuevo: `perfil_laplacianos_piloto.py` y `NOTA_LAPLACIANOS_PILOTO.md`.

- Para `L_red` de un grafo conexo, `det(L_red) = tau(G)` (árbol-matriz), el
  grupo crítico `K(G)=Z^{n-1}/L_red Z^{n-1}` tiene los factores invariantes
  de `L_red`, y `Z_p(t)` codifica su `p`-Sylow con `Z_p'(1)=v_p(tau)`.
- Barrido exacto etiquetado: `n=5` da 728 grafos conexos y 16 valores de
  `tau`, todos con SNF única para cada `tau`; `n=6` da 26704 grafos y 65
  valores de `tau`, y exactamente `tau in {12,16,32,48,64}` tienen más de
  una SNF.
- Par limpio con `tau=12`: `G1=C_3 v C_4` (`SNF=[1,1,1,1,12]`, `K=Z/12`,
  `Z_2=(4,0,1)`, `Delta_2=1`) frente a `G2=K_{2,3}+hoja`
  (`SNF=[1,1,1,2,6]`, `K=Z/2 x Z/6`, `Z_2=(3,2)`, `Delta_2=0`). Ambos
  tienen `Z_3=(4,1)`; `Z_2` los separa y `Z_p'(1)=v_p(12)` verifica
  árbol-matriz.
- **Leyes de anillo en grafos**: la `1`-suma suma grupos críticos, luego
  `Z_p(G1)=Z_p(C_3)+Z_p(C_4)`; la hoja agrega un factor invariante `1`
  trivial, luego `Z_p(K_{2,3}) + (1,) = Z_p(G2)`.

### 2.14 Espectro exacto ternario 5x5 y cierre de la frontera de primos

Corte nuevo: `perfil_espectro_rango5.py` y `NOTA_ESPECTRO_RANGO5.md`.

- **Reducción exacta `4x5`**: con `121` filas canónicas y la fila de peso
  máximo normalizada a `R_w=(1^w,0^{5-w})`, se recorren `551971` matrices
  `4x5` que dan exactamente `231` multiconjuntos de `|menores maximales|`.
  Por Laplace y fila superior libre, la unión de sus sumas con coeficientes
  en `{-1,0,1}` es el espectro exacto `5x5`.
- **Espectro exacto**: `{0,...,28, 30, 32, 36, 40, 48}` (`34` valores con
  testigo `5x5`). En particular `maxdet(5)=48` (mejora Hadamard `<=55`) y
  `max |det| impar =27` (afila la cota de paridad `<=35`).
- **Cierre de primos**: los primos divisores de determinantes `5x5` no
  nulos son exactamente `{2,3,5,7,11,13,17,19,23}`; `29` y `31` quedan
  cerrados (ningún det `<=48` es múltiplo suyo). Escalera de valoraciones:
  `2:5 (32)`, `3:3 (27)`, `5:2 (25)`, `7,11,13,17,19,23:1`.
- **Clasificación rango 5 para `p>=11`** con `maxdet(5)=48`:
  `p in {11,13,17,19,23}` -> `(5,)` y `(4,1)`; `p in {29,31,37,41,43,47}`
  -> solo `(5,)` (la barrera permite `(4,1)`, el espectro lo prohíbe);
  `p>=53` -> solo `(5,)`.

### 2.15 Torsión en homología y perfil de Smith `Z_p`

Corte nuevo: `perfil_homologia_torsion.py` y `NOTA_HOMOLOGIA_TORSION.md`.

- **Traducción topológica**: para un complejo de cadenas
  `C_2 --d2--> C_1 --d1--> C_0`, la torsión de `H_1` es la de
  `coker(d2)=Z^{|E|}/im(d2)` y se lee en los factores `>1` de la SNF de
  `d2`. Con `Z_p(t)` sobre los factores no nulos:
  `Z_p(0)=rank_Fp(d2)`, `Z_p(1)=rank_Q(d2)`, `Z_p'(1)=sum v_p(s_i)` y
  `Delta_p = sum_{p|s_i}(v_p(s_i)-1)`.
- **Toro** `(7,21,14)`: Betti `Q=(1,2,1)`, SNF(`d2`)=`[1^13]`, sin torsión,
  `Z_p=(13,)` para todo `p`.
- **`RP^2`** `(6,15,10)`: Betti `Q=(1,0,0)`, torsión `H_1=Z/2`,
  SNF(`d2`)=`[1^9,2]`, `Z_2=(9,1)`, `Z_2'(1)=1`, `Delta_2=0`; para `p`
  impar `Z_p=(10,)` (la torsión 2 no se ve).
- **Botella de Klein** `(9,27,18)`: Betti `Q=(1,1,0)`, torsión `H_1=Z/2`,
  SNF(`d2`)=`[1^17,2]`, `Z_2=(17,1)`, `Delta_2=0`; a igual `χ=0`, el toro
  se separa por `β2` (orientable) y no por `Z`.
- **Moore/cuñas** (`d2=diag(p^{k_i})`): `Z/p`: `Z_p=(0,1)`, `Δ=0`;
  `Z/p^2`: `(0,0,1)`, `Δ=1`; `Z/p x Z/p`: `(0,2)`, `Δ=0`; así `Δ_p`
  detecta profundidad `p^2` invisible a Betti y al orden `p^2`.
- **Puente**: el mismo `Z_p` lee torsión de borde, grupo crítico de
  laplacianas y perfiles del corpus: es un invariante común de matrices
  que presentan grupos abelianos finitos.

### 2.16 Decisión del invariante canónico y cierre de rango 5

Corte nuevo: `perfil_defp_decision.py` y `NOTA_DEFP_DECISION_RANGO5.md`.

- **Teorema de corrección filas-vs-rango**: para toda matriz entera `M`
  y primo `p`,
  `def_p^{rango}(M) = def_p^{filas}(M) + #{filas no nulas sobre Q y nulas mod p}`,
  con `def_p^{rango}=rank_Q-rank_Fp` y
  `def_p^{filas}=acop_Fp-acop_Q`. La lectura por columnas no era el punto:
  `rank` es invariante por transpuesta; la diferencia real son las filas que
  se anulan mod `p`. Verificado en 422 casos (A,B,C, `M_d(p)`, `M_d(p^k)`,
  `B1,B2,U_p`, testigos 5x5 y aleatorias deterministas).
- **Decisión**: el invariante canónico es
  `def_p = def_p^{rango} = rank_Q-rank_Fp = Z(1)-Z(0) = lambda_1(p)`.
  La fórmula operativa por filas se conserva con la corrección exacta.
  Esto cierra la discrepancia de `hipotesis_gemini.py`.
- **Clasificación exacta rango 5 ternario** para `p=2,3,5,7` vía barrera
  determinantal (`maxdet=(1,2,4,16,48)`), testigos 5x5 y escaneo exacto
  por la reducción `4x5` (`551971` matrices, `231` multiconjuntos):
    - `p=2`: 17 realizables de 18 candidatos; excluido `(4,0,0,0,0,1)`.
      Todo det `32` 5x5 ternario (`9600` soluciones reducidas) tiene
      `rank_F2<=3`; los 5 perfiles son `(1,3,1),(2,1,2),(2,2,0,1),
      (3,0,1,1),(3,1,0,0,1)`. Es una obstrucción de paridad: un 4-menor
      impar no puede convivir con `|det|=32` en rango 5.
    - `p=3`: 5 realizables de 7 candidatos; excluidos `(3,1,1)` y `(2,3)`.
      Todo det `27` (`448` soluciones reducidas) tiene SNF `[1,1,1,1,27]`,
      perfil `(4,0,0,1)`.
    - `p=5`: 4 realizables de 4; det `25` (`2928` soluciones) da exactamente
      `(3,2)` (`SNF [1,1,1,5,5]`) y `(4,0,1)` (`SNF [1,1,1,1,25]`).
    - `p=7`: 2 realizables de 2 (`(5,)`, `(4,1)`).

### 2.17 Perfil de Smith de la rigidez de los 4-politopos racionales

Corte nuevo: `perfil_rigidez_politopos.py` y `NOTA_PERFIL_RIGIDEZ.md`.

- **Objeto:** matriz de rigidez entera `R` (`E x 4V`) de los cuatro
  esqueletos regulares racionales (5, 16, 8 y 24 celdas) y su cokernel
  `coker(R) = Z^E / im(R) = Z^s ⊕ T`, con `s = E - rank` autotensiones y
  `T` la torsión finita de los factores invariantes `d_i > 1`.
- **SNF exacta y perfil `Z_2`:**
  - 5-celda: `SNF = 1^10`, `Z_2 = (10,)`, `T` trivial, `def_2 = 0`,
    `Z'(1) = 0`, `Delta_2 = 0`;
  - 16-celda: `SNF = 1^18, 2^3, 4`, `Z_2 = (18, 3, 1)`,
    `T = (Z/2)^3 ⊕ Z/4`, `def_2 = 4`, `Z'(1) = 5`, `Delta_2 = 1`;
  - 8-celda: `SNF = 2^32`, `Z_2 = (0, 32)`, `T = (Z/2)^32`,
    `def_2 = 32`, `Z'(1) = 32`, `Delta_2 = 0`;
  - 24-celda: `SNF = 1^23, 2^51, 4^10, 8^2`, `Z_2 = (23, 51, 10, 2)`,
    `T = (Z/2)^51 ⊕ (Z/4)^10 ⊕ (Z/8)^2`, `def_2 = 63`, `Z'(1) = 77`,
    `Delta_2 = 14`.
- **Toda la torsión es 2-primaria:** los factores invariantes son potencias
  de 2 en los cuatro; `Z_p = (rank,)` para todo primo impar (`3,5,7,11,13`
  comprobados). La 8-celda tiene `rank_F2 = 0` (entradas pares) y la
  5-celda no tiene torsión: los dos extremos del eje 2-ádico.
- **Torre `rho_k` independiente:** `rank_{Z/2^k}(R)` recalculado por
  eliminación local coincide con `sum_{j<k} c_j` en los cuatro casos
  (`16`: `18,21,22`; `8`: `0,32`; `24`: `23,74,84,86`).
- **Cruce con el corpus:** reproduce los rangos `(10, 22, 32, 86)`,
  autotensiones `(0, 2, 0, 10)`, `dof` interno `(0, 0, 22, 0)`, índices
  `(0, 2, -22, 10)` de H_SINT_75 y la ley `index = s - dof`, `s * dof = 0`
  de H_SINT_79; añade la SNF y la torsión del cokernel. `R * T^T = 0`
  con `T` de rango 10 (4 traslaciones + 6 rotaciones) en los cuatro.
- **Límite abierto:** el par áureo 600/120 vive en `Z[phi]`; su SNF
  requiere el anillo euclídeo `Z[phi]` o perfiles por ideales primos.

### 2.18 Truncación 4D: filas primitivas y par áureo en `Z[phi]`

Corte nuevo: `perfil_truncacion_4d.py` y `NOTA_TRUNCACION_4D.md`.

- **Truncación racional:** cortar un vértice `v` con figura de vértice
  `VF` (`k` vecinos) da `V' = V - 1 + k`, `E' = E + |E(VF)|`. La matriz de
  rigidez con **filas primitivas** (dirección de cada arista dividida por
  su `gcd`) tiene SNF invariante en los cinco cortes
  `t = 1/2, 1/3, 2/5, 3/7, 4/9`:
  - 5-celda: `1^16`, `Z_2 = (16,)`, `(V',E',rank,s,dof,idx) =
    (8,16,16,0,6,-6)`;
  - 16-celda: `1^30, 2^4, 4^2`, `Z_2 = (30,4,2)`,
    `(13,36,36,0,6,-6)`;
  - 8-celda: `1^38`, `Z_2 = (38,)`, `(19,38,38,0,28,-28)`;
  - 24-celda: `1^73, 2^17, 4^10, 8^2`, `Z_2 = (73,17,10,2)`,
    `(31,108,102,6,12,-6)`.
  Bases primitivas: `1^10`, `1^18,2^3,4`, `1^32`, `1^54,2^20,4^10,8^2`.
  La profundidad 2-ádica máxima se conserva (`0, 2, 0, 3`) y toda la
  torsión es 2-primaria.
- **No invarianza sin primitivar:** con las coordenadas enteras escaladas
  por el denominador, la SNF cambia con el corte: 5-celda
  `{1:10, 2:6}`, `{1:10, 3:2, 6:4}`, `{1:10, 10:2, 30:4}`; 24-celda
  `Z_2 = (8,34,48,10,2)`, `(22,68,10,2)`, `(30,48,22,2)`. El rango sí es
  invariante (`16` y `102`).
- **Par áureo en `Z[phi]`:** 600-celda (`V=120, E=720`, rango mod 11
  `470`) y 120-celda dual (`V=600, E=1200`, rango `1200`). Truncadas en
  los cinco cortes: 600 (`k=12`, `|E(VF)|=30`) da
  `V'=131, E'=750, rank=508, s=242, dof=6, idx=236`; 120 (`k=4`,
  `|E(VF)|=6`) da `V'=603, E'=1206, rank=1206, s=0, dof=1196, idx=-1196`.
  Confirma la predicción abierta de H_SINT_80 (`508, 242, 6`) y su ley
  `rango'=rango-4+k+|E(VF)|`, `s'=max(0,s-k+4)`,
  `dof'=dof+3k-|E(VF)|`, `indice'=indice+|E(VF)|-4k+4`; se cumple
  `index = s - dof`, pero `s*dof = 0` no se conserva en los truncados.
- **Barrido de primos:** `phi -> r` con `r^2 = r + 1 mod p`: para `p = 5`
  (ramificado, `r = 3`) bajan 600 base (`470 -> 469`) y truncada
  (`508 -> 506`); 120 y su truncada se mantienen (`1200`, `1206`). Para
  `p = 11,19,29,31,41,59,61,71,79,89` (partidos) todo queda
  `470, 508, 1200, 1206`. El descenso 5-ádico se lee en el corte genérico
  `t = 1/2`; en `t = 4/9 = 1 mod 5` la truncada 600 degenera (rango mod 5
  `494`).
- **Abierto:** SNF completa sobre `Z[phi]` (o por `(phi-3)` para `p=5`),
  rango sobre `F_4` para la parte 2-ádica, e interpretación de la caída
  5-ádica.

## 3. Decisión recomendada
- Mantener el cierre en Z con H₂ como base verificable.
- Priorizar el refinamiento de la forma normal de Smith como invariante unificado
  antes de salir a Z[φ] o a tres bloques.
- Explorar tres bloques solo como ampliación de la familia, no como escape del
  Grupo 1, y documentar los resultados con la misma estructura de sellos.
- Usar la proyección de tres bloques para revisar las ramas originales
  (rama_cientifica, costura_dag, H_REDUNDANCIA_PEELER) con el invariante
  unificado, sin trasladar el problema a Z[φ].
- Explorar el cierre tensorial y el perfil de Smith `Z_M(t)` como lenguaje
  de familias (ver `NOTA_PERFIL_SMITH.md`); la conexión `H_{2^n}` de
  Sylvester-Hadamard es el puente nuevo con la rama de Hadamard del corpus.
- Usar `def_p^{rango}=rank_Q-rank_Fp=Z(1)-Z(0)` como invariante canónico y
  conservar la fórmula por filas con la corrección exacta de
  `NOTA_DEFP_DECISION_RANGO5.md`.
- Elevar la SNF primitiva de la rigidez a `Z[phi]`: el perfil de los
  truncados racionales ya es invariante del corte y el par áureo 600/120
  confirma la ley de truncación de H_SINT_80; el siguiente paso exacto es
  la SNF sobre `Z[phi]` y el rango sobre `F_4`.

# planteamiento_tercera_linea.md

Estado actual del corte:

- `familia_mdp.py`: acoplamientos corregidos y verificados por
  `cierre_bug_acople.py` (A, B, C) y por `verificar` en `M_d(p)`.
- `regression_corte14.py`: pasa; la rutina SNF local devuelve
  `[1, 1, 76]` para el contraejemplo de Corte 14.
- `filtracion_up.py`: verifica `U_p` para `p ∈ {2, 3, 5, 7}`
  con `SNF = [1, 1, p, p^2]`, `det = ±p^3`, `acop_Q = acop_Fp = 0`,
  `def_p_vigente = 0`, `def_p_via_rango = 2`, `λ = (2, 1)`, `Δ_p = 1`.
  Los bloques `B1`, `B2` dan `def_p_vigente = 0`, `def_p_via_rango = 1`,
  `SNF = [1, p]`, `λ = (1, 0)`.
- `NOTA_MDPK_PROFUNDIDAD.md` actualizada con el bug, la filtración
  `λ(p)` y la familia puente.
- `SHA256SUMS.txt` regenerado y verificado.

Qué está sellado:
- La corrección del bug de acoplamiento.
- La subida del escalar `def_p` a `λ(p)` y `Δ_p`.
- El fenómeno de salto puro `λ_2: 0+0 → 1` en `U_p` sin acoplamiento
  en Q ni en Fp (cuando se lee por columnas / por rango).

Qué queda:
- La fórmula operativa vigente usa acoplamiento por FILAS.
  Para bloques con columnas disjuntas, `def_p_vigente(B1) = def_p_vigente(B2) = 0`,
  por lo que la descomposición `def_p(U_p) = def_p(B1) + def_p(B2) + (acop_Fp - acop_Q)`
  no cierra con la ruta vigente (da 0, no 2).
  La descomposición sí cierra con la lectura por rango/columnas:
  `def_p_via_rango(B1) = 1`, `def_p_via_rango(B2) = 1`,
  `def_p_via_rango(U_p) = 2`.
- Esa discrepancia es una precisión de la fórmula, no un bug nuevo; está
  documentada en `hipotesis_gemini.py`, `filtracion_up.py` y
  `NOTA_MDPK_PROFUNDIDAD.md`.

Decisión tomada: no se reescribe la fórmula operativa ahora; se deja como
lectura por filas (vigente) y se registra la lectura por rango como la que
sirve de puente para el teorema en `d = 4`.

Corte abierto (nuevo camino): anillo de perfiles de Smith
- `perfil_smith_anillo.py` y `NOTA_PERFIL_SMITH.md`: se define
  `Z_M(t) = sum_i t^{v_p(s_i)}`; verifica `Z_{A+B}=Z_A+Z_B`,
  `Z_{A x B}=Z_A*Z_B`, `Z(0)=rank_Fp`, `Z(1)=rank_Q`,
  `lambda_j = colas`, `Delta_p = Z'(1) - (Z(1)-Z(0))` y
  `v_p(det)=Z'(1)`.
- Familia tensorial `T_{d,e}(p)=M_d(p) x M_e(p)`:
  `SNF = [1, p^{d+e-2}, p^{2(d-1)(e-1)}]`,
  `lambda = (de-1, (d-1)(e-1))`, `Delta_p = (d-1)(e-1)`;
  verificado para `p in {2,3,5}`, `d,e in {2,3,4}`.
- Potencias tensoriales `M_d(p)^{tensor n}`: coeficientes
  `C(n,k)(d-1)^k`; `U_p x U_p` da `Z=(2+t+t^2)^2`, `lambda=(12,8,3,1)`,
  `Delta=12`, profundidad 4.
- Conexión Sylvester-Hadamard: `M_2(2)=H_2`; `H_{2^n}` tiene
  `Z=(1+t)^n` y `SNF` con `2^k` repetido `C(n,k)`; verificado `n<=4`.
- `SHA256SUMS.txt` regenerado y verificado (55 archivos).

Nota de cierre (revisión de `def_p_via_rango`):
- La definición anterior devolvía `#{filas no nulas mod p} - rank_Fp`,
  que es `acop_Fp_via_rango`, no `rank_Q - rank_Fp`. En A y B (`p=2`)
  daba `2` (3 filas no nulas mod 2, `rank_Fp=1`) aunque `SNF=[1,2]` y
  `rank_Q - rank_Fp = 1`.
- Corregida a `def_p_via_rango = rank_Q - rank_Fp = λ_1(p)`.
  Verificado: A, B y C dan `1`; `B1`, `B2` dan `1`; `U_p` da `2`,
  igual a `λ_1` y al conteo de factores divisibles por `p` en la SNF.
- `filtracion_up.py`, `cierre_bug_acople.py`, `hipotesis_gemini.py` y
  `regression_corte14.py` pasan.

Corte nuevo: micro-chequeos y realizabilidad acotada
- `perfil_raices_realizabilidad.py` (Python puro, ~1 s) cierra:
  - Micro-chequeo A/B: `SNF=[1,2]`, `Z=(1,1)`, `Z(1)-Z(0)=1=lambda_1`;
    la cifra vieja `2` era `#(filas no nulas mod 2)-rank_F2`.
  - Leyes de `Delta_p`: aditiva en directa; en tensor
    `Delta(A x B)=Delta_A Z_B(1)+Z_A(1)Delta_B+lambda1(A)lambda1(B)`.
  - Perfil traducido `E_M(x)=Z_M(1+x)`, mismo homomorfismo, `E(0)=rank_Q`,
    `E'(0)=Z'(1)`.
  - Detector de raíces exacto (Sturm sobre Q): en productos de generadores,
    raíz no real `<=>` factor `U_p`; falsador `H_4` (`Z=(1+t)^2`, profundidad
    2, raíces reales) refuta "profundidad >=2 ==> raíz no real".
  - Realizabilidad p=2 con entradas acotadas: barrido `{+1,-1}` n<=4 y
    `{0,±1}` n<=3; cono exacto; barrera determinantal
    `2^{v_1+...+v_k} <= maxdet(k)`; con `maxdet(3)=4` prueba que
    `1+t+t^2=(1,1,1)` NO es realizable con entradas `{0,±1}` ni `{+1,-1}`
    (ningún tamaño); `(2,0,1)=2+t^2` sí (testigo 3x3 `{0,±1}`).
  - Cierre de semianillo acotado: directa y Kronecker preservan `{0,±1}`.
- `NOTA_PERFIL_SMITH.md` actualizada (§2 perfil traducido/Delta, §6
  micro-chequeos, detector, cono acotado y pregunta abierta reformulada).
- `visión_isomórfica_cruce.md` §2.8 actualizada con la pregunta reformulada y
  los resultados nuevos.
- `SHA256SUMS.txt` regenerado y verificado (56 archivos).

Corte nuevo: invariantes que se forman en familias
- `perfil_familias_invariantes.py` y `NOTA_PERFIL_FAMILIAS.md`:
  - Torre `rho_k = rank_{Z/p^k} = sum_{j<k} c_j`, identidades
    `rho_1=Z(0)`, `rho_infty=Z(1)`, `Z'(1)=sum_{k>=1}(Z(1)-rho_k)`,
    `Delta_p=sum_{k>=2}(Z(1)-rho_k)`; submultiplicatividad
    `rho_k(A x B) <= rho_k(A)rho_k(B)` (estricta `8<9` en `U_2 x U_2`,
    `k=2`); `mu=Z'(1)/Z(1)` aditiva en tensor (`mu(L_m)=m/(1+m)`,
    `mu(Q)=3/4`).
  - Factorización única de `L_m=1+mt` y `Q=2+t+t^2` (disc `-7`) en `Z[t]`:
    firma `(multiconjunto de m, u)` inyectiva en grado <=6 (94 perfiles);
    tensor = unión de firmas; `Z(0)=2^u`, `Z(1)=prod d_i 4^u`,
    profundidad `= deg = #M+2u`; átomo acotado `A=2+t^2` (disc `-8`,
    `SNF [1,1,4]` con 3x3 ternario) fuera del monoide.
  - Clasificación exacta por rango con barrera determinantal y
    `maxdet=(1,2,4,16)`: rango 2 (`p=2`: `(2,),(1,1)`; `p>=3`: `(2,)`),
    rango 3 `p=2` (`(3,),(2,1),(1,2),(2,0,1)`), rango 3 `p=3`
    (`(3,),(2,1)`), `p>=5` solo `(3,)`.
  - Teorema de saturación rango 4: `sum v_i=4` => `SNF=[1,2,2,4]` para
    todo tamaño; excluye `(3,0,0,0,1)`, `(2,0,2)`, `(2,1,0,1)`; realizables
    exactamente 8 perfiles con testigos 4x4.
  - Escalera de Hadamard y rigidez `{±1}`: `L_k=floor((k/2)log_2 k)`
    (`0,1,2,4,5,7`); perfiles posibles r<=6 exactamente los 11 listados y
    todos realizados con testigos `±1`.
- `visión_isomórfica_cruce.md` §2.9 añadida; `NOTA_PERFIL_SMITH.md` §6.4 y
  §7 actualizadas; `SHA256SUMS.txt` regenerado y verificado (58 archivos).

Corte nuevo: espectro determinantal y cierre por primo
- `perfil_espectro_primos.py` y `NOTA_PERFIL_ESPECTRO.md`:
  - Espectro exacto de `|det|` ternario para `k=1..4`:
    `{0,1}`, `{0,1,2}`, `{0..4}`,
    `{0,1,2,3,4,5,6,7,8,9,10,12,16}` (reducción exacta por 40 clases de
    filas para `k=4`, 123410 multiconjuntos). Hueco espectral:
    `11,13,14,15` no son determinantes 4x4 ternarios.
  - Escalera de valoraciones: `k=4` máximos `v_2=4, v_3=2, v_5=1, v_7=1`;
    primos de torsión por rango `{2}`, `{2,3}`, `{2,3,5,7}`.
  - Clasificación completa rango 4 para todo primo `p`: `p=2` 8 perfiles;
    `p=3` `(4,),(3,1),(3,0,1),(2,2)`; `p=5,7` `(4,),(3,1)`;
    `p=11,13` solo `(4,)` (barrera espectral, porque el espectro no tiene
    múltiplos de 11 ni 13); `p>=17` solo `(4,)`.
  - Cuadro unificado rango <=4 para todo primo y nota de saturación:
    `maxdet` único en `k=2,4`; dos perfiles en `k=3` (`[1,2,2]` y `[1,1,4]`).
  - `visión_isomórfica_cruce.md` §2.10 añadida; `NOTA_PERFIL_SMITH.md` §6.4
    y §7 actualizadas; `SHA256SUMS.txt` regenerado y verificado (60 archivos).

Corte nuevo: testigos ternarios en rango 5 y frontera de primos
- `perfil_testigos_rango5.py` y `NOTA_TESTIGOS_RANGO5.md`:
  - Espectro exacto `{+1,-1}` n=5 (normalización fila/columna 1 = +1,
    `2^16` matrices): `|det| in {0,16,32,48}` con multiplicidades
    `(42976,20040,2400,120)`; `16 | det`; SNF única por `|det|`; no hay
    `11,13` en `±1` de orden 5.
  - Testigos ternarios `5x5` para `p=11,13` (y `17,19,23`):
    `SNF=[1,1,1,1,p]`, `Z_p=(4,1)=4+t`, `Delta_p=0`; cierra `H3 11,13 -> 5`.
  - Cotas rango 5: Hadamard `|det|<=55`, paridad `|det| impar <=35`; ningún
    primo `p>=37` aparece; únicos primos `>23` posibles `29,31` (abiertos).
  - Barrera con `maxdet(1..4)=(1,2,4,16)`, `maxdet(5)<=55`: para
    `p in {11,13,17,19,23}` realizables exactamente `(5,)` y `(4,1)`;
    para `p>=37` solo `(5,)`.
- `visión_isomórfica_cruce.md` §2.11 añadida.

Corte nuevo: Hadamard 16 y separación por `Z`
- `perfil_hadamard16.py` y `NOTA_HADAMARD16.md`:
  - `H_8` Sylvester: `SNF=[1,2^3,4^3,8]`, `Z_2=(1,3,3,1)`, `Delta_2=5`.
  - `H_16` Sylvester: `SNF=[1,2^4,4^6,8^4,16]`, `Z_2=(1,4,6,4,1)`,
    `rho_1..rho_5=[1,5,11,15,16]`, `|det|=2^32`, `Delta_2=17`.
  - `H_16` Williamson `P,P,P,Q`: `SNF=[1,2^6,4^2,8^6,16]`,
    `Z_2=(1,6,2,6,1)`, `rho_1..rho_5=[1,7,9,15,16]`, `|det|=2^32`,
    `Delta_2=17`; SNF invariante por permutaciones/signos -> clases
    inequivalentes.
  - Mismo tamaño, `|det|`, rango, `Z(0)=1`, `Z'(1)=32` y `Delta_2=17`;
    separa el perfil completo `Z_2` (`c_1,c_2`), no el `2`-rango trivial.
  - Constructor Williamson `n=4` (16 elecciones `P/Q`): 8 con
    `(1,4,6,4,1)` y 8 con `(1,6,2,6,1)`.
- `visión_isomórfica_cruce.md` §2.12 añadida.

Corte nuevo: piloto de laplacianos y grupo crítico
- `perfil_laplacianos_piloto.py` y `NOTA_LAPLACIANOS_PILOTO.md`:
  - Traducción: `det(L_red)=tau(G)` (árbol-matriz), grupo crítico
    `K(G)=Z^{n-1}/L_red Z^{n-1}`, `Z_p` codifica el `p`-Sylow y
    `Z_p'(1)=v_p(tau)`.
  - Barrido etiquetado exacto: `n=5` 728 conexos, 16 valores de `tau`,
    SNF única por `tau`; `n=6` 26704 conexos, 65 valores de `tau`, y
    exactamente `tau in {12,16,32,48,64}` con más de una SNF (recuentos
    exactos en la nota).
  - Par `tau=12`: `G1=C_3 v C_4` (`SNF=[1,1,1,1,12]`, `Z_2=(4,0,1)`,
    `Delta_2=1`) frente a `G2=K_{2,3}+hoja` (`SNF=[1,1,1,2,6]`,
    `Z_2=(3,2)`, `Delta_2=0`); ambos `Z_3=(4,1)`; `Z_2` separa.
  - Leyes de anillo: `1`-suma = suma de perfiles (`C_3 v C_4`); hoja =
    factor trivial `1` (`K_{2,3}+hoja`).
- `visión_isomórfica_cruce.md` §2.13 añadida; `NOTA_PERFIL_SMITH.md` §6.4
  y §7 actualizadas; `NOTA_PERFIL_ESPECTRO.md` §6-§7 actualizadas;
  `SHA256SUMS.txt` regenerado y verificado (66 archivos).

Corte nuevo: espectro exacto ternario 5x5 y cierre de la frontera de primos
- `perfil_espectro_rango5.py` y `NOTA_ESPECTRO_RANGO5.md`:
  - Reducción exacta `4x5`: `121` filas canónicas, fila de peso máximo
    normalizada a `R_w=(1^w,0^{5-w})`; `551971` matrices dan `231`
    multiconjuntos de `|menores maximales|`; por Laplace y fila superior
    libre, la unión de sumas con coeficientes `{-1,0,1}` es el espectro.
  - Espectro exacto `5x5`: `{0,...,28, 30, 32, 36, 40, 48}` (`34` valores
    con testigo `5x5`). `maxdet(5)=48`, `max |det| impar =27`.
  - Primos divisores exactos: `{2,3,5,7,11,13,17,19,23}`; `29` y `31`
    cerrados (no hay det `<=48` múltiplo de ellos). Valoraciones máximas:
    `2:5 (32)`, `3:3 (27)`, `5:2 (25)`, `7..23:1`.
  - Clasificación rango 5 para `p>=11`: `p in {11,13,17,19,23}` -> `(5,)`
    y `(4,1)`; `p in {29,31,37,41,43,47}` -> solo `(5,)`; `p>=53` -> solo
    `(5,)`.
- `visión_isomórfica_cruce.md` §2.14 añadida; `NOTA_TESTIGOS_RANGO5.md`
  actualizada (primos cerrados); `NOTA_PERFIL_ESPECTRO.md` §1-§3 y §6
  actualizadas.

Corte nuevo: torsión en homología y perfil de Smith `Z_p`
- `perfil_homologia_torsion.py` y `NOTA_HOMOLOGIA_TORSION.md`:
  - Complejo de cadenas `C_2 --d2--> C_1 --d1--> C_0`: la torsión de
    `H_1` es la de `coker(d2)` y se lee en la SNF de `d2`;
    `Z_p(0)=rank_Fp(d2)`, `Z_p(1)=rank_Q(d2)`, `Z_p'(1)=sum v_p(s_i)`,
    `Delta_p = sum_{p|s_i}(v_p(s_i)-1)`.
  - Toro `(7,21,14)`: Betti `Q=(1,2,1)`, SNF `[1^13]`, sin torsión,
    `Z_p=(13,)`.
  - `RP^2` `(6,15,10)`: Betti `Q=(1,0,0)`, torsión `Z/2`, SNF `[1^9,2]`,
    `Z_2=(9,1)`, `Delta_2=0`; `Z_p=(10,)` para `p` impar.
  - Klein `(9,27,18)`: Betti `Q=(1,1,0)`, torsión `Z/2`, SNF `[1^17,2]`,
    `Z_2=(17,1)`; a igual `χ=0`, el toro se separa por `β2`.
  - Moore/cuñas: `Z/p` -> `(0,1)`, `Δ=0`; `Z/p^2` -> `(0,0,1)`, `Δ=1`;
    `Z/p x Z/p` -> `(0,2)`, `Δ=0`; `Δ_p` detecta profundidad `p^2`.
- `visión_isomórfica_cruce.md` §2.15 añadida; `NOTA_PERFIL_SMITH.md` §6.4
  y §7 actualizadas; `NOTA_PERFIL_ESPECTRO.md` §6-§7 actualizadas;
  `SHA256SUMS.txt` regenerado y verificado (70 archivos).

Corte nuevo: decisión del invariante canónico y clasificación exacta rango 5
- `perfil_defp_decision.py` y `NOTA_DEFP_DECISION_RANGO5.md`:
  - Teorema exacto `def_p^{rango} = def_p^{filas} + #{filas no nulas en Q y
    nulas mod p}`, con `def_p^{rango}=rank_Q-rank_Fp` y
    `def_p^{filas}=acop_Fp-acop_Q`. Verificado en 422 casos (A,B,C,
    `M_d(p)`, `M_d(p^k)`, `B1,B2,U_p`, testigos y aleatorias deterministas).
  - Decisión: invariante canónico `def_p = def_p^{rango} = Z(1)-Z(0) = λ_1(p)`;
    la fórmula por filas se conserva con la corrección exacta. Queda resuelta
    la discrepancia de `hipotesis_gemini.py`.
  - Escaneo exacto por la reducción `4x5` en los determinantes críticos:
    `|det|=32` (p=2) da `9600` soluciones y 5 perfiles, todos con `rank_F2<=3`
    (`(4,0,0,0,0,1)` no realizable); `|det|=27` (p=3) da `448` soluciones y
    solo `(4,0,0,1)` (`(3,1,1),(2,3)` no realizables); `|det|=25` (p=5) da
    `2928` soluciones y exactamente `(3,2),(4,0,1)`.
  - Clasificación rango 5 ternario cerrada:
    `p=2`: 17/18 realizables (excluido `(4,0,0,0,0,1)`);
    `p=3`: 5/7 (excluidos `(3,1,1),(2,3)`);
    `p=5`: 4/4; `p=7`: 2/2. Todos los realizables con testigos 5x5
    ternarios verificados por SNF y determinante exacto.
- `visión_isomórfica_cruce.md` §2.16 añadida; `NOTA_PERFIL_SMITH.md`,
  `NOTA_PERFIL_ESPECTRO.md`, `NOTA_MDPK_PROFUNDIDAD.md` y
  `NOTA_ESPECTRO_RANGO5.md` actualizadas; `SHA256SUMS.txt` regenerado y
  verificado (72 archivos).

Corte nuevo: perfil de Smith de la rigidez de los 4-politopos racionales
- `perfil_rigidez_politopos.py` y `NOTA_PERFIL_RIGIDEZ.md`:
  - Matriz de rigidez entera `R` (`E x 4V`) de 5, 16, 8 y 24-celdas;
    `coker(R) = Z^s ⊕ T` con `s = E - rank` y `T` la torsión de los
    factores invariantes `d_i > 1`.
  - SNF exacta y perfil `Z_2`:
    5-celda `1^10`, `Z_2=(10,)`, `T` trivial;
    16-celda `1^18, 2^3, 4`, `Z_2=(18,3,1)`, `T=(Z/2)^3⊕Z/4`;
    8-celda `2^32`, `Z_2=(0,32)`, `T=(Z/2)^32`;
    24-celda `1^23, 2^51, 4^10, 8^2`, `Z_2=(23,51,10,2)`,
    `T=(Z/2)^51⊕(Z/4)^10⊕(Z/8)^2`.
  - Toda la torsión es 2-primaria: `Z_p=(rank,)` para todo primo impar
    (`3,5,7,11,13` comprobados). `def_2` = `0, 4, 32, 63`;
    `Z_2'(1)` = `0, 5, 32, 77`; `Delta_2` = `0, 1, 0, 14`.
  - Torre `rho_k=rank_{Z/2^k}(R)` independiente: `16` da `18,21,22`;
    `8` da `0,32`; `24` da `23,74,84,86`; coincide con `sum_{j<k} c_j`.
  - Cruza con H_SINT_75 (rangos `10,22,32,86`, `s`, `dof`, índices
    `0,2,-22,10`) y H_SINT_79 (`index = s - dof`, `s*dof = 0`);
    movimientos triviales de rango `10` anulados por `R`.
  - Abierto: par áureo 600/120 sobre `Z[phi]`; truncados de H_SINT_80.
- `visión_isomórfica_cruce.md` §2.17 añadida; `NOTA_PERFIL_SMITH.md` §6.4
  y §7 actualizadas; `INDICE.md` creado como mapa operativo de la línea;
  `SHA256SUMS.txt` regenerado y verificado (75 archivos).

Corte nuevo: truncación 4D con filas primitivas y par áureo en `Z[phi]`
- `perfil_truncacion_4d.py` y `NOTA_TRUNCACION_4D.md`:
  - Truncación racional de 5, 16, 8 y 24 celdas en cinco cortes
    `(1,2),(1,3),(2,5),(3,7),(4,9)`; con filas primitivas la SNF es
    invariante: 5-celda `1^16`; 16-celda `1^30,2^4,4^2`; 8-celda `1^38`;
    24-celda `1^73,2^17,4^10,8^2`. Bases primitivas: `1^10`,
    `1^18,2^3,4`, `1^32`, `1^54,2^20,4^10,8^2`. Profundidad 2-ádica
    conservada (`0,2,0,3`); todo 2-primario. Competencias truncadas:
    `(8,16,16,0,6,-6)`, `(13,36,36,0,6,-6)`, `(19,38,38,0,28,-28)`,
    `(31,108,102,6,12,-6)`.
  - Contraste: sin primitivar, la SNF depende del corte (`5-celda`
    `{1:10,2:6}` vs `{1:10,3:2,6:4}` vs `{1:10,10:2,30:4}`; `24-celda`
    `Z_2=(8,34,48,10,2)` vs `(22,68,10,2)` vs `(30,48,22,2)`), aunque el
    rango se conserva (`16` y `102`).
  - Par áureo 600/120 en `Z[phi]`: rangos mod 11 `470` y `1200`; truncadas
    en los cinco cortes `508` (600: `V'=131, E'=750, s=242, dof=6, idx=236`)
    y `1206` (120: `V'=603, E'=1206, s=0, dof=1196, idx=-1196`); confirma la
    predicción abierta de H_SINT_80 y la ley de truncación.
  - Barrido mod p (`5,11,19,29,31,41,59,61,71,79,89`): solo `p=5` baja
    (`600` base `469`, truncada `506`; 120 y truncada estables); abierto
    como torsión 5-ádica en `Z[phi]`.
- `visión_isomórfica_cruce.md` §2.18 añadida; `NOTA_PERFIL_SMITH.md`
  §6.4/§7, `NOTA_PERFIL_RIGIDEZ.md` e `INDICE.md` actualizadas;
  `SHA256SUMS.txt` regenerado y verificado (77 archivos).

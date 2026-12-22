#!/usr/bin/env python3
"""
perfil_smith_anillo.py — anillo de perfiles de Smith y nuevos caminos.

Python puro, int/Fraction, cero floats, cero dependencias fuera de stdlib.

Idea nueva:
  Para una matriz entera M y un primo p, sea
      Z_M(t) = sum_i t^{v_p(s_i)}
  donde s_i recorren los factores invariantes no nulos de la SNF de M.

Propiedades exactas que se verifican:
  1) Z_M(0) = rank_Fp(M),   Z_M(1) = rank_Q(M).
  2) lambda_j(p) = sum_{k>=j} [t^k] Z_M(t).
  3) Delta_p = Z_M'(1) - (Z_M(1) - Z_M(0)).
  4) Si M es cuadrada de rango pleno: v_p(det M) = Z_M'(1).
  5) Direct sum:  Z_{A + B} = Z_A + Z_B.
  6) Tensor:      Z_{A x B} = Z_A * Z_B.

Familias nuevas:
  T_{d,e}(p) = M_d(p) tensor M_e(p).
    SNF = [1, p (d+e-2 veces), p^2 ((d-1)(e-1) veces)]
    lambda = (de - 1, (d-1)(e-1)), Delta = (d-1)(e-1).

  Potencias tensoriales M_d(p)^{tensor n}:
    [t^k] Z = C(n,k) (d-1)^k,   SNF = p^k con esa multiplicidad.
    Si d=2, p=2: M_2(2) = H_2 y sus potencias son las matrices de
    Sylvester-Hadamard H_{2^n}; la SNF tiene 2^k repetido C(n,k).

  U_p^{tensor n}:
    Z = (2 + t + t^2)^n; para n=2 el perfil es (4,4,5,2,1) y
    lambda = (12,8,3,1), Delta = 12, profundidad 4 (nace p^4 de bloques
    que solo tenian p^2).
"""

from math import comb, prod
from familia_mdp import (
    Matriz,
    M_d_p,
    acoplamiento_Q,
    acoplamiento_Fp,
    _rango_Q,
    _rango_Fp,
    def_p_via_rango,
)
from filtracion_up import B1, B2, U_p, lam1, lam2, delta_p
from limites_mdpk import M_d_doble_columna_no_triangular


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def snf_abs(M):
    return [abs(x) for x in M.snf() if x != 0]


def v_p(n, p):
    n = abs(n)
    assert n != 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def perfil(M, p):
    """Devuelve (c_0, ..., c_kmax) con c_k = #{s_i : v_p(s_i) = k}."""
    vals = [v_p(s, p) for s in snf_abs(M)]
    if not vals:
        return ()
    kmax = max(vals)
    c = [0] * (kmax + 1)
    for v in vals:
        c[v] += 1
    return tuple(c)


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def poly_mul(a, b):
    if not a or not b:
        return ()
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return tuple(out)


def Z1(c):
    return sum(c)


def Z0(c):
    return c[0] if c else 0


def deriv1(c):
    return sum(k * v for k, v in enumerate(c))


def lambda_j(c, j):
    return sum(c[j:]) if j < len(c) else 0


def lambda_vec(c):
    if not c:
        return ()
    return tuple(lambda_j(c, j) for j in range(1, len(c)))


def delta_perfil(c):
    return deriv1(c) - (Z1(c) - Z0(c))


def kron(A, B):
    ra, ca = len(A.filas), len(A.filas[0])
    rb, cb = len(B.filas), len(B.filas[0])
    rows = []
    for i in range(ra):
        for k in range(rb):
            rows.append([A.filas[i][j] * B.filas[k][l]
                         for j in range(ca) for l in range(cb)])
    return Matriz(rows)


def power_tensor(A, n):
    assert n >= 1
    R = Matriz([row[:] for row in A.filas])
    for _ in range(n - 1):
        R = kron(R, A)
    return R


def block_diag(A, B):
    na = len(A.filas[0])
    nb = len(B.filas[0])
    rows = [r[:] + [0] * nb for r in A.filas]
    rows += [[0] * na + r[:] for r in B.filas]
    return Matriz(rows)


def det_bareiss(M):
    """Determinante entero exacto (Bareiss), O(n^3), sin floats."""
    A = [row[:] for row in M.filas]
    n = len(A)
    if n == 0:
        return 1
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        pivot = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = A[i][j] * pivot - A[i][k] * A[k][j]
                assert num % prev == 0, ("bareiss division", num, prev)
                A[i][j] = num // prev
        prev = pivot
    return sign * A[n - 1][n - 1]


def assert_identidades(nombre, M, p):
    c = perfil(M, p)
    snf = snf_abs(M)
    rQ = _rango_Q(M.filas)
    rFp = _rango_Fp(M.filas, p)
    assert Z1(c) == rQ, (nombre, "Z(1) vs rank_Q", Z1(c), rQ)
    assert Z0(c) == rFp, (nombre, "Z(0) vs rank_Fp", Z0(c), rFp)
    assert lambda_j(c, 1) == rQ - rFp, (nombre, "lambda1 vs rango")
    assert lambda_j(c, 1) == def_p_via_rango(M, p), (nombre, "lambda1 vs def_p_via_rango")
    assert delta_perfil(c) == delta_p(snf, p), (nombre, "delta vs filtracion", delta_perfil(c), delta_p(snf, p))
    # coherencia directa con la filtración de filtracion_up
    assert lambda_j(c, 1) == lam1(snf, p), (nombre, "lambda1 filtracion")
    if len(c) > 2:
        assert lambda_j(c, 2) == lam2(snf, p), (nombre, "lambda2 filtracion")
    # derivada = valoración del producto de factores = v_p(det) si es cuadrada plena
    nf = len(M.filas)
    nc = len(M.filas[0])
    if nf == nc and len(snf) == nf:
        det = det_bareiss(M)
        assert abs(det) == prod(snf), (nombre, "|det| vs prod SNF", abs(det), prod(snf))
        assert v_p(det, p) == deriv1(c), (nombre, "v_p(det) vs Z'(1)", v_p(det, p), deriv1(c))


def main():
    print("perfil_smith_anillo.py — anillo de perfiles de Smith")
    print("=" * 70)

    # ------------------------------------------------------------------
    # [1] Identidades generales y familias ya conocidas
    # ------------------------------------------------------------------
    print("\n[1] Identidades del perfil Z_M(t) en familias conocidas")
    for p in (2, 3, 5):
        for d in (2, 3, 4):
            M = M_d_p(d, p)
            c = perfil(M, p)
            assert c == (1, d - 1), (p, d, c)
            assert lambda_vec(c) == (d - 1,)
            assert delta_perfil(c) == 0
            assert_identidades(f"M_{d}({p})", M, p)
            print(f"  M_{d}({p}): Z={c}, SNF={snf_abs(M)}, lambda={lambda_vec(c)}, Delta=0")

    for p in (2, 3, 5, 7):
        U = U_p(p)
        c = perfil(U, p)
        assert c == (2, 1, 1), (p, c)
        assert snf_abs(U) == [1, 1, p, p * p]
        assert lambda_vec(c) == (2, 1)
        assert delta_perfil(c) == 1
        assert_identidades(f"U_{p}", U, p)
        print(f"  U_{p}: Z={c}, SNF={snf_abs(U)}, lambda={lambda_vec(c)}, Delta=1")

    for p in (2, 3):
        B = B1(p)
        c = perfil(B, p)
        assert c == (1, 1), (p, c)
        assert_identidades(f"B1({p})", B, p)
        B = B2(p)
        c = perfil(B, p)
        assert c == (1, 1), (p, c)
        assert_identidades(f"B2({p})", B, p)
    print("  B1, B2: Z=(1,1), SNF=[1,p] (p-plano)")

    E = M_d_doble_columna_no_triangular(3, 2)
    c = perfil(E, 2)
    assert c == (1, 1, 1), c
    assert snf_abs(E) == [1, 2, 4]
    assert lambda_vec(c) == (2, 1)
    assert delta_perfil(c) == 1
    assert_identidades("no_triangular_3_2", E, 2)
    print(f"  no triangular (d=3,p=2): Z={c}, SNF={snf_abs(E)}, lambda={lambda_vec(c)}")

    # ------------------------------------------------------------------
    # [2] Leyes de anillo: suma directa (+ perfiles) y tensor (* perfiles)
    # ------------------------------------------------------------------
    print("\n[2] Leyes de anillo (suma directa y producto tensorial)")
    pares = [
        (M_d_p(2, 2), M_d_p(2, 2), 2),
        (M_d_p(2, 3), M_d_p(3, 3), 3),
        (U_p(2), U_p(2), 2),
        (U_p(3), M_d_p(2, 3), 3),
    ]
    for A, B, p in pares:
        cA, cB = perfil(A, p), perfil(B, p)
        # direct sum
        D = block_diag(A, B)
        assert perfil(D, p) == poly_add(cA, cB), ("direct sum", p, perfil(D, p), poly_add(cA, cB))
        assert_identidades("direct_sum", D, p)
        # tensor
        K = kron(A, B)
        assert perfil(K, p) == poly_mul(cA, cB), ("tensor", p, perfil(K, p), poly_mul(cA, cB))
        assert_identidades("tensor", K, p)
    print("  OK: Z_{A+B}=Z_A+Z_B y Z_{A x B}=Z_A*Z_B en todos los pares probados")

    # ------------------------------------------------------------------
    # [3] Nueva familia T_{d,e}(p) = M_d(p) tensor M_e(p)
    # ------------------------------------------------------------------
    print("\n[3] Familia tensorial T_{d,e}(p) = M_d(p) tensor M_e(p)")
    for p in (2, 3, 5):
        for d in (2, 3, 4):
            for e in (2, 3, 4):
                T = kron(M_d_p(d, p), M_d_p(e, p))
                c = perfil(T, p)
                c1 = d + e - 2
                c2 = (d - 1) * (e - 1)
                esperado = (1, c1, c2)
                assert c == esperado, (p, d, e, c, esperado)
                snf = snf_abs(T)
                snf_esperado = [1] + [p] * c1 + [p * p] * c2
                assert snf == snf_esperado, (p, d, e, snf, snf_esperado)
                assert lambda_vec(c) == (d * e - 1, c2), (p, d, e, lambda_vec(c))
                assert delta_perfil(c) == c2
                assert acoplamiento_Q(T) == 0
                assert _rango_Q(T.filas) == d * e
                assert _rango_Fp(T.filas, p) == 1
                assert def_p_via_rango(T, p) == d * e - 1
                assert acoplamiento_Fp(T, p) == d * e - 1
                assert_identidades(f"T_{d},{e}({p})", T, p)
                if d == 2 and e == 2:
                    print(f"  T_2,2({p}): Z={c}, SNF={snf}, lambda={lambda_vec(c)}, Delta={delta_perfil(c)}")
    print(f"  OK: T_{{d,e}}(p) verificada para p in {{2,3,5}}, d,e in {{2,3,4}}")
    print("  Formula: SNF = [1, p^{d+e-2}, p^2^{(d-1)(e-1)}], lambda = (de-1, (d-1)(e-1))")

    # ------------------------------------------------------------------
    # [4] Potencias tensoriales de M_d(p)
    # ------------------------------------------------------------------
    print("\n[4] Potencias tensoriales M_d(p)^{tensor n}")
    casos = []
    for p in (2, 3):
        for n in (1, 2, 3, 4):
            casos.append((2, p, n))
        for n in (1, 2):
            casos.append((3, p, n))
        casos.append((4, p, 2))
    for p in (5,):
        for n in (1, 2, 3):
            casos.append((2, p, n))
    for d, p, n in casos:
        T = power_tensor(M_d_p(d, p), n)
        c = perfil(T, p)
        esperado = tuple(comb(n, k) * (d - 1) ** k for k in range(n + 1))
        assert c == esperado, (d, p, n, c, esperado)
        snf = snf_abs(T)
        snf_esperado = []
        for k in range(n + 1):
            snf_esperado += [p ** k] * (comb(n, k) * (d - 1) ** k)
        assert snf == snf_esperado, (d, p, n, snf, snf_esperado)
        assert_identidades(f"M_{d}({p})^tensor{n}", T, p)
        if d == 2:
            print(f"  M_2({p})^{{tensor {n}}}: Z={c}, lambda={lambda_vec(c)}, Delta={delta_perfil(c)}")
    print("  OK: [t^k] Z = C(n,k)(d-1)^k; SNF = p^k repetido esa multiplicidad")

    # ------------------------------------------------------------------
    # [5] Conexión Sylvester-Hadamard (p=2, d=2)
    # ------------------------------------------------------------------
    print("\n[5] Conexion Sylvester-Hadamard: M_2(2) = H_2 y sus potencias")
    H2 = M_d_p(2, 2)
    assert H2.filas == [[1, 1], [1, -1]]
    for n in (1, 2, 3, 4):
        H = power_tensor(H2, n)
        N = 2 ** n
        # ortogonalidad exacta H H^T = N I
        for i in range(N):
            for j in range(N):
                dot = sum(H.filas[i][k] * H.filas[j][k] for k in range(N))
                assert dot == (N if i == j else 0), (n, i, j, dot)
        c = perfil(H, 2)
        assert c == tuple(comb(n, k) for k in range(n + 1)), (n, c)
        snf_esperado = []
        for k in range(n + 1):
            snf_esperado += [2 ** k] * comb(n, k)
        assert snf_abs(H) == snf_esperado, (n, snf_abs(H))
        lam = lambda_vec(c)
        delta = delta_perfil(c)
        assert delta == n * 2 ** (n - 1) - (2 ** n - 1), (n, delta)
        assert_identidades(f"Hadamard_2^{n}", H, 2)
        print(f"  H_{N}: Z={c}, lambda={lam}, Delta={delta}")
    print("  OK: SNF de Sylvester-Hadamard = 2^k repetido C(n,k); lambda_j = colas binomiales")

    # ------------------------------------------------------------------
    # [6] U_p tensorizado: nacimiento de profundidad p^4
    # ------------------------------------------------------------------
    print("\n[6] U_p tensorizado: profundidad p^4 desde bloques p^2")
    for p in (2, 3):
        U = U_p(p)
        UU = kron(U, U)
        c = perfil(UU, p)
        esperado = poly_mul((2, 1, 1), (2, 1, 1))
        assert c == esperado == (4, 4, 5, 2, 1), (p, c)
        assert lambda_vec(c) == (12, 8, 3, 1), (p, lambda_vec(c))
        assert delta_perfil(c) == 12
        assert_identidades("U_tensor_U", UU, p)
        UM = kron(U, M_d_p(2, p))
        c2 = perfil(UM, p)
        assert c2 == poly_mul((2, 1, 1), (1, 1)) == (2, 3, 2, 1), (p, c2)
        assert lambda_vec(c2) == (6, 3, 1)
        assert_identidades("U_tensor_M2", UM, p)
        print(f"  p={p}: U_p x U_p Z={c}, lambda={lambda_vec(c)}, Delta=12; "
              f"U_p x M_2 Z={c2}, lambda={lambda_vec(c2)}")

    # ------------------------------------------------------------------
    # [7] Prueba mixta de primos (la ley Z vale primo a primo)
    # ------------------------------------------------------------------
    print("\n[7] Prueba mixta de primos: H_2 tensor M_2(3)")
    H2 = M_d_p(2, 2)
    M23 = M_d_p(2, 3)
    K = kron(H2, M23)
    assert snf_abs(K) == [1, 1, 6, 6], snf_abs(K)
    for p in (2, 3):
        c = perfil(K, p)
        assert c == poly_mul(perfil(H2, p), perfil(M23, p))
        assert_identidades(f"mixto_{p}", K, p)
        print(f"  p={p}: Z={c}, lambda={lambda_vec(c)}, Delta={delta_perfil(c)}")
    print("  SNF = [1, 1, 6, 6] (coincide con Z_2=(2,2) y Z_3=(2,2))")

    # ------------------------------------------------------------------
    # [8] Proyección general: producto de r familias
    # ------------------------------------------------------------------
    print("\n[8] Proyeccion general: producto de r familias M_{d_i}(p)")
    for p in (2, 3):
        for ds in ((2, 2, 2), (2, 3, 2), (3, 3, 2)):
            T = power_tensor(M_d_p(ds[0], p), 1)
            for d in ds[1:]:
                T = kron(T, M_d_p(d, p))
            c = perfil(T, p)
            # coeficientes = e_k(d_1-1, ..., d_r-1)
            vals = [d - 1 for d in ds]
            esperado = [1]
            for v in vals:
                nuevo = esperado[:] + [0]
                for i in range(len(esperado)):
                    nuevo[i + 1] += esperado[i] * v
                esperado = nuevo
            assert c == tuple(esperado), (p, ds, c, tuple(esperado))
            assert_identidades("producto_r", T, p)
            print(f"  p={p}, d={ds}: Z={c}, lambda={lambda_vec(c)}")
    print("  OK: Z = prod_i (1 + (d_i-1) t); coeficientes = e_k(d_i-1)")

    print("\n" + "=" * 70)
    print("TODO OK: perfil_smith_anillo.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

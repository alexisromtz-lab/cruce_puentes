#!/usr/bin/env python3
"""
perfil_familias_invariantes.py — invariantes que se forman en familias del
perfil de Smith Z_M(t).

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] Torre de rangos rho_k(M) = rank_{Z/p^k}(M) = sum_{j<k} c_j:
      c_j = rho_{j+1} - rho_j, rho_1 = Z(0), rho_infty = Z(1),
      Z'(1) = sum_{k>=1} (Z(1)-rho_k), Delta_p = sum_{k>=2} (Z(1)-rho_k);
      submultiplicatividad rho_k(A x B) <= rho_k(A) rho_k(B) (estricta
      para U_2 x U_2 en k=2: 8 < 3*3 = 9); derivada logaritmica media
      mu = Z'(1)/Z(1) aditiva en tensor, mu(L_m)=m/(1+m), mu(Q)=3/4.

  [2] Factorizacion unica: L_m = 1 + mt y Q = 2 + t + t^2 (disc -7)
      irreducibles primitivos en Z[t]; firma (multiconjunto de m, cuenta u
      de Q) inyectiva en perfiles de grado <= 6; bajo tensor la firma es
      union de multiconjuntos; Z(0)=2^u, Z(1)=prod d_i * 4^u, profundidad
      maxima = deg Z = #M + 2u.  Atomo acotado A = 2 + t^2 (disc -8,
      raices +-i sqrt 2), realizado por 3x3 ternario, fuera del monoide.

  [3] Barrera determinantal y clasificacion exacta por rango:
      - rango 2: todo 2-menor ternario tiene |det| <= 2, luego para p=2
        solo (2,) y (1,1); para p>=3 solo (2,).
      - rango 3 ternario p=2: exactamente (3,), (2,1), (1,2), (2,0,1).
      - rango 4 ternario p=2: la barrera deja 11 tuplas ordenadas; el
        teorema de saturacion (si rango 4 y sum v_i = 4 entonces d_4 = 16
        divide un 4-menor no nulo <= 16, luego submatriz Hadamard H_4 y
        SNF = [1,2,2,4]) excluye (3,0,0,0,1), (2,1,0,1), (2,0,2) para todo
        tamano.  Realizables exactamente 8 perfiles con testigos 4x4.
      - rango 3 p impar: p=3 da (3,) y (2,1); p>=5 solo (3,) pues
        maxdet(3)=4 < 5.

  [4] Escalera de Hadamard y rigidez {+-1} hasta rango 6:
      entradas +-1 => rango_F2 = 1 => v_1=0 y (barrera k=2,3) v_2=v_3=1.
      Con L_k = floor((k/2) log_2 k) exacto por enteros
      (2^{2L} <= k^k < 2^{2L+2}), los perfiles posibles por rango son
        r1 (1,), r2 (1,1), r3 (1,2), r4 (1,3),(1,2,1),
        r5 (1,4),(1,3,1), r6 (1,5),(1,4,1),(1,4,0,1),(1,3,2),
      y todos estan realizados explicitamente con matrices +-1.
"""

from fractions import Fraction
from itertools import product as iproduct

from familia_mdp import Matriz, M_d_p
from filtracion_up import U_p
from perfil_smith_anillo import (
    snf_abs,
    perfil,
    poly_add,
    poly_mul,
    Z0,
    Z1,
    deriv1,
    delta_perfil,
    kron,
    power_tensor,
    block_diag,
)
from perfil_raices_realizabilidad import (
    snf_diag,
    perfil_de_matriz,
    real_rooted,
    valuations_from_profile,
)

# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def v_p_entero(x, p):
    x = abs(x)
    assert x != 0
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def rho_mod_pk(M, p, k):
    """rank_{Z/p^k}(M) = numero de factores invariantes con v_p < k.

    Eliminacion exacta sobre el anillo local Z/p^k: se pivota la entrada
    de valoracion p-adica minima y se elimina fila/columna con operaciones
    unipotentes invertibles modulo p^k."""
    mod = p ** k
    A = [[x % mod for x in row] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    count = 0
    r = 0
    while r < m and r < n:
        best = None
        for i in range(r, m):
            for j in range(r, n):
                x = A[i][j] % mod
                if x:
                    v = 0
                    y = x
                    while y % p == 0:
                        y //= p
                        v += 1
                    if best is None or v < best[0]:
                        best = (v, i, j)
        if best is None:
            break
        v, i0, j0 = best
        if i0 != r:
            A[r], A[i0] = A[i0], A[r]
        if j0 != r:
            for row in A:
                row[r], row[j0] = row[j0], row[r]
        piv = A[r][r] % mod
        pv = p ** v
        assert piv % pv == 0
        u = (piv // pv) % mod
        red = p ** (k - v)
        inv_red = pow(u % red, -1, red)
        for i in range(r + 1, m):
            x = A[i][r] % mod
            if x:
                assert x % pv == 0
                w = (x // pv) % mod
                c = (w * inv_red) % red
                for j in range(r, n):
                    A[i][j] = (A[i][j] - c * A[r][j]) % mod
        for j in range(r + 1, n):
            x = A[r][j] % mod
            if x:
                assert x % pv == 0
                w = (x // pv) % mod
                c = (w * inv_red) % red
                for i in range(r, m):
                    A[i][j] = (A[i][j] - c * A[i][r]) % mod
        count += 1
        r += 1
    return count


def polinomio_prod(sig, Q=(2, 1, 1)):
    """Perfil de la firma (n1,n2,n3,nu) = prod L_m^{n_m} * Q^{nu}."""
    n1, n2, n3, nu = sig
    p = (1,)
    for m, cnt in ((1, n1), (2, n2), (3, n3)):
        for _ in range(cnt):
            p = poly_mul(p, (1, m))
    for _ in range(nu):
        p = poly_mul(p, Q)
    return p


def pasa_barrera(vals, p, maxdet):
    pref = 0
    for k, v in enumerate(vals, start=1):
        pref += v
        if p ** pref > maxdet[k]:
            return False
    return True


def perfil_por_vals(vals):
    if not vals:
        return ()
    kmax = max(vals)
    c = [0] * (kmax + 1)
    for v in vals:
        c[v] += 1
    return tuple(c)


def bloques_diag(mats):
    R = mats[0]
    for B in mats[1:]:
        R = block_diag(R, B)
    return R


def identidad(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


# Matrices testigo (se verifican todas sus entradas y su SNF en main)
W_R4_3_0_1 = [[1, 1, 0, 0],
              [-1, 0, -1, -1],
              [-1, 1, -1, 1],
              [-1, 1, 1, -1]]

W_R4_2_1_1 = [[1, 1, 0, 0],
              [-1, -1, -1, -1],
              [-1, 1, -1, 1],
              [-1, 1, 1, -1]]

W_PM5_1_3_1 = [[1, 1, 1, 1, 1],
               [1, 1, 1, 1, -1],
               [1, 1, -1, -1, 1],
               [1, -1, 1, -1, 1],
               [1, -1, -1, 1, 1]]

W_PM6_1_4_1 = [[-1, 1, 1, 1, 1, 1],
               [1, 1, -1, 1, -1, -1],
               [1, 1, 1, -1, -1, 1],
               [-1, 1, 1, 1, -1, -1],
               [1, -1, 1, 1, 1, -1],
               [-1, -1, 1, -1, -1, 1]]

W_PM6_1_4_0_1 = [[-1, -1, 1, 1, 1, -1],
                 [1, 1, -1, -1, 1, -1],
                 [-1, -1, -1, -1, -1, 1],
                 [1, -1, -1, -1, -1, -1],
                 [-1, 1, -1, 1, -1, -1],
                 [-1, 1, 1, -1, -1, -1]]

W_PM6_1_3_2 = [[-1, -1, 1, -1, -1, 1],
               [1, 1, -1, -1, -1, 1],
               [-1, -1, -1, -1, 1, 1],
               [-1, 1, -1, -1, -1, -1],
               [1, -1, -1, 1, -1, 1],
               [-1, 1, -1, 1, 1, 1]]


def main():
    print("perfil_familias_invariantes.py — invariantes en familias")
    print("=" * 76)

    # ------------------------------------------------------------------
    # [1] Torre de rangos rho_k
    # ------------------------------------------------------------------
    print("\n[1] Torre de rangos rho_k = rank_{Z/p^k} = sum_{j<k} c_j")
    H2 = M_d_p(2, 2)
    H4 = kron(H2, H2)
    U2 = U_p(2)
    casos = [
        ("M_2(2)=H2", H2, 2),
        ("M_3(2)", M_d_p(3, 2), 2),
        ("U_2", U2, 2),
        ("U_2 x U_2", kron(U2, U2), 2),
        ("H_4", H4, 2),
        ("M_3(3)", M_d_p(3, 3), 3),
    ]
    for nom, M, p in casos:
        c = perfil(M, p)
        vals = valuations_from_profile(c)
        # contraste SNF local vs Matriz.snf
        assert snf_diag(M.filas) == snf_abs(M), (nom, "SNF")
        rho_max = (max(vals) + 1) if vals else 1
        rhos = [rho_mod_pk(M.filas, p, k) for k in range(1, rho_max + 2)]
        for k in range(1, len(rhos)):
            esperado = sum(c[j] for j in range(min(k, len(c))))
            assert rhos[k - 1] == esperado, (nom, p, k, rhos[k - 1], esperado)
            if k > 1:
                assert rhos[k - 1] - rhos[k - 2] == (c[k - 1] if k - 1 < len(c) else 0)
        assert rhos[0] == Z0(c)
        assert rhos[-1] == Z1(c)
        assert rho_mod_pk(M.filas, p, 1) == Z0(c)
        # derivada y Delta por la torre
        assert deriv1(c) == sum(Z1(c) - rho_mod_pk(M.filas, p, k)
                               for k in range(1, rho_max + 1))
        assert delta_perfil(c) == sum(Z1(c) - rho_mod_pk(M.filas, p, k)
                                      for k in range(2, rho_max + 1))
        print(f"  {nom} (p={p}): Z={c}, rho_1..={rhos[:rho_max + 1]}, "
              f"Z'(1)={deriv1(c)}, Delta={delta_perfil(c)}")

    # Submultiplicatividad rho_k(A x B) <= rho_k(A) rho_k(B)
    UU = kron(U2, U2)
    assert perfil(U2, 2) == (2, 1, 1)
    assert perfil(UU, 2) == (4, 4, 5, 2, 1)
    for k in (1, 2, 3, 4):
        rA = rho_mod_pk(U2.filas, 2, k)
        rK = rho_mod_pk(UU.filas, 2, k)
        assert rK <= rA * rA, (k, rK, rA * rA)
    assert rho_mod_pk(UU.filas, 2, 2) == 8
    assert rho_mod_pk(U2.filas, 2, 2) == 3
    assert 8 < 3 * 3
    print(f"  Submultiplicatividad: rho_2(U_2 x U_2)=8 < rho_2(U_2)^2=9 (estricta)")

    # Derivada logaritmica media mu = Z'(1)/Z(1), aditiva en tensor
    def mu(c):
        return Fraction(deriv1(c), Z1(c))

    def L_perfil(m):
        return (1, m)

    assert mu(poly_mul(L_perfil(1), L_perfil(2))) == mu(L_perfil(1)) + mu(L_perfil(2))
    assert mu(poly_mul((2, 1, 1), (1, 1))) == mu((2, 1, 1)) + mu((1, 1))
    assert mu(L_perfil(1)) == Fraction(1, 2)
    assert mu(L_perfil(2)) == Fraction(2, 3)
    assert mu(L_perfil(3)) == Fraction(3, 4)
    assert mu((2, 1, 1)) == Fraction(3, 4)
    print(f"  mu aditiva en tensor: mu(1+t)={mu(L_perfil(1))}, "
          f"mu(1+2t)={mu(L_perfil(2))}, mu(Q)={mu((2, 1, 1))}")

    # ------------------------------------------------------------------
    # [2] Factorizacion unica del monoide tensorial
    # ------------------------------------------------------------------
    print("\n[2] Factorizacion unica L_m=1+mt y Q=2+t+t^2; firma inyectiva")
    # irreducibilidad primitiva
    # L_m es de grado 1 con coeficientes primos entre si
    # Q: sin raices racionales candidatas +-1, +-2
    for r in (1, -1, 2, -2):
        assert r * r + r + 2 != 0, r
    assert 1 * 1 - 4 * 2 * 1 == -7 < 0
    assert real_rooted((2, 1, 1)) is False

    # inyeccion de la firma en perfiles de grado <= 6
    firmas = {}
    for n1 in range(7):
        for n2 in range(4):
            for n3 in range(3):
                for nu in range(4):
                    deg = n1 + n2 + n3 + 2 * nu
                    if deg == 0 or deg > 6:
                        continue
                    sig = (n1, n2, n3, nu)
                    poly = polinomio_prod(sig)
                    assert len(poly) - 1 == deg
                    if poly in firmas:
                        assert firmas[poly] == sig, (poly, firmas[poly], sig)
                    else:
                        firmas[poly] = sig
    print(f"  {len(firmas)} perfiles de grado<=6 con firmas distintas (inyectiva)")

    # lecturas de la firma
    for sig, poly in list((s, polinomio_prod(s)) for s in
                          [(1, 0, 0, 1), (2, 1, 0, 0), (0, 0, 1, 1), (1, 1, 1, 1)]):
        n1, n2, n3, nu = sig
        # Z(0) = 2^u, Z(1) = prod d_i * 4^u
        d_prod = 2 ** n1 * 3 ** n2 * 4 ** n3
        assert Z0(poly) == 2 ** nu, (sig, poly, Z0(poly))
        assert Z1(poly) == d_prod * 4 ** nu, (sig, poly, Z1(poly))
        assert len(poly) - 1 == (n1 + n2 + n3) + 2 * nu
        # bajo tensor: firma union de multiconjuntos
        assert poly_mul(polinomio_prod(sig), polinomio_prod((1, 0, 0, 0))) == \
            polinomio_prod((n1 + 1, n2, n3, nu))
    print("  Z(0)=2^u, Z(1)=prod d_i * 4^u, profundidad=deg=#M+2u; "
          "tensor = union de firmas")

    # atomo acotado A = 2 + t^2 fuera del monoide
    A_poly = (2, 0, 1)
    assert A_poly not in firmas
    assert real_rooted(A_poly) is False
    assert 0 * 0 - 4 * 2 * 1 == -8 < 0
    T3 = [[-1, -1, -1], [-1, -1, 1], [-1, 1, 0]]
    assert snf_diag(T3) == [1, 1, 4]
    assert perfil_de_matriz(T3) == A_poly == (2, 0, 1)
    print("  Atomo A=2+t^2 (disc -8, raices +-i sqrt2): 3x3 ternario "
          "SNF [1,1,4], fuera del monoide generador")

    # ------------------------------------------------------------------
    # [3] Barrera determinantal y clasificacion de rango 3 y 4
    # ------------------------------------------------------------------
    print("\n[3] Barrera determinantal y clasificacion rango 3 y 4 (ternario)")
    # maxdet ternario exacto hasta 4
    maxdet_ter = {}
    for n in (1, 2, 3):
        best = 0
        for vals in iproduct((-1, 0, 1), repeat=n * n):
            M = [list(vals[i * n:(i + 1) * n]) for i in range(n)]
            d = snf_diag(M)
            prod_d = 1
            for x in d:
                prod_d *= x
            if len(d) == n and prod_d > best:
                best = prod_d
        maxdet_ter[n] = best
    assert maxdet_ter == {1: 1, 2: 2, 3: 4}, maxdet_ter
    # maxdet(4)=16: cota de Hadamard y testigo H_4; una entrada 0 en 4x4
    # daria det^2 <= 3*4^3 = 192 < 256 = 16^2, luego todo 4-menor de
    # modulo 16 exige entradas +-1 y satura Hadamard.
    assert snf_diag(H4.filas) == [1, 2, 2, 4]
    assert 3 * 4 ** 3 == 192 < 16 ** 2 == 256
    maxdet_ter[4] = 16
    # verificacion en las 512 matrices +-1 normalizadas (fila 1 y col 1 = 1):
    # las de det +-16 son Hadamard y tienen SNF [1,2,2,4].
    hadamard = 0
    for bits in iproduct((1, -1), repeat=9):
        M = [[1] * 4 for _ in range(4)]
        idx = 0
        for i in range(1, 4):
            for j in range(1, 4):
                M[i][j] = bits[idx]
                idx += 1
        d = snf_diag(M)
        det_abs = 1
        for x in d:
            det_abs *= x
        if len(d) == 4 and det_abs == 16:
            hadamard += 1
            assert perfil_de_matriz(M) == (1, 2, 1), M
            assert d == [1, 2, 2, 4], (d, M)
        assert det_abs <= 16
    assert hadamard > 0
    print(f"  maxdet ternario exacto: k=1..3 = {maxdet_ter[1]},{maxdet_ter[2]},"
          f"{maxdet_ter[3]}; k=4 = 16 (Hadamard; {hadamard} Hadamard +-1 "
          f"normalizadas, SNF [1,2,2,4])")

    # rango 2: 2-menores <= 2 -> v1+v2 <= 1
    # p=2: (2,) y (1,1); p>=3: solo (2,)
    assert perfil_por_vals((0, 0)) == (2,)
    assert perfil_por_vals((0, 1)) == (1, 1)
    for p in (2, 3, 5):
        ok = []
        for v2 in range(0, 3):
            if p ** (0 + v2) <= maxdet_ter[2]:
                ok.append(perfil_por_vals((0, v2)))
        if p == 2:
            assert ok == [(2,), (1, 1)], (p, ok)
        else:
            assert ok == [(2,)], (p, ok)
    # testigos
    assert perfil(Matriz(identidad(2)), 2) == (2,)
    assert perfil(H2, 2) == (1, 1)
    print("  Rango 2: p=2 -> (2,), (1,1); p>=3 -> solo (2,)")

    # rango 3 ternario p=2: barrera deja exactamente 4 tuplas
    cand3 = []
    for v2 in range(0, 3):
        for v3 in range(v2, 5):
            vals = (0, v2, v3)
            if pasa_barrera(vals, 2, maxdet_ter):
                cand3.append(perfil_por_vals(vals))
    assert sorted(cand3) == sorted([(3,), (2, 1), (1, 2), (2, 0, 1)]), cand3
    testigos3 = [
        ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], (3,), [1, 1, 1]),
        ([[1, 1, 0], [1, 0, 1], [0, 1, 1]], (2, 1), [1, 1, 2]),
        (M_d_p(3, 2).filas, (1, 2), [1, 2, 2]),
        (T3, (2, 0, 1), [1, 1, 4]),
    ]
    for M, prof, snf in testigos3:
        assert all(x in (-1, 0, 1) for row in M for x in row)
        assert snf_diag(M) == snf, (M, snf_diag(M), snf)
        assert perfil_de_matriz(M) == prof == perfil(Matriz(M), 2)
    print(f"  Rango 3 p=2: realizables exactamente {sorted(cand3)} "
          f"({len(testigos3)} testigos 3x3)")

    # rango 4 ternario p=2: barrera deja 11 tuplas; saturacion excluye 3
    cand4 = []
    for v2 in range(0, 2):
        for v3 in range(v2, 4):
            for v4 in range(v3, 6):
                vals = (0, v2, v3, v4)
                if pasa_barrera(vals, 2, maxdet_ter):
                    cand4.append(vals)
    assert len(cand4) == 11, len(cand4)
    sum4 = [v for v in cand4 if sum(v) == 4]
    assert sum4 == [(0, 0, 0, 4), (0, 0, 1, 3), (0, 0, 2, 2),
                    (0, 1, 1, 2)], sum4
    excluidos = {(3, 0, 0, 0, 1), (2, 1, 0, 1), (2, 0, 2)}
    realizables4 = []
    for vals in cand4:
        prof = perfil_por_vals(vals)
        if sum(vals) == 4:
            # saturacion: SNF [1,2,2,4] -> unica tupla realizable (0,1,1,2)
            if prof != (1, 2, 1):
                assert prof in excluidos, prof
                continue
        realizables4.append(prof)
    assert len(realizables4) == 8
    esperado_r4 = [(4,), (3, 1), (3, 0, 1), (3, 0, 0, 1),
                   (2, 2), (2, 1, 1), (1, 3), (1, 2, 1)]
    assert sorted(realizables4) == sorted(esperado_r4), sorted(realizables4)
    for prof in excluidos:
        assert prof in {perfil_por_vals(v) for v in sum4}
        assert prof not in realizables4

    # identidad de bloques unimodular: L M = diag(B, S - Y B X)
    B = H4
    X = [[1, 0], [0, 1], [1, -1], [0, 1]]    # 4x2
    Y = [[1, -1, 0, 1], [2, 0, -1, 1]]      # 2x4
    S = [[3, 1], [0, 2]]                    # 2x2
    top = []
    for i in range(4):
        row = []
        for j in range(4):
            row.append(B.filas[i][j])
        for j in range(2):
            row.append(sum(B.filas[i][k] * X[k][j] for k in range(4)))
        top.append(row)
    YB = [[sum(Y[i][k] * B.filas[k][j] for k in range(4)) for j in range(4)]
          for i in range(2)]
    bottom = []
    for i in range(2):
        row = YB[i][:]
        for j in range(2):
            ybx = sum(YB[i][k] * X[k][j] for k in range(4))
            row.append(S[i][j] + ybx)
        bottom.append(row)
    Mbig = top + bottom
    # L = [[I,0],[-Y,I]] unimodular: sustrae Y*bloque superior
    Mred = [r[:] for r in Mbig]
    for i in range(2):
        for j in range(6):
            Mred[4 + i][j] -= sum(Y[i][k] * Mbig[k][j] for k in range(4))
    # el bloque inferior izquierdo queda nulo y el Schur = S
    for i in range(2):
        for j in range(4):
            assert Mred[4 + i][j] == 0
        assert Mred[4 + i][4:] == S[i]
    # el perfil p=2 es aditivo en bloques; la SNF entera mezcla factores
    # (4 y 6 se recombinan como 2 y 12: (2,3,1) = (1,2,1)+(1,1))
    assert perfil_de_matriz(Mbig) == poly_add(perfil_de_matriz(H4.filas),
                                              perfil_de_matriz(S)) == (2, 3, 1), \
        (perfil_de_matriz(Mbig), perfil_de_matriz(H4.filas), perfil_de_matriz(S))
    print("  Saturacion rango 4: 11 tuplas -> 8 realizables y 3 excluidas "
          f"{sorted(excluidos)}")
    print("  Identidad de bloques unimodular L M = diag(B, S-YBX) OK "
          "(perfil p=2 de Mbig = perfil(B)+perfil(S))")

    testigos4 = [
        ("I4", identidad(4), (4,), [1, 1, 1, 1]),
        ("H2 + I2", bloques_diag([H2, Matriz(identidad(2))]).filas, (3, 1), [1, 1, 1, 2]),
        ("T3 + [1]", bloques_diag([Matriz(T3), Matriz([[1]])]).filas, (3, 0, 1), [1, 1, 1, 4]),
        ("W(3,0,0,1)", W_R4_3_0_1, (3, 0, 0, 1), [1, 1, 1, 8]),
        ("H2 + H2", bloques_diag([H2, H2]).filas, (2, 2), [1, 1, 2, 2]),
        ("W(2,1,1)", W_R4_2_1_1, (2, 1, 1), [1, 1, 2, 4]),
        ("M4(2)", M_d_p(4, 2).filas, (1, 3), [1, 2, 2, 2]),
        ("H4", H4.filas, (1, 2, 1), [1, 2, 2, 4]),
    ]
    for nom, M, prof, snf in testigos4:
        assert all(x in (-1, 0, 1) for row in M for x in row), nom
        assert snf_diag(M) == snf, (nom, snf_diag(M), snf)
        assert perfil_de_matriz(M) == prof == perfil(Matriz(M), 2), nom
    print(f"  Rango 4 p=2: 8 realizables con testigos 4x4: "
          f"{sorted(esperado_r4)}")

    # rango 3 p impar: p=3 -> (3,), (2,1); p>=5 -> solo (3,)
    for p, esperado in ((3, [(3,), (2, 1)]), (5, [(3,)]), (7, [(3,)])):
        ok = []
        for v2 in range(0, 3):
            for v3 in range(v2, 4):
                vals = (0, v2, v3)
                if pasa_barrera(vals, p, maxdet_ter):
                    ok.append(perfil_por_vals(vals))
        assert sorted(ok) == sorted(esperado), (p, ok)
    W31 = [[1, 1, 1], [1, -1, 0], [1, 0, -1]]
    assert snf_diag(W31) == [1, 1, 3]
    assert perfil(Matriz(W31), 3) == (2, 1)
    assert perfil(M_d_p(3, 3), 3) == (1, 2)
    assert perfil(Matriz(identidad(3)), 5) == (3,)
    print("  Rango 3 p impar: p=3 -> (3,), (2,1) (testigo det=3); "
          "p>=5 -> solo (3,) porque maxdet(3)=4<5")

    # ------------------------------------------------------------------
    # [4] Escalera de Hadamard y rigidez {+-1} hasta rango 6
    # ------------------------------------------------------------------
    print("\n[4] Escalera de Hadamard y rigidez {+1,-1} hasta rango 6")
    # L_k exacto por enteros: 2^{2L} <= k^k < 2^{2L+2}
    L = {}
    for k in range(1, 8):
        kk = k ** k
        Lk = 0
        while 4 ** (Lk + 1) <= kk:
            Lk += 1
        assert 4 ** Lk <= kk < 4 ** (Lk + 1)
        L[k] = Lk
    assert [L[k] for k in range(1, 7)] == [0, 1, 2, 4, 5, 7], L
    print(f"  L_k=floor((k/2)log_2 k) exacto: {[L[k] for k in range(1, 7)]}")

    # rigidez: +-1 => rango_F2=1 => v1=0, v2=v3=1 (barrera k=2,3)
    def posibles_pm(r):
        res = []
        maxdet = {k: 2 ** L[k] for k in range(1, r + 1)}

        def rec(vals):
            k = len(vals)
            if k == r:
                res.append(perfil_por_vals(vals))
                return
            if k == 0:
                cand = [0]
            elif k == 1:
                cand = [v for v in range(1, L[2] + 1)]
            elif k == 2:
                cand = [v for v in range(1, L[3] + 1)]
            else:
                cand = [v for v in range(vals[-1], L[r] + 1)]
            for v in cand:
                nv = vals + [v]
                if nv[-1] < nv[-2] if len(nv) >= 2 else False:
                    continue
                if pasa_barrera(nv, 2, maxdet):
                    rec(nv)
        rec([])
        return sorted(res)

    esperado_pm = {
        1: [(1,)],
        2: [(1, 1)],
        3: [(1, 2)],
        4: [(1, 2, 1), (1, 3)],
        5: [(1, 3, 1), (1, 4)],
        6: [(1, 3, 2), (1, 4, 0, 1), (1, 4, 1), (1, 5)],
    }
    for r in range(1, 7):
        got = posibles_pm(r)
        assert got == esperado_pm[r], (r, got, esperado_pm[r])
        print(f"  r={r}: posibles = {got}")

    # testigos +-1 para todos los perfiles
    def es_pm(M):
        return all(x in (1, -1) for row in M for x in row)

    pm_testigos = [
        ([[1]], (1,)),
        (H2.filas, (1, 1)),
        (M_d_p(3, 2).filas, (1, 2)),
        (M_d_p(4, 2).filas, (1, 3)),
        (H4.filas, (1, 2, 1)),
        (M_d_p(5, 2).filas, (1, 4)),
        (W_PM5_1_3_1, (1, 3, 1)),
        (M_d_p(6, 2).filas, (1, 5)),
        (W_PM6_1_4_1, (1, 4, 1)),
        (W_PM6_1_4_0_1, (1, 4, 0, 1)),
        (W_PM6_1_3_2, (1, 3, 2)),
    ]
    for M, prof in pm_testigos:
        assert es_pm(M), (prof, M)
        assert perfil_de_matriz(M) == prof == perfil(Matriz(M), 2), (prof, perfil_de_matriz(M))
        assert snf_diag(M) == snf_abs(Matriz(M)), prof
    print(f"  {len(pm_testigos)} testigos +-1 realizan todos los perfiles r<=6")

    # M_d(2) es +-1 para todo d probado y da (1,d-1)
    for d in range(2, 7):
        M = M_d_p(d, 2)
        assert es_pm(M.filas), d
        assert perfil(M, 2) == (1, d - 1), d
    print("  M_d(2) en {+1,-1} para d=2..6 y perfil (1,d-1)")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_familias_invariantes.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

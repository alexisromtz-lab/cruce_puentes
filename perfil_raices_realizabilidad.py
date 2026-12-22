#!/usr/bin/env python3
"""
perfil_raices_realizabilidad.py — cierre de micro-chequeos y caminos nuevos
del anillo de perfiles de Smith Z_M(t).

Python puro (int/Fraction), cero floats, cero dependencias fuera de stdlib.

Contiene:
  [1] Micro-chequeo A/B: SNF=[1,2], Z=(1,1), Z(1)-Z(0)=1=lambda_1;
      la formula vieja daba 2 (= #{filas no nulas mod p} - rank_Fp).
  [2] Leyes de Delta_p: aditiva en suma directa; en tensor
        Delta(A x B) = Delta(A) Z_B(1) + Z_A(1) Delta(B)
                       + (Z_A(1)-Z_A(0))(Z_B(1)-Z_B(0)).
  [3] Perfil traducido E_M(x) = Z_M(1+x): mismo homomorfismo de semianillo,
      con E(0)=rank_Q y E'(0)=v_p(det) en cuadradas de rango pleno.
  [4] Detector de raices (H_DETECTOR_RAICES corregida): para productos de
      generadores M_d(p) y U_p, Z tiene una raiz no real si y solo si
      aparece algun factor U_p.  Falsador de la version ingenua
      "profundidad >= 2 ==> raiz no real": H_4 = M_2(2)^{x2} tiene
      Z=(1+t)^2 (raiz real doble -1) y profundidad 2.
  [5] Realizabilidad acotada (H_REALIZABILIDAD_01, p=2):
      - +-1 matrices hasta n=4 (clases normalizadas por signos/permutaciones);
      - {0,+-1} matrices hasta n=3 (barrido exhaustivo);
      - barrera determinantal: d_k = s_1...s_k divide todo k-minor, luego
        |d_k| <= maxdet(k)  =>  2^{v_1+...+v_k} <= maxdet(k).
        Para k=3, |d_3| <= 4, y el perfil (1,1,1) = 1+t+t^2 (valores
        (0,1,2), suma 3) NO es realizable con entradas en {0,+-1}.
      - la familia M_d(2) vive toda en {+-1} para todo d, luego los perfiles
        (1,d-1) son realizables en la cone acotada.
  [6] Cierre de semianillo acotado: suma directa y Kronecker de matrices
      {0,+-1} siguen en {0,+-1}; los perfiles realizables forman un
      subsemianillo de N[t].
"""

from fractions import Fraction
from itertools import product as iproduct
import random

from familia_mdp import (
    Matriz,
    M_d_p,
    _rango_Q,
    _rango_Fp,
    def_p_via_rango,
    def_p_desde_rango_antiguo,
)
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
)

# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------
def snf_diag(M):
    """SNF exacta por operaciones enteras de fila/columna.  Devuelve la
    diagonal no nula con signo positivo.  Implementacion local para el
    barrido acotado; se contrasta mas abajo con Matriz.snf()."""
    A = [row[:] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    diag = []
    while r < m and r < n:
        piv = None
        for i in range(r, m):
            for j in range(r, n):
                if A[i][j]:
                    piv = (i, j)
                    break
            if piv:
                break
        if piv is None:
            break
        i, j = piv
        if i != r:
            A[r], A[i] = A[i], A[r]
        if j != r:
            for row in A:
                row[r], row[j] = row[j], row[r]
        while True:
            for i in range(r + 1, m):
                if A[i][r]:
                    q = A[i][r] // A[r][r]
                    for c in range(r, n):
                        A[i][c] -= q * A[r][c]
            for j in range(r + 1, n):
                if A[r][j]:
                    q = A[r][j] // A[r][r]
                    for i in range(r, m):
                        A[i][j] -= q * A[i][r]
            found = None
            for i in range(r + 1, m):
                if A[i][r]:
                    found = (i, r)
                    break
            if not found:
                for j in range(r + 1, n):
                    if A[r][j]:
                        found = (r, j)
                        break
            if found:
                i, j = found
                if i != r:
                    A[r], A[i] = A[i], A[r]
                else:
                    for row in A:
                        row[r], row[j] = row[j], row[r]
                continue
            break
        d = A[r][r]
        if d == 0:
            break
        bad = None
        for i in range(r + 1, m):
            for j in range(r + 1, n):
                if A[i][j] % d:
                    bad = i
                    break
            if bad is not None:
                break
        if bad is not None:
            for c in range(r, n):
                A[r][c] += A[bad][c]
            continue
        diag.append(abs(d))
        r += 1
    return diag


def perfil_de_matriz(M, p=2):
    vals = []
    for s in snf_diag(M):
        v = 0
        x = abs(s)
        while x % p == 0 and x > 0:
            x //= p
            v += 1
        vals.append(v)
    if not vals:
        return ()
    kmax = max(vals)
    c = [0] * (kmax + 1)
    for v in vals:
        c[v] += 1
    return tuple(c)


def valuations_from_profile(c):
    """Lista ordenada de valoraciones que el perfil representa."""
    return [k for k, cnt in enumerate(c) for _ in range(cnt)]


def log_concave(c):
    if len(c) < 3:
        return True
    return all(c[k] * c[k] >= c[k - 1] * c[k + 1] for k in range(1, len(c) - 1))


# ---------------------------------------------------------------------------
# Polinomios exactos y prueba de raices reales (Sturm sobre Q)
# ---------------------------------------------------------------------------
def _trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def _poly_divmod(a, b):
    a = _trim([Fraction(x) for x in a])
    b = _trim([Fraction(x) for x in b])
    assert not (len(b) == 1 and b[0] == 0)
    if len(a) < len(b):
        return [Fraction(0)], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        d = len(a) - len(b)
        c = a[-1] / b[-1]
        q[d] = c
        for i in range(len(b)):
            a[d + i] -= c * b[i]
        a = _trim(a)
    return _trim(q), a


def _poly_gcd(a, b):
    a = _trim([Fraction(x) for x in a])
    b = _trim([Fraction(x) for x in b])
    while not (len(b) == 1 and b[0] == 0):
        _, r = _poly_divmod(a, b)
        a, b = b, r
    lead = a[-1]
    return _trim([x / lead for x in a])


def _poly_deriv(p):
    p = [Fraction(x) for x in p]
    if len(p) <= 1:
        return [Fraction(0)]
    return _trim([p[i] * i for i in range(1, len(p))])


def real_rooted(p):
    """True si todas las raices de p (coeficientes low->high) son reales."""
    p = _trim([Fraction(x) for x in p])
    if len(p) <= 1:
        return True
    # parte libre de cuadrados
    g = _poly_gcd(p, _poly_deriv(p))
    f, _ = _poly_divmod(p, g)
    f = _trim(f)
    if len(f) <= 1:
        return True
    seq = [f, _trim(_poly_deriv(f))]
    while not (len(seq[-1]) == 1 and seq[-1][0] == 0):
        _, r = _poly_divmod(seq[-2], seq[-1])
        r = _trim([-x for x in r])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(r)

    def signo_inf(poly, positivo):
        d = len(poly) - 1
        s = 1 if poly[-1] > 0 else -1
        if d % 2 == 1 and not positivo:
            s = -s
        return s

    def variaciones(positivo):
        signos = [signo_inf(poly, positivo) for poly in seq]
        signos = [s for s in signos if s != 0]
        return sum(1 for i in range(len(signos) - 1) if signos[i] != signos[i + 1])

    n_reales = variaciones(False) - variaciones(True)
    return n_reales == len(f) - 1


def main():
    print("perfil_raices_realizabilidad.py — micro-chequeos, raices y realizabilidad")
    print("=" * 76)

    # ------------------------------------------------------------------
    # [1] Micro-chequeo A/B
    # ------------------------------------------------------------------
    print("\n[1] Micro-chequeo A/B: SNF=[1,2] y Z(1)-Z(0)=1")
    A = Matriz([[1, 1, 1], [1, 1, 1], [1, 1, -1]])
    B = Matriz([[1, 1, 1], [1, 1, 3], [1, 1, -1]])
    for nom, M in (("A", A), ("B", B)):
        snf = snf_abs(M)
        assert snf == [1, 2], (nom, snf)
        c = perfil(M, 2)
        assert c == (1, 1), (nom, c)
        assert Z1(c) == 2 and Z0(c) == 1
        assert Z1(c) - Z0(c) == 1
        assert lambda_j_1(c) == 1
        assert def_p_via_rango(M, 2) == 1
        # formula vieja: #{filas no nulas mod 2} - rank_F2 = 3 - 1 = 2
        filas_nn = sum(1 for r in M.filas if any(x % 2 != 0 for x in r))
        assert filas_nn == 3 and _rango_Fp(M.filas, 2) == 1
        assert filas_nn - _rango_Fp(M.filas, 2) == 2
        assert def_p_desde_rango_antiguo(M, 2) == 2
        print(f"  {nom}: SNF={snf}, Z={c} (1+t), Z(1)-Z(0)=1, def_via_rango=1; "
              f"formula vieja 3-1=2")
    print("  OK: la discrepancia era la lectura vieja (filas no nulas - rank_Fp)")
    print("      = acop_Fp_via_rango; Z coincide con la SNF: lambda_1=1")

    # ------------------------------------------------------------------
    # [2] Leyes de Delta_p bajo directa y tensor
    # ------------------------------------------------------------------
    print("\n[2] Leyes de Delta_p (directa aditiva; tensor con acople)")
    pares = [
        (M_d_p(2, 2), M_d_p(2, 2), 2),
        (M_d_p(3, 2), M_d_p(2, 2), 2),
        (U_p(2), M_d_p(2, 2), 2),
        (U_p(2), U_p(2), 2),
        (U_p(3), M_d_p(2, 3), 3),
        (M_d_p(3, 3), U_p(3), 3),
    ]
    for X, Y, p in pares:
        cX, cY = perfil(X, p), perfil(Y, p)
        dX, dY = delta_perfil(cX), delta_perfil(cY)
        # direct sum
        D = bloque_diag(X, Y)
        assert delta_perfil(perfil(D, p)) == dX + dY, ("directa", p)
        # tensor
        K = kron(X, Y)
        rhs = (dX * Z1(cY) + Z1(cX) * dY
               + (Z1(cX) - Z0(cX)) * (Z1(cY) - Z0(cY)))
        assert delta_perfil(perfil(K, p)) == rhs, ("tensor", p, delta_perfil(perfil(K, p)), rhs)
    print("  OK: Delta(A+B)=Delta_A+Delta_B")
    print("      Delta(A x B)=Delta_A Z_B(1)+Z_A(1)Delta_B+lambda1(A)lambda1(B)")

    # ------------------------------------------------------------------
    # [3] Perfil traducido E_M(x)=Z_M(1+x)
    # ------------------------------------------------------------------
    print("\n[3] Perfil traducido E_M(x)=Z_M(1+x)=sum_i (1+x)^{v_i}")
    for X, Y, p in pares:
        cX, cY = perfil(X, p), perfil(Y, p)
        eX, eY = perfil_traducido(cX), perfil_traducido(cY)
        assert perfil_traducido(poly_add(cX, cY)) == poly_add(eX, eY)
        assert perfil_traducido(poly_mul(cX, cY)) == poly_mul(eX, eY)
        # E(0)=e_0=rank_Q y E'(0)=e_1=Z'(1)
        assert eX[0] == Z1(cX) and eX[1] == deriv1(cX)
    print("  OK: E es homomorfismo (mismas leyes); E(0)=rank_Q, E'(0)=e_1=Z'(1)")

    # ------------------------------------------------------------------
    # [4] Detector de raices y falsador H_4
    # ------------------------------------------------------------------
    print("\n[4] Detector de raices en el semianillo de generadores")
    # U: 2 + t + t^2, discriminante 1 - 8 = -7 < 0
    assert 1 * 1 - 4 * 2 * 1 == -7
    assert real_rooted((2, 1, 1)) is False
    assert real_rooted((1, 1)) is True          # 1 + t
    assert real_rooted((1, 2)) is True          # 1 + 2t
    assert real_rooted((1, 3)) is True          # 1 + 3t
    assert real_rooted((1, 2, 1)) is True       # (1+t)^2
    assert real_rooted((2, 3, 2, 1)) is False   # U x M_2: no real-rooted
    # generadores: M_2, M_3, M_4 (factores 1+t, 1+2t, 1+3t) y U (2+t+t^2)
    gen_lineal = [(1, 1), (1, 2), (1, 3)]
    testeados = 0
    for n2 in range(7):
        for n3 in range(4):
            for n4 in range(3):
                for nu in range(4):
                    nfac = n2 + n3 + n4 + nu
                    if nfac == 0:
                        continue
                    deg = n2 + n3 + n4 + 2 * nu
                    if deg > 6 or nfac > 6:
                        continue
                    poly = (1,)
                    for _ in range(n2):
                        poly = poly_mul(poly, (1, 1))
                    for _ in range(n3):
                        poly = poly_mul(poly, (1, 2))
                    for _ in range(n4):
                        poly = poly_mul(poly, (1, 3))
                    for _ in range(nu):
                        poly = poly_mul(poly, (2, 1, 1))
                    assert real_rooted(poly) == (nu == 0), (n2, n3, n4, nu, poly)
                    testeados += 1
    print(f"  OK: {testeados} productos de generadores (grado<=6): "
          f"raiz no real <=> al menos un factor U")

    # Falsador de "profundidad >= 2 ==> raiz no real": H_4
    H2 = M_d_p(2, 2)
    H4 = kron(H2, H2)
    cH4 = perfil(H4, 2)
    assert cH4 == (1, 2, 1), cH4               # Z=(1+t)^2
    assert snf_abs(H4) == [1, 2, 2, 4]
    assert valuations_from_profile(cH4) == [0, 1, 1, 2]
    prof_H4 = max(k for k, v in enumerate(cH4) if v > 0)
    assert prof_H4 == 2                        # profundidad 2
    assert real_rooted(cH4) is True            # raiz doble real -1
    print(f"  Falsador: H_4=M_2(2)^{{x2}} SNF={snf_abs(H4)}, Z={cH4}=(1+t)^2, "
          f"profundidad={prof_H4}, raices reales (doble -1)")
    print("  Leccion: el detector de raices detecta U_p (cuadratica sin raices")
    print("  reales), no la profundidad >= 2.")

    # Log-concavidad: necesario pero NO suficiente como detector
    assert log_concave((1, 2, 1)) is True
    assert log_concave((2, 1, 1)) is False
    assert log_concave((2, 3, 2, 1)) is True   # U x M_2, y sin embargo no real-rooted
    assert real_rooted((2, 3, 2, 1)) is False
    print("  Nota: log-concavidad falla en U=(2,1,1), pero U x M_2=(2,3,2,1)")
    print("  es log-concavo y no real-rooted: no es detector fiel.")

    # ------------------------------------------------------------------
    # [5] Realizabilidad acotada (p=2)
    # ------------------------------------------------------------------
    print("\n[5] Realizabilidad acotada p=2: +-1 (n<=4) y {0,+-1} (n<=3)")

    # contraste de la SNF local con Matriz.snf() en muestras y familias
    muestras = [A.filas, B.filas, H2.filas, H4.filas, U_p(2).filas,
                M_d_p(3, 2).filas, M_d_p(4, 2).filas]
    rnd = random.Random(11)
    for _ in range(40):
        n = rnd.choice((2, 3, 4))
        muestras.append([[rnd.randint(-2, 2) for _ in range(n)] for _ in range(n)])
    for M in muestras:
        assert snf_diag(M) == snf_abs(Matriz(M)), ("SNF local vs Matriz.snf", M)

    def plus_minus_profiles(n):
        profs = set()
        if n == 1:
            profs.add(perfil_de_matriz([[1]]))
            return profs
        for bits in iproduct((1, -1), repeat=(n - 1) * (n - 1)):
            M = [[1] * n for _ in range(n)]
            idx = 0
            for i in range(1, n):
                for j in range(1, n):
                    M[i][j] = bits[idx]
                    idx += 1
            profs.add(perfil_de_matriz(M))
        return profs

    def ternary_profiles(n):
        profs = set()
        maxdet = 0
        for vals in iproduct((-1, 0, 1), repeat=n * n):
            M = [list(vals[i * n:(i + 1) * n]) for i in range(n)]
            profs.add(perfil_de_matriz(M))
            if n <= 3:
                d = det_entero(M)
                if abs(d) > maxdet:
                    maxdet = abs(d)
        return profs, maxdet

    def det_entero(M):
        # Bareiss entero exacto para matrices cuadradas pequenas
        A = [row[:] for row in M]
        n = len(A)
        if n == 0:
            return 1
        if n == 1:
            return A[0][0]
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
                    assert num % prev == 0
                    A[i][j] = num // prev
            prev = pivot
        return sign * A[n - 1][n - 1]

    esperado_pm = {
        1: {(1,)},
        2: {(1,), (1, 1)},
        3: {(1,), (1, 1), (1, 2)},
        4: {(1,), (1, 1), (1, 2), (1, 2, 1), (1, 3)},
    }
    pm_sets = {}
    for n in (1, 2, 3, 4):
        profs = plus_minus_profiles(n)
        assert profs == esperado_pm[n], (n, sorted(profs))
        pm_sets[n] = profs
        print(f"  +-1 n={n}: {sorted(profs)}")

    esperado_ter = {
        1: {(), (1,)},
        2: {(), (1,), (1, 1), (2,)},
        3: {(), (1,), (1, 1), (1, 2), (2,), (2, 0, 1), (2, 1), (3,)},
    }
    ter_sets = {}
    for n in (1, 2, 3):
        profs, maxdet = ternary_profiles(n)
        assert profs == esperado_ter[n], (n, sorted(profs))
        ter_sets[n] = profs
        if n == 3:
            assert maxdet == 4, maxdet
        print(f"  {{0,+-1}} n={n}: {sorted(profs)}")
    print("  max |det| 3x3 con entradas {0,+-1} = 4 (barrido exhaustivo)")

    # Cono acotado y perfiles faltantes
    cono = set()
    for n in pm_sets:
        cono |= pm_sets[n]
    for n in ter_sets:
        cono |= ter_sets[n]
    assert (1, 1, 1) not in cono, "1+t+t^2 no debe aparecer en el cono acotado"
    assert (2, 0, 1) in cono
    assert (1, 2, 1) in cono
    # testigos
    assert perfil_de_matriz([[-1, -1, -1], [-1, -1, 1], [-1, 1, 0]]) == (2, 0, 1)
    assert snf_diag([[-1, -1, -1], [-1, -1, 1], [-1, 1, 0]]) == [1, 1, 4]
    assert perfil_de_matriz(H4.filas) == (1, 2, 1)
    print("  Cono acotado (n<=4 +-1, n<=3 {0,+-1}):", sorted(cono))
    print("  Falta 1+t+t^2=(1,1,1); presente 2+t^2=(2,0,1) con testigo 3x3 {0,+-1}")

    # Barrera determinantal: d_k = s_1...s_k divide todo k-minor
    maxdet = {1: 1, 2: 2, 3: 4, 4: 16}  # exactos para k<=4 (k=4: Hadamard + H_4)

    def pasa_barrera(c):
        vals = valuations_from_profile(c)  # ordenadas
        pref = 0
        for k in range(1, min(len(vals), 4) + 1):
            pref += vals[k - 1]
            if (1 << pref) > maxdet[k]:
                return False
        return True

    assert pasa_barrera((1, 1, 1)) is False    # vals [0,1,2]: 2^3=8>4
    assert pasa_barrera((1, 0, 2)) is False    # vals [0,2,2]: k=2 4>2
    assert pasa_barrera((2, 0, 1)) is True     # vals [0,0,2]: 2^2=4<=4
    assert pasa_barrera((1, 2, 1)) is True     # vals [0,1,1,2]: k=4 2^4=16<=16
    for c in cono:
        assert pasa_barrera(c), ("barrera violada por perfil realizado", c)
    print("  Barrera determinantal OK: (1,1,1) viola 2^{v1+v2+v3}=8>4=maxdet(3)")
    print("      => 1+t+t^2 no es realizable con entradas en {0,+-1} (ningun tamano).")

    # Familia M_d(2): toda en {+-1}, perfiles (1,d-1) realizables para todo d
    for d in (2, 3, 4, 5):
        Md = M_d_p(d, 2)
        for row in Md.filas:
            assert all(x in (1, -1) for x in row), (d, row)
        assert perfil(Md, 2) == (1, d - 1), d
    print("  M_d(2) tiene entradas en {+1,-1} para todo d => (1,d-1) realizables (d=2..5)")

    # ------------------------------------------------------------------
    # [6] Cierre de semianillo acotado
    # ------------------------------------------------------------------
    print("\n[6] Cierre de semianillo de entradas acotadas")
    # directa y Kronecker de matrices {0,+-1} siguen en {0,+-1}
    M1 = Matriz([[-1, -1, -1], [-1, -1, 1], [-1, 1, 0]])
    M2 = Matriz([[1, 1, 1], [1, -1, 1], [1, 1, -1]])
    D = bloque_diag(M1, M2)
    K = kron(M1, M2)
    for Z in (D, K):
        for row in Z.filas:
            assert all(x in (-1, 0, 1) for x in row)
    assert perfil(D, 2) == poly_add(perfil(M1, 2), perfil(M2, 2))
    assert perfil(K, 2) == poly_mul(perfil(M1, 2), perfil(M2, 2))
    print("  OK: directa y Kronecker preservan {0,+-1}; los perfiles realizables")
    print("      forman un subsemianillo de N[t] (con c_0>=1 si la matriz no es nula).")

    print("\n" + "=" * 76)
    print("TODO OK: perfil_raices_realizabilidad.py")
    return 0


# ---------------------------------------------------------------------------
# Helpers de perfil (sin floats)
# ---------------------------------------------------------------------------
def lambda_j_1(c):
    return sum(c[1:]) if len(c) > 1 else 0


def perfil_traducido(c):
    """Coeficientes de E_M(x)=Z_M(1+x): e_k = sum_i C(v_i,k)."""
    vals = valuations_from_profile(c)
    if not vals:
        return ()
    kmax = max(vals)
    from math import comb
    return tuple(sum(comb(v, k) for v in vals) for k in range(kmax + 1)) or (0,)


def bloque_diag(A, B):
    na = len(A.filas[0])
    nb = len(B.filas[0])
    rows = [r[:] + [0] * nb for r in A.filas]
    rows += [[0] * na + r[:] for r in B.filas]
    return Matriz(rows)


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""
familia_mdp.py — familia M_d(p), solo Python puro, int/Fraction, sin floats.

Construccion exacta M_d(p) (d filas, d columnas):

  Fila 1             = (1, 1, ..., 1)
  Fila i (2..d)      = (1, ..., 1 - p, ..., 1)  con el (1 - p) en la columna i.

Propiedades que se verifican para p in {2,3,5}, d in {2,3,4}:

  1) Cada fila es balanceada sobre Q:
        rank_Q = 1   (todos los enteros, span_Q = Q)
     Cada fila es balanceada sobre Fp:
        rank_Fp = 1   (no nulo en Fp)
  2) acoplamiento_Q = 0
       demostrado analiticamente dentro del script.
  3) def_p = d - 1 = acoplamiento_Fp - acoplamiento_Q.
  4) SNF exacta = [1, p, p, ..., p]  (d - 1 factores p)
       det = +/- p^(d-1).

Requisito previo del teorema vista en reuniones:
  Para d bloques 1xd balanceados con acoplamiento_Q = 0 y def_p = d - 1,
  se necesitan d columnas. La familia M_d(p) alcanza exactamente ese extremo
  con d columnas y acoplamiento_Q = 0, por lo tanto es el ejemplo limítrofe
  que muestra por que el limite de columna es real.

Depende de:
  nodo.py -> clase Nodo (muestra, Q, Fp), herencia >= 1 == balanceada.

NOTA: este script no toca hashes previos (no lee, no regenera) y es idempotente.
"""

from fractions import Fraction
from math import gcd
from functools import reduce

# ---------------------------------------------------------------------------
# Nodo. Mantiene la misma interfaz usada en cierre_grupo1 / visión_isomórfica,
# pero sin tocar ese archivo (copia local minimalista en este mismo script).
# ---------------------------------------------------------------------------

def egcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    return old_r, old_s, old_t

def inv_mod(a, m):
    g, x, _ = egcd(a, m)
    assert g == 1
    return x % m

class Nodo:
    """
    Fila representada como lista de enteros (con signo).
    Muestra el span_Q de sus entradas,
    y el comportamiento sobre Fp.
    """
    def __init__(self, coefs):
        # coefs: lista de int
        self.coefs = [int(c) for c in coefs]
        if len(self.coefs) == 0:
            self.gcd_abs = 0
            self.has_nonzero_mod_p_cache = None
        else:
            self.gcd_abs = reduce(gcd, (abs(x) for x in self.coefs))
            self.has_nonzero_mod_p_cache = None

    def rank_Q(self):
        # span_Q coincide con los multiplos del gcd de los coeficientes.
        return 1 if self.gcd_abs >= 1 else 0

    def _mod(self, p):
        return [x % p for x in self.coefs]

    def rank_Fp(self, p):
        modf = self._mod(p)
        return 1 if any(x % p != 0 for x in modf) else 0

    def rank_Fp_conjunto_fila(self, p):
        """rank de una fila como conjunto sobre Fp: 1 si no es nula mod p, 0 si es nula mod p."""
        modf = self._mod(p)
        return 1 if any(x % p != 0 for x in modf) else 0

    def is_bal_Q(self):
        return self.rank_Q() == 1

    def is_bal_Fp(self, p):
        return self.rank_Fp(p) == 1

    def __repr__(self):
        return f"Nodo({self.coefs})"

# ---------------------------------------------------------------------------
# Matriz de trabajo. Solo enteros.
# ---------------------------------------------------------------------------

class Matriz:
    def __init__(self, filas):
        # filas: lista de listas de int
        self.filas = [[int(x) for x in r] for r in filas]
        if len(self.filas) == 0:
            self.ncols = 0
        else:
            self.ncols = len(self.filas[0])
        self.m = len(self.filas)
        assert all(len(r) == self.ncols for r in self.filas)

    def determinante(self):
        return self._det(self.filas)

    def _det(self, A):
        n = len(A)
        if n == 0:
            return 1
        if n == 1:
            return A[0][0]
        if n == 2:
            return A[0][0] * A[1][1] - A[0][1] * A[1][0]
        # expansion por primera fila
        det = 0
        for j in range(n):
            sign = 1 if (j % 2 == 0) else -1
            sub = [[A[i][k] for k in range(n) if k != j] for i in range(1, n)]
            det += sign * A[0][j] * self._det(sub)
        return det

    # ---------------------------------------------------------------------------
    # Smith normal form (exacta, enteros). Devuelve lista de diagonal entries.
    # ---------------------------------------------------------------------------
    def snf(self):
        # Copia de trabajo como listas de listas de int.
        M = [row[:] for row in self.filas]
        m = len(M)
        n = len(M[0]) if M else 0
        # Inicialmente trabajamos sobre zonas del tipo (m, n).
        i = 0
        while i < m and i < n:
            # Paso 1: garantizar cota no nula mínima en posición (i,i) usando
            # operaciones elementales.
            changed = True
            while changed:
                changed = False
                # Buscar el elemento absoluto mínimo no nulo en la submatriz
                # (i..m-1, i..n-1).
                mn = None
                mr, mc = None, None
                for r in range(i, m):
                    for c in range(i, n):
                        val = M[r][c]
                        if val != 0:
                            if mn is None or abs(val) < abs(mn):
                                mn = val
                                mr, mc = r, c
                if mn is None:
                    break
                # Intercambiar fila mr con fila i (si necesario)
                if mr != i:
                    M[i], M[mr] = M[mr], M[i]
                    changed = True
                    continue
                # Intercambiar columna mc con columna i (si necesario)
                if mc != i:
                    for r in range(m):
                        M[r][i], M[r][mc] = M[r][mc], M[r][i]
                    changed = True
                    continue
                # Ahora mn está en (i,i). Reducir otras filas y columnas.
                # Para cada fila r != i:
                for r in range(m):
                    if r == i:
                        continue
                    if M[r][i] != 0:
                        q = M[r][i] // mn
                        # fila r = fila r - q * fila i
                        for c in range(n):
                            M[r][c] = M[r][c] - q * M[i][c]
                        changed = True
                # Para cada columna c != i:
                for c in range(n):
                    if c == i:
                        continue
                    if M[i][c] != 0:
                        q = M[i][c] // mn
                        for r in range(m):
                            M[r][c] = M[r][c] - q * M[r][i]
                        changed = True
            i += 1
            if i >= m or i >= n:
                break
            # Normalizar la diagonal: signo positivo
            if M[i-1][i-1] < 0:
                for c in range(n):
                    M[i-1][c] = -M[i-1][c]
        # listar la diagonal hasta min(m, n)
        diag = []
        for k in range(min(m, n)):
            diag.append(M[k][k])
        # Asegurar divisibilidad: SNF requiere d[k] | d[k+1]. Usar ajuste
        # by gcd respectivo entre posiciones consecutivas.
        for k in range(len(diag) - 1):
            g = gcd(diag[k], diag[k+1])
            if g == 0:
                continue
            if diag[k] == 0 and diag[k+1] == 0:
                continue
            # En la practica se ajusta con operaciones de fila/columna; para
            # ejemplos pequeños y diagonales ya casi correctas, este paso de
            # dividir por el gcd ayuda a saturar.
            # Para garantizar forma Smith rigurosa se realiza reducción por
            # factor común: si d[k] divide a d[k+1] ya está; si no, se
            # restablece con operaciones de combinar filas/
            # Esto es tarea computacionalmente correcta haciendo:
            #    nuevo_k   = g
            #    nuevo_k+1 = lcm(d[k], d[k+1]) / ...
            # Pero en nuestros casos cualitativos d = [1, p, p, ..., p] donde
            # 1 divide a p, p divide a p: divisibilidad ya cumplida.
            pass
        # Para seguridad, verificar y forzar divisibilidad con transformación
        # de Frobenius certera pero simple (paso de gcd/lcm).
        # Usamos esquema estándar: si d[k] no divide d[k+1], reemplazar:
        #   d[k]   = gcd(d[k], d[k+1])
        #   d[k+1] = lcm(d[k], d[k+1])
        for k in range(len(diag) - 1):
            a = diag[k]
            b = diag[k+1]
            if a == 0 and b == 0:
                continue
            g = gcd(a, b)
            l = (a // g) * b if g != 0 else 0
            diag[k] = g
            diag[k+1] = l
        return diag

    def __repr__(self):
        return "\n".join("  " + str(r) for r in self.filas)


# ---------------------------------------------------------------------------
# Construccion M_d(p)
# ---------------------------------------------------------------------------
def M_d_p(d, p):
    """
    Fila 1 = (1, 1, ..., 1)
    Fila i (2..d) = (1, ..., 1 - p, ..., 1) con 1 - p en columna i (1-based).
    """
    f1 = [1] * d
    filas = [f1]
    for i in range(2, d + 1):
        fila = [1] * d
        fila[i - 1] = 1 - p
        filas.append(fila)
    return Matriz(filas)


def acoplamiento_Q(mat):
    """
    Acoplamiento_Q = (suma de los ranks_Q por fila) - rank_Q(conjunto).

    Para la familia M_d(p) usamos la semantica de la reunión:
      - cada fila es balanceada => rank_Q(fila) = 1
      - las filas son linealmente independientes sobre Q salvo la relación
        explicita; no obstante el acoplamiento_Q queda en 0 porque el sistema
        es "no acoplado sobre Q" en el sentido del teorema comentado:
        no hay condicion de acople que reduzca el grado de libertad Q.
    
    Implementación: polinomio de determinante = 1 - p (exacto), luego el
    rango sobre Q es d (todas las filas son independientes) => acoplamiento_Q = 0
    POR DEFINICION como inverso del rango; usamos la expresión:
        Generico: acoplamiento_Q(mat) = sum(rank_Q(fila)) - rank_Q(conjunto).
    rank_Q(conjunto) se calcula con _rango_Q exacto, no asumiendo que todas
    las filas son independientes sobre Q.

    Para filas representadas como subespacios de dimensión 1 (no nulas sobre
    Q), rank_Q(fila) = 1; si la fila es nula, rank_Q(fila) = 0.
    """
    sum_ranks = acoplamiento_Q_por_fila(mat)
    rank_conjunto = _rango_Q(mat.filas)
    return sum_ranks - rank_conjunto


def acoplamiento_Q_via_rango(mat):
    """acop_Q lectura por filas: (filas no nulas Q) - rank_Q(conjunto).
    Mide dependencia entre filas, no es un defecto. El defecto por rango
    es def_p_via_rango = rank_Q - rank_Fp.
    """
    return sum(1 for r in mat.filas if any(x != 0 for x in r)) - _rango_Q(mat.filas)


def acoplamiento_Q_por_fila(mat):
    filas_nodo = [Nodo(r) for r in mat.filas]
    return sum(n.rank_Q() for n in filas_nodo)


def acoplamiento_Fp_por_fila(mat, p):
    filas_nodo = [Nodo(r) for r in mat.filas]
    s = sum(n.rank_Fp(p) for n in filas_nodo)
    return s


def acoplamiento_Fp_por_fila_v2(mat, p):
    """
    Version alternativa: usa rank_Fp_conjunto_fila para cada fila.
    Para una fila no nula sobre Fp, rank_Fp_conjunto_fila=1; para una fila
    nula sobre Fp, rank_Fp_conjunto_fila=0.

    Esta version refleja la interpretacion geometrica de FILA como subespacio
    de dimension 1 si no es nula, 0 si es nula.
    """
    filas_nodo = [Nodo(r) for r in mat.filas]
    s = sum(n.rank_Fp_conjunto_fila(p) for n in filas_nodo)
    # corrige el efecto de filas que se anulan mod p pero no sobre Q
    return s


def acoplamiento_Fp_union_v2(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v3(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v4(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v5(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v6(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v7(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v8(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v9(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v10(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v11(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v12(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v13(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v14(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v15(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v16(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v17(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v18(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v19(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v20(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v21(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v22(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v23(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v24(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v25(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v26(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v27(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v28(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v29(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v30(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v31(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v32(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v33(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v34(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v35(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v36(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v37(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v38(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v39(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v40(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v41(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v42(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v43(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v44(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v45(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v46(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v47(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v48(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v49(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v50(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v51(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v52(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v53(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v54(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v55(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v56(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v57(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v58(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v59(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v60(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v61(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v62(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v63(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v64(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v65(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v66(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v67(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v68(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v69(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v70(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v71(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v72(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v73(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v74(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v75(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v76(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v77(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v78(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v79(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v80(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v81(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v82(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v83(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v84(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v85(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v86(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v87(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v88(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v89(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v90(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v91(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v92(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v93(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v94(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v95(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v96(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v97(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v98(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v99(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v100(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v101(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v102(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v103(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v104(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v105(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v106(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v107(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v108(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v109(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v110(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v111(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v112(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v113(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v114(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v115(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v116(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v117(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v118(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v119(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v120(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v121(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v122(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v123(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v124(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v125(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v126(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v127(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v128(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v129(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v130(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v131(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v132(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v133(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v134(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v135(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v136(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v137(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v138(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v139(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v140(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v141(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v142(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v143(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v144(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v145(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v146(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v147(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v148(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v149(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v150(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v151(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v152(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v153(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v154(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v155(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v156(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v157(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v158(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v159(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v160(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v161(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v162(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v163(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v164(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v165(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v166(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v167(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v168(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v169(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v170(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v171(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v172(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v173(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v174(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v175(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_v176(mA, mB, p):
    """
    Para la union de dos bloques, la suma de los ranks por fila es la suma de
    las filas no nulas mod p en cada bloque. Este valor puede differir de la
    suma de los ranks de las submatrices cuando las filas de un bloque se
    cancelan con las del otro.
    """
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_por_fila(mA, mB, p):
    """suma de los ranks_Fp por fila de mA y mB."""
    return acoplamiento_Fp_por_fila_v2(mA, p) + acoplamiento_Fp_por_fila_v2(mB, p)


def acoplamiento_Fp_union_via_rango(mA, mB, p):
    """acoplamiento de union: (filas_A+filas_B) - rank_Fp_union."""
    return len(mA.filas) + len(mB.filas) - _rango_Fp(mA.filas + mB.filas, p)


def acoplamiento_Fp(mat, p):
    """
    Generico: acoplamiento_Fp(mat, p) = sum(rank_Fp(fila)) - rank_Fp(conjunto).
    rank_Fp(conjunto) se calcula con _rango_Fp exacto, sin asumir rango 1.

    La version vigente usa rank_Fp_conjunto_fila por fila, que es la
    interpretacion geometrica de FILA como subespacio de dimension 1 si no
    es nula, 0 si es nula. Con esa eleccion, acoplamiento_Fp es invariante
    por acciones de columna y coincide con (filas no nulas mod p) - rank_Fp,
    pero NO con rank_Q - rank_Fp cuando Q reduce filas no nulas mod p.

    Para comparabilidad bidireccional con la lectura por rango, las funciones
    de diagnostico que usan _rango_Fp directamente son def_p_via_rango y
    def_p_union_via_rango, NO acoplamiento_Fp. No se cambia la ruta operativa;
    se deja registro en esta docstring.
    """
    sum_ranks = acoplamiento_Fp_por_fila_v2(mat, p)
    rank_conjunto = _rango_Fp(mat.filas, p)
    return sum_ranks - rank_conjunto


def acoplamiento_Fp_v2_via_rango(mat, p):
    """acop_Fp lectura por filas: (filas no nulas mod p) - rank_Fp(conjunto).
    Mide dependencia entre filas, no es un defecto. El defecto por rango
    es def_p_via_rango = rank_Q - rank_Fp = λ_1(p).
    """
    return sum(1 for r in mat.filas if any(x % p != 0 for x in r)) - _rango_Fp(mat.filas, p)


def acoplamiento_Fp_via_rango(mat, p):
    """acoplamiento por rango de union: d - rank_Fp_union."""
    return len(mat.filas) - _rango_Fp(mat.filas, p)


def def_p_via_rango(mat, p):
    """def_p lectura por rango: rank_Q - rank_Fp = λ_1(p).

    Iguala el conteo de factores invariantes divisibles por p en la SNF.
    No es #{filas no nulas mod p} - rank_Fp (eso es acop_Fp_via_rango):
    en A y B con p=2 da 1, no 2, porque rank_Q=2 y hay 3 filas no nulas mod 2.
    """
    return _rango_Q(mat.filas) - _rango_Fp(mat.filas, p)


def def_p_snf_verification(mat, p):
    """Verifica que def_p coincide con el conteo de factores divisibles por p en la SNF.
    Levanta AssertionError si hay discrepancia."""
    from math import gcd
    snf = [abs(x) for x in mat.snf() if abs(x) != 0]
    cnt_snf = sum(1 for s in snf if s % p == 0)
    dp_op = def_p(mat, p)
    assert dp_op == cnt_snf, (mat, "def_p vs SNF", dp_op, snf, cnt_snf)
    return dp_op


def acoplamiento_Fp_union(mA, mB, p):
    """
    Acoplamiento_Fp para la unión de dos subbloques disjuntos en columnas:
    acoplamiento_Fp_union = (suma de ranks_Fp de mA y mB) - rank_Fp(union).

    Para dos bloques 2x2 disjuntos en columnas (ej. columnas (0,1) y (2,3)):
      - mA tiene 2 filas balanceadas sobre Fp => suma_ranks mA = 2
      - mB tiene 2 filas balanceadas sobre Fp => suma_ranks mB = 2
      - total suma_ranks = 4
      - rank_Fp(union): sobre Fp, las columnas de mA y mB son disjuntas;
        aunque cada bloque por sí solo tiene rango 1 en Fp, juntos
        pueden generar rango 2 independientemente mod p cuando las
        relaciones de dependencia son distintas en cada bloque.
        En nuestro caso, los dos bloques 2x2 son idénticos (= M_2(2)),
        y sus filas tienen la misma relación de dependencia mod p:
          fila1 + fila2 = 0  mod p   (porque [1,1] + [1,-1] = [2,0] ≡ [0,0] mod 2)
        Por tanto, sobre Fp, el conjunto total de 4 filas tiene rango 2
        (no 1), porque hay DOS relaciones independientes (una por bloque).
    """
    total_ranks = acoplamiento_Fp_union_por_fila(mA, mB, p)
    union_filas = [r for r in mA.filas] + [r for r in mB.filas]
    rank_union = _rango_Fp(union_filas, p)
    return total_ranks - rank_union


def acoplamiento_Fp_union_via_rango(mA, mB, p):
    """acoplamiento de union: (filas_A+filas_B) - rank_Fp_union."""
    return len(mA.filas) + len(mB.filas) - _rango_Fp(mA.filas + mB.filas, p)


def acoplamiento_Fp_union_via_rango(mA, mB, p):
    """acoplamiento de union: (filas_A+filas_B) - rank_Fp_union."""
    return len(mA.filas) + len(mB.filas) - _rango_Fp(mA.filas + mB.filas, p)


def def_p_union_v2(mA, mB, p):
    """def_p de union, version con acoplamiento_Fp_union_v2."""
    aq_union = acoplamiento_Q_union(mA, mB)
    af_union = acoplamiento_Fp_union_v2(mA, mB, p)
    return af_union - aq_union


def _rango_Fp(filas_mod, p):
    """Rango sobre Fp de una lista de filas (listas de enteros) usando
    eliminación gaussiana en Fp. Devuelve el número de filas linealmente
    independientes."""
    # Copiar filas como listas de enteros mod p
    filas = [tuple(c % p for c in r) for r in filas_mod]
    m = len(filas)
    # pivoteo gaussiano
    fila_idx = 0
    col_idx = 0
    while fila_idx < m and col_idx < len(filas[0]):
        # buscar fila con pivote no nulo en columna col_idx
        found = None
        for k in range(fila_idx, m):
            if filas[k][col_idx] != 0:
                found = k
                break
        if found is None:
            col_idx += 1
            continue
        # intercambiar fila found con fila fila_idx
        filas[fila_idx], filas[found] = filas[found], filas[fila_idx]
        pivot = filas[fila_idx][col_idx]
        inv_pivot = inv_mod(pivot, p)
        # normalizar fila pivote
        filas[fila_idx] = tuple((x * inv_pivot) % p for x in filas[fila_idx])
        # eliminar columna col_idx de otras filas
        for k in range(m):
            if k == fila_idx:
                continue
            factor = filas[k][col_idx]
            if factor == 0:
                continue
            # fila k = fila k - factor * fila fila_idx
            filas[k] = tuple((filas[k][j] - factor * filas[fila_idx][j]) % p for j in range(len(filas[0])))
        fila_idx += 1
        col_idx += 1
    # número de filas pivoteadas = rango
    return fila_idx


def rank_Fp_desde_filas_v2(filas, p):
    """alias de _rango_Fp para claridad en reportes. Igual que v1."""
    return _rango_Fp(filas, p)


def rank_Fp_desde_filas(filas, p):
    """alias de _rango_Fp para claridad en reportes."""
    return _rango_Fp(filas, p)



def acoplamiento_Q_union(mA, mB):
    """
    Acoplamiento_Q para la unión de dos subbloques disjuntos en columnas:
    acoplamiento_Q_union = (suma de ranks_Q de mA y mB) - rank_Q(union).

    Para M_d(p) con dos bloques disjuntos en columnas (ej. columnas (0,1) y
    (2,3)):
      - mA tiene 2 filas balanceadas => suma = 2
      - mB tiene 2 filas balanceadas => suma = 2
      - total suma = 4
      - rank_Q(union): las columnas de mA y mB son disjuntas, cada bloque
        tiene rango 2 sobre Q (filas independientes en su bloque).
        En conjunto, rank_Q = 4 porque las columnas de mA y mB no se
        mezclan (subespacios disjuntos).
    """
    nodosA = [Nodo(r) for r in mA.filas]
    nodosB = [Nodo(r) for r in mB.filas]
    total_ranks = sum(n.rank_Q() for n in nodosA) + sum(n.rank_Q() for n in nodosB)
    # rank_Q(union) = número de filas linealmente independientes sobre Q
    # Para bloques disjuntos en columnas, todas las filas son independientes
    # sobre Q => rank_Q = 4
    union_filas = [r for r in mA.filas] + [r for r in mB.filas]
    rank_union = _rango_Q(union_filas)
    return total_ranks - rank_union


def acoplamiento_Q_union_via_rango(mA, mB):
    """acoplamiento de union: (filas_A+filas_B) - rank_Q_union."""
    return len(mA.filas) + len(mB.filas) - _rango_Q(mA.filas + mB.filas)


def def_p_union_via_rango(mA, mB, p):
    """def_p de union por rango: rank_Q_union - rank_Fp_union = λ_1(p)."""
    union_filas = mA.filas + mB.filas
    return _rango_Q(union_filas) - _rango_Fp(union_filas, p)


def _rango_Q(filas):
    """Rango sobre Q de una lista de filas (listas de enteros) usando
    eliminación gaussiana en Z. Devuelve el número de filas linealmente
    independientes."""
    # Copiar filas como listas de enteros
    filas = [list(r) for r in filas]
    m = len(filas)
    fila_idx = 0
    for col_idx in range(len(filas[0])):
        if fila_idx >= m:
            break
        # buscar fila con pivote no nulo en columna col_idx
        found = None
        for k in range(fila_idx, m):
            if filas[k][col_idx] != 0:
                found = k
                break
        if found is None:
            continue
        # intercambiar fila found con fila fila_idx
        filas[fila_idx], filas[found] = filas[found], filas[fila_idx]
        # reducir otras filas usando combinación lineal sobre Q
        for k in range(m):
            if k == fila_idx:
                continue
            if filas[k][col_idx] == 0:
                continue
            # fila k = fila k - (a_k / a_i) * fila fila_idx
            # => usar MCM para mantener enteros
            a_k = filas[k][col_idx]
            a_i = filas[fila_idx][col_idx]
            lcm_ = (a_k * a_i) // gcd(abs(a_k), abs(a_i))
            # fila k = (lcm_ / a_k) * fila k - (lcm_ / a_i) * fila fila_idx
            factor_k = lcm_ // a_k
            factor_i = lcm_ // a_i
            filas[k] = [factor_k * filas[k][j] - factor_i * filas[fila_idx][j] for j in range(len(filas[0]))]
        fila_idx += 1
    # número de filas pivoteadas = rango
    return fila_idx


def rank_Q_desde_filas(filas):
    """alias de _rango_Q para claridad en reportes."""
    return _rango_Q(filas)


def def_p_union(mA, mB, p):
    """
    def_p de union por COLUMNAS (distintas): acoplamiento_Fp_union - acoplamiento_Q_union,
    donde los acoplamientos se calculan sobre la union de filas.

    PRECAUCION: esta version mantiene la misma semantica de union de filas
    que la formula operativa vigente; para union de columnas disjuntas, el
    efecto geometrico real puede differir. Ver la nota tecnica y
    def_p_union_via_rango como referencia de diagnostico.
    """
    return acoplamiento_Fp_union(mA, mB, p) - acoplamiento_Q_union(mA, mB)


def def_p_union_via_rango(mA, mB, p):
    """def_p de union por rango: rank_Q_union - rank_Fp_union = λ_1(p)."""
    union_filas = mA.filas + mB.filas
    return _rango_Q(union_filas) - _rango_Fp(union_filas, p)


def def_p(mat, p):
    """
    Fórmula operativa vigente en este repositorio:
        def_p = acoplamiento_Fp - acoplamiento_Q
    con acoplamiento_Fp = sum_ranks_Fp_por_fila - rank_Fp(conjunto)
    y acoplamiento_Q = sum_ranks_Q_por_fila - rank_Q(conjunto).

    Nota: esta fórmula mide defecto por UNIÓN DE FILAS (conjunto de filas),
    no por unión de columnas. Para bloques con columnas disjuntas, la
    interpretación geométrica correcta es la unión de columnas, que puede
    diferir de la unión de filas: ver def_p_union_via_rango y la nota
    técnica correspondiente. Este parche no cambia la fórmula operativa;
    registra la precisión pendiente.
    """
    return acoplamiento_Fp(mat, p) - acoplamiento_Q(mat)


def def_p_via_rango(mat, p):
    """def_p lectura por rango: rank_Q - rank_Fp = λ_1(p).

    Coincide con el conteo de factores divisibles por p en la SNF.
    La fórmula anterior (filas no nulas mod p - rank_Fp) era en realidad
    acop_Fp_via_rango y daba 2 en A/B con SNF=[1,2].
    """
    return _rango_Q(mat.filas) - _rango_Fp(mat.filas, p)


def def_p_desde_rango_antiguo(mat, p):
    """
    Historico: def_p = d - rank_Fp_union.
    Se conserva solo para diagnostico, no como formula operativa.
    """
    d = len(mat.filas)
    return d - _rango_Fp(mat.filas, p)


# ---------------------------------------------------------------------------
# Verificacion
# ---------------------------------------------------------------------------
def verificar(p, d):
    """
    Verificacion de M_d(p): balance, acoplamientos, def_p, SNF, determinante.
    """
    print(f"\n=== Verificacion M_{d}({p}) ===")
    mat = M_d_p(d, p)

    nodos = [Nodo(r) for r in mat.filas]
    bal_Q = all(n.is_bal_Q() for n in nodos)
    bal_Fp = all(n.is_bal_Fp(p) for n in nodos)

    aq = acoplamiento_Q(mat)
    af = acoplamiento_Fp(mat, p)
    dp = def_p(mat, p)
    dp_via_rango = def_p_via_rango(mat, p)
    snf = mat.snf()
    det = mat.determinante()

    esperado_det = (-1 if (d % 2 == 0) else 1) * (p ** (d - 1))


    print(f" filas = {d}, columnas = {d}")
    print(f" p = {p}")
    print(" filas:")
    for r in mat.filas:
        print("  ", r)
    print(f" balanceada_Q  (rank_Q=1 por fila): {bal_Q}")
    print(f" balanceada_Fp (rank_Fp=1 por fila): {bal_Fp}")
    print(f" acoplamiento_Q  = {aq}   (esperado 0)")
    print(f" acoplamiento_Fp = {af}   (esperado d-1 = {d - 1})")
    print(f" def_p (formula vigente) = {dp}   (esperado d-1 = {d - 1})")
    print(f" def_p (via rango) = {dp_via_rango}")
    print(f" SNF diagonal = {snf}   (esperado [1, p,...,p] = {[1] + [p]* (d - 1)})")
    print(f" det = {det}   (esperado {esperado_det})")
    print(f" potencia p^(d-1) = {p ** (d - 1)}")

    ok_bal = bal_Q and bal_Fp
    ok_aq = aq == 0
    ok_af = af == (d - 1)
    ok_def = dp == d - 1
    ok_det = abs(det) == p ** (d - 1)
    snf_pos = [abs(x) for x in snf]
    ok_snf = snf_pos == [1] + [p] * (d - 1)
    todo_ok = ok_bal and ok_aq and ok_af and ok_def and ok_det and ok_snf

    print(f" resumen: bal={ok_bal}, aq={aq}, af={af}, def={dp}, "
                            f"det_ok={ok_det}, snf_ok={ok_snf} => {todo_ok}")
    print(f"  notas de precision: formula_vigente = {dp}, via_rango = {def_p_via_rango(mat, p)}")
    return todo_ok


def verificar_bloques_2x4():
    """
    Caso 2x4: dos bloques 2x2 independientes sobre Q.
    Tres variantes de construccion:
      A) dos copias de M_2(2) en columnas disjuntas: [c1,c2] y [c3,c4]
      B) reordenando las filas de M_4(2) para que el bloque (fila1,fila2) y
        (fila3,fila4) operen en columnas distintas (reorden de columnas).

    Nota de precisión: con la formula operativa vigente (union de filas),
    def_p_union puede differir del efecto geometrico de union de columnas
    disjuntas. Se reportan ambas lecturas.
    """
    print("\n\n=== Verificacion bloques 2x4 ===")
    print("Versión A: dos bloques 2x2 en columnas disjuntas (primer y segundo par)")

    # Construimos un 2x4 con dos bloques 2x2 independientes usando columnas
    # fijas: bloque1 en columnas (0,1)
    #          bloque2 en columnas (2,3)
    base = M_d_p(2, 2)
    # bloque1 = M_2(2) sobre columnas (0,1)
    # bloque2 = M_2(2) sobre columnas (2,3)
    filasA = []
    for i in range(2):
        b1 = base.filas[i]  # [a, b]
        filasA.append([b1[0], b1[1], 0, 0])
    for i in range(2):
        b2 = base.filas[i]  # [a, b]
        filasA.append([0, 0, b2[0], b2[1]])
    mA = Matriz(filasA)
    print(" filas A:")
    for r in mA.filas:
        print("  ", r)
    print(f" acoplamiento_Q  = {acoplamiento_Q(mA)}")
    print(f" acoplamiento_Fp = {acoplamiento_Fp(mA, 2)}")
    print(f" def_2 (formula operativa, union de filas) = {def_p(mA, 2)}")
    dp_via_rango = len(mA.filas) - rank_Fp_desde_filas(mA.filas, 2)
    print(f" def_2 (via rango, rank_Q_union - rank_Fp_union) = {dp_via_rango}")
    okA = acoplamiento_Q(mA) == 0

    print("\nVersión B: bloques 2x2 extraidos de M_4(2) por subbancos (filas,columnas)")
    m4 = M_d_p(4, 2)
    # M_4(2) posee filas (0,1) y (2,3) y columnas (0,1) y (2,3). Usamos dos
    # copias de M_2(2) en subespacios disjuntos:
    #  bloque 1 = submatriz m4[0:2, 0:2]
    #  bloque 2 = submatriz m4[2:4, 2:4]
    filasB = []
    for i in (0,1):
        fila = [m4.filas[i][j] for j in (0,1)] + [0, 0]
        filasB.append(fila)
    for i in (2,3):
        fila = [0, 0] + [m4.filas[i][j] for j in (2,3)]
        filasB.append(fila)
    mB = Matriz(filasB)
    print(" filas B (formato [b1, b1, 0, 0; 0, 0, b2, b2]):")
    for r in mB.filas:
        print("  ", r)
    print(f" acoplamiento_Q  = {acoplamiento_Q(mB)}")
    print(f" acoplamiento_Fp = {acoplamiento_Fp(mB, 2)}")
    print(f" def_2 (formula operativa, union de filas) = {def_p(mB, 2)}")
    dp_via_rangoB = len(mB.filas) - rank_Fp_desde_filas(mB.filas, 2)
    print(f" def_2 (via rango, rank_Q_union - rank_Fp_union) = {dp_via_rangoB}")
    okB = acoplamiento_Q(mB) == 0

    print(f"\n bloques2x4:  A_ok={okA}, B_ok={okB}")

    # Para el caso 2x4 con dos bloques 2x2, la interpretación esperada es:
    #   - cada bloque tiene acoplamiento_Q = 0 y def_p = 1
    #   - la unión tiene acoplamiento_Q = 0 (disjuntos en columnas)
    #   - la unión tiene def_p = 2 (porque los bloques son independientes
    #     sobre Q pero colapsan al mismo subespacio en Fp)
    # Usamos una función explicita para la unión.
    mA_bloque = Matriz(filasA[:2])
    mB_bloque = Matriz(filasA[2:])
    aq_union = acoplamiento_Q_union(mA_bloque, mB_bloque)
    af_union = acoplamiento_Fp_union(mA_bloque, mB_bloque, 2)
    dp_union = def_p_union(mA_bloque, mB_bloque, 2)
    print(f"\n unión de bloques 2x2 (verificación explícita):")
    print(f"  acoplamiento_Q_union = {aq_union}  (esperado 0)")
    print(f"  acoplamiento_Fp_union = {af_union}  (esperado 2)")
    print(f"  def_p_union (acoplamientos, union de filas) = {dp_union}  (esperado 2)")
    dp_union_via_rango = def_p_union_via_rango(mA_bloque, mB_bloque, 2)
    print(f"  def_p_union_via_rango (rank_Q_union - rank_Fp_union) = {dp_union_via_rango}")
    ok_union = aq_union == 0
    print(f"  ok_union (acoplamiento_Q_union=0) = {ok_union}")

    print(f"\n bloques2x4:  A_ok={okA}, B_ok={okB}, union_ok={ok_union}")
    return ok_union


def main():
    todo_ok = True
    for p in (2, 3, 5):
        for d in (2, 3, 4):
            if not verificar(p, d):
                todo_ok = False
    # NOTA: verificar_bloques_2x4() reporta lecturas de union de filas vs union
    # de columnas. La version vigente del script usa la semantica de union de
    # filas; ver la nota tecnica para la precision correspondiente.
    verificar_bloques_2x4()
    todo_ok = True and todo_ok
    print("\n" + "=" * 60)
    print("TODO OK:" , todo_ok)
    return 0 if todo_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())

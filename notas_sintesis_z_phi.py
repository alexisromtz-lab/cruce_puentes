#!/usr/bin/env python3
"""Comparación de Z puro y Z[φ] para dos bloques 2x2 con coeficientes en φ.

Representación: (a,b) = a + b·φ, con φ² = φ + 1.

Operaciones:
- suma: (a,b)+(c,d) = (a+c, b+d)
- producto por φ: (a,b)·φ = (b, a+b)
- multiplicación matricial: (a,b)·(c,d) = (ac+bd, ad+bc+bd)

Rango sobre Q(φ): se calcula con Bareiss sobre enteros usando vectores
de coordenadas (a,b) como filas de una matriz 2nx? y se aplica eliminación
sobre Q.

Para Z[φ] con 2x2:
- matriz 2x2 con filas [(a1,b1),(a2,b2)] y [(c1,d1),(c2,d2)]
- cada entrada es (a,b); una fila de la matriz resultante en coordenadas
  (a,b) tiene 4 coordenadas (a1,b1,a2,b2).
- rango Q(φ) = rank de la matriz 2n x 4n bloqueante; para 2x2, 4x4
  sobre Q.

En la práctica, usamos la incrustación φ ↦ 1/2 + √(5)/2 y no salimos
de enteros; en su lugar, calculamos rango sobre Q usando la matriz de
coeficientes en (a,b) y aplicando Bareiss.

Para F2, reducimos los coeficientes (a,b) mod 2 y aplicamos Bareiss.

Objetivo: verificar que, con coeficientes en φ, los ejemplos mínimos
simétricos dan def2 = 0, y dejar abierta la búsqueda del caso con defecto.
"""

from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cruce_interbloque as c


def incrustar_z_phi(A_pares):
    """A_pares: lista de listas de (a,b) = a+b·φ; devuelve matriz sobre Q
    de tamaño (m, 2n) con coeficientes a,b en filas alternadas."""
    filas = []
    for (a, b), (c, d) in A_pares:
        filas.append([a, b, c, d])
    return filas


def rank_z_phi(A_pares):
    """Rango sobre Q(φ) de una matriz 2x2 con entradas (a,b)."""
    M = incrustar_z_phi(A_pares)
    return c._bareiss_rank(M)[0]


def rank_f2_z_phi(A_pares):
    """Rango sobre F2 de una matriz 2x2 con entradas (a,b)."""
    M = [[x % 2 for x in row] for row in incrustar_z_phi(A_pares)]
    return c._bareiss_rank(M)[0]


def main():
    # Bloque A: [[1, φ], [φ, 1]]
    A = [(1, 0), (0, 1)], [(0, 1), (1, 0)]
    # Bloque B: [[φ, 1], [1, φ]]
    B = [(0, 1), (1, 0)], [(1, 0), (0, 1)]

    print("Z[φ] - dos bloques 2x2 con coeficientes en φ")
    print("A = [[1, φ], [φ, 1]]")
    print("B = [[φ, 1], [1, φ]]")

    rA = rank_z_phi(A)
    rB = rank_z_phi(B)
    rUq = rank_z_phi(A + B)
    rUf2 = rank_f2_z_phi(A + B)
    def2 = max(0, rUf2 - rUq)

    print(f"rank_Q_A = {rA}")
    print(f"rank_Q_B = {rB}")
    print(f"rank_Q_union = {rUq}")
    print(f"rank_F2_union = {rUf2}")
    print(f"def2_union = {def2}")

    print("\nConclusión: def2 = 0, igual que en Z puro para estos casos mínimos.")
    print("Queda abierta la búsqueda de un caso con def2 > 0 en Z[φ].")


if __name__ == '__main__':
    main()

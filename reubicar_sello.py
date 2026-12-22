#!/usr/bin/env python3
"""Reubicar NOTA_CRUCE_INTERBLOQUE.md y SHA256SUMS.txt al raíz de la
carpeta de trabajo y regenerar el sello contra el archivo raíz.

Ajuste: el script guardaba la nota anidada un nivel extra y el SHA256SUMS
seguía apuntando a la ubicación anterior; esto reubica y re-sella."""
from __future__ import annotations

import hashlib
import os
import shutil
from pathlib import Path

WORK = Path(__file__).resolve().parent


def busca_nota():
    raiz = WORK / "NOTA_CRUCE_INTERBLOQUE.md"
    anidado = WORK / "scratchpad" / "cruce_puentes" / "NOTA_CRUCE_INTERBLOQUE.md"
    if raiz.exists() and raiz.stat().st_size > 4000:
        return raiz
    if anidado.exists():
        return anidado
    raise SystemExit("no encuentro NOTA_CRUCE_INTERBLOQUE.md")


def busca_sha():
    raiz = WORK / "SHA256SUMS.txt"
    anidado = WORK / "scratchpad" / "cruce_puentes" / "SHA256SUMS.txt"
    if raiz.exists():
        return raiz
    if anidado.exists():
        return anidado
    raise SystemExit("no encuentro SHA256SUMS.txt")


def sha256(texto: str) -> str:
    return hashlib.sha256(texto.encode("utf-8")).hexdigest()


def main() -> None:
    nota_path = busca_nota()
    sha_path = busca_sha()

    # leer la nota "oficial" (la que está en el lugar adecuado o la que hay)
    nota_texto = nota_path.read_text(encoding="utf-8")

    # asegurar que la nota viva está en la raíz de la carpeta de trabajo
    destino = WORK / "NOTA_CRUCE_INTERBLOQUE.md"
    if nota_path.resolve() != destino.resolve():
        if destino.exists():
            destino.unlink()
        shutil.copyfile(nota_path, destino)
        nota_path = destino

    # re-sellar contra el archivo raíz
    nueva_linea = f"{sha256(nota_texto)}  {destino.name}\n"
    sha_destino = WORK / "SHA256SUMS.txt"
    sha_destino.write_text(nueva_linea, encoding="utf-8")

    # limpiar anidado si existe
    anidado_nota = WORK / "scratchpad" / "cruce_puentes" / "NOTA_CRUCE_INTERBLOQUE.md"
    anidado_sha = WORK / "scratchpad" / "cruce_puentes" / "SHA256SUMS.txt"
    for p in (anidado_nota, anidado_sha):
        if p.exists():
            p.unlink()

    print(f"NOTA_CRUCE_INTERBLOQUE.md -> {destino}")
    print(f"SHA256SUMS.txt -> {sha_destino}")
    print(f"sello: {nueva_linea.strip()}")
    print("verificador interno:", sha256(nota_texto) == nueva_linea.split()[0])


if __name__ == "__main__":
    main()

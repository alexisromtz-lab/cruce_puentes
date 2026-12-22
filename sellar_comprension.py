#!/usr/bin/env python3
"""Sella NOTA_COMPRENSION_CORPUS.md con SHA256SUMS.txt."""
from __future__ import annotations

import hashlib
from pathlib import Path

WORK = Path(__file__).resolve().parent


def sha256(texto: str) -> str:
    return hashlib.sha256(texto.encode("utf-8")).hexdigest()


def main() -> None:
    nota_path = WORK / "NOTA_COMPRENSION_CORPUS.md"
    nota_texto = nota_path.read_text(encoding="utf-8")
    sha_line = f"{sha256(nota_texto)}  {nota_path.name}\n"
    sha_path = WORK / "SHA256_COMPRENSION.txt"
    sha_path.write_text(sha_line, encoding="utf-8")
    print(f"SHA256_COMPRENSION.txt -> {sha_path}")
    print(sha_line.strip())
    print("verificador interno:", sha256(nota_texto) == sha_line.split()[0])


if __name__ == "__main__":
    main()

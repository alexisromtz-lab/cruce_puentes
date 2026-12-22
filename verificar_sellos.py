#!/usr/bin/env python3
"""Verifica los tres sellos externos con sha256sum -c."""
import subprocess
import sys
from pathlib import Path

WORK = Path(__file__).resolve().parent

sellos = [
    ("SHA256SUMS.txt", "NOTA_CRUCE_INTERBLOQUE.md"),
    ("SHA256_UNIFICADA.txt", "NOTA_UNIFICADA_CRUCE.md"),
    ("SHA256_COMPRENSION.txt", "NOTA_COMPRENSION_CORPUS.md"),
]

def verificar(sello, nombre_archivo):
    r = subprocess.run(
        ["sha256sum", "-c", str(WORK / sello)],
        cwd=str(WORK),
        capture_output=True,
        text=True,
        timeout=10,
    )
    return r.returncode == 0, r.stdout, r.stderr

if __name__ == "__main__":
    todo_ok = True
    for sello, nombre in sellos:
        ok, out, err = verificar(sello, nombre)
        print(f"{sello}: {'OK' if ok else 'FAILED'}")
        if not ok:
            todo_ok = False
            print("  salida:")
            print(out)
            print(err)
    if todo_ok:
        print("\nTodos los sellos externos verificados: OK")
        sys.exit(0)
    else:
        print("\nERROR: alguno de los sellos externos falló")
        sys.exit(1)

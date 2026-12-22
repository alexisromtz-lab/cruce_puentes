#!/usr/bin/env python3
# buscar_2x2_balanceados.py — busca pares 2x2 balanceados con def2>0 y acoplamiento_Q=0
from cierre_grupo1 import rank_Q, rank_Fp
import itertools

def main():
    base=[[1,0],[0,1],[1,1],[1,-1],[1,2],[1,-2],[2,1],[2,-1],[2,2],[2,-2],[-1,2],[-2,1]]
    # 1) pares balanceados con drop de rango en la unión (acoplamiento_Q=0)
    found=[]
    for (a,b) in itertools.product(base,repeat=2):
        A=[a,b]
        if rank_Q(A)!=2: continue
        if rank_Fp(A,2)!=2: continue
        for (c,d) in itertools.product(base,repeat=2):
            B=[c,d]
            if A==B: continue
            if rank_Q(B)!=2: continue
            if rank_Fp(B,2)!=2: continue
            rAq=rank_Q(A); rBq=rank_Q(B)
            rUq=rank_Q(A+B)
            if rUq != rAq+rBq: continue  # acoplamiento_Q=0
            rUf=rank_Fp(A+B,2)
            def2=rUq-rUf
            if def2>0:
                found.append((A,B,def2))
                if len(found)>=24: break
        if len(found)>=24: break
    if not found:
        print("NINGUN 2x2 balanceado con acoplamiento_Q=0 y def2>0 en espacio base")
        print("ejemplo 1x2 (H2): A=[1,1] B=[1,-1] def2=1 acoplQ=0")
        return
    for f in found:
        print("A",f[0],"B",f[1],"def2",f[2])
    print("total encontrados:",len(found))

if __name__=="__main__":
    main()

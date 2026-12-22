# Usage: python3 certificate_module.py 8   (writes s8.sing), then: Singular -q s8.sing
# The printed 0 means that the rows generate the whole module over Q[h,1/h,E,E'] (E' is written F): no nonzero solution.
# Verification independante du theoreme 8.7 : systeme de Taylor complet, ecrit sans utiliser certificat.py
# f = int e^{ipv} g(u,p) dp ; L g = 1/2 U0^2 g - 1/2 d_q^2 [ e^{-2U} g(U',p-q) ]_{q=0}
# U' = -h (p-q) s(U'), U'' point = h q s(U), s(x)=(1+x)e^x, temps 0..1 (h=theta kappa^2/2)
from fractions import Fraction as Q
from math import factorial as F
import sys
N=int(sys.argv[1]); DEG=N-2                    # degre de Taylor necessaire en (u,p)
# polynomes : dict (i,j,k,l,m)->coef pour u^i p^j q^k t^l h^m, tronques a i+j<=DEG, k<=2
def add(a,b,c=1):
    r=dict(a)
    for k,v in b.items():
        w=r.get(k,0)+c*v
        if w: r[k]=w
        else: r.pop(k,None)
    return r
def mul(a,b):
    r={}
    for x,v in a.items():
        for y,w in b.items():
            k=tuple(i+j for i,j in zip(x,y))
            if k[0]+k[1]<=DEG and k[2]<=2: r[k]=r.get(k,0)+v*w
    return {k:v for k,v in r.items() if v}
one={(0,0,0,0,0):Q(1)}
def comp(c,X):                                  # sum c_n X^n (X sans terme constant)
    r={}
    for x in reversed(c): r=add(mul(r,X),one,x)
    return r
M=DEG+3
s=[Q(1,F(n))+(Q(1,F(n-1)) if n else 0) for n in range(M+1)]
e2=[Q((-2)**n,F(n)) for n in range(M+1)]
integ=lambda a:{(i,j,k,l+1,m):v/(l+1) for (i,j,k,l,m),v in a.items()}
u={(1,0,0,0,0):Q(1)}; hpq={(0,1,0,0,1):Q(1),(0,0,1,0,1):Q(-1)}; hq={(0,0,1,0,1):Q(1)}
A,B=u,u
while True:
    A2=add(u,integ(mul(hpq,comp(s,B))),-1); B2=add(u,integ(mul(hq,comp(s,A))))
    if A2==A and B2==B: break
    A,B=A2,B2
def t1(a):
    r={}
    for (i,j,k,l,m),v in a.items(): r[(i,j,k,m)]=r.get((i,j,k,m),0)+v
    return {(i,j,k,0,m):v for (i,j,k,m),v in r.items() if v}
A,B=t1(A),t1(B); W=comp(e2,A)
U0={k:v for k,v in A.items() if k[2]==0}
pot=mul(U0,U0)
du=add(B,u,-1)                                  # U'-u, d'ordre >=1 en q
# action sur le monome u^a p^b : coefficient de q^2 de W*(u+du)^a*(p-q)^b, fois -1 ; plus pot/2
def act(a,b,sg):
    G=one
    for _ in range(a): G=mulf(G,add(u,du))
    for _ in range(b): G=mulf(G,{(0,1,0,0,0):Q(1),(0,0,1,0,0):Q(-1)})
    r={}
    for k,v in mulf(W,G).items():
        if k[2]==2: r[(k[0],k[1],k[4])]=r.get((k[0],k[1],k[4]),0)-v
    for k,v in pot.items():
        z=(k[0]+a,k[1]+b,k[4]); 
        if z[0]+z[1]<=DEG: r[z]=r.get(z,0)+v/2
    return {k:v*(sg**k[2]) for k,v in r.items() if v}
# troncature : dans G le degre (u,p) peut etre > DEG avant d'etre abaisse par q ; on garde i+j<=DEG apres q^2
def mulf(a,b):
    r={}
    for x,v in a.items():
        for y,w in b.items():
            k=tuple(i+j for i,j in zip(x,y))
            if k[0]+k[1]<=DEG+2-k[2] and k[2]<=2: r[k]=r.get(k,0)+v*w
    return {k:v for k,v in r.items() if v}
idx={}
for n in range(N+1):
    for i in range(n+1): idx[(i,n-i)]=len(idx)+1
rows=[]
for sg,lam in ((1,'E'),(-1,'F')):
    eq={(i,j):{} for i in range(DEG+1) for j in range(DEG+1-i)}
    for (a,b),c in idx.items():
        for (i,j,m),v in act(a,b,sg).items():
            eq[(i,j)].setdefault(c,[]).append('(%s)*h^%d'%(v,m))
        if (a,b) in eq: eq[(a,b)].setdefault(c,[]).append('(-1)*%s'%lam)
    rows+=['+'.join('(%s)*gen(%d)'%('+'.join(t),c) for c,t in e.items()) for e in eq.values()]
n=len(idx)
with open('s%d.sing'%N,'w') as f:
    f.write('ring r=0,(t,E,F,h),(dp,C);\noption(redSB);\nmodule M=\n'+',\n'.join(rows)+';\n')
    f.write('module I=freemodule(%d);\nmodule S=std(M+(h*t-1)*I);\n'%n)
    f.write('"inconnues %d, equations %d";\n"reste de la matrice identite modulo S (0 = aucune solution pour h<>0) :";\nmodule Rr=simplify(reduce(I,S),2); size(Rr); \nif(size(Rr)>0){ideal an=std(quotient(S,I)); "annulateur :"; an; factorize(an[1]);}\nquit;\n'%(n,len(rows)))
print(n,len(rows))

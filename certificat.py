"""Certificat du theoreme "pas de solution commune a omega fixe" (note Star-Produit-Xa).
Unites 1/kappa=1, b=theta/2. Python 3 + sympy. Ecrit com9.pkl et M9.pkl dans le dossier courant.
 1. coefficients exacts de L et R en (u,p)=(0,0) ; 2. conditions de compatibilite jusqu'a l'ordre 9 ;
 3. E != E' : base de Groebner ; 4. E = E' : resultants ; 5. controle independant par le rang des jets."""
import sympy as sp, itertools, pickle, time
from sympy import QQ, ring
R,u,p,q,tau,b=ring('u,p,q,tau,b',QQ)
K=9
D=K            # degre total en (u,p,q)
def tr(f): return R.from_dict({m:c for m,c in f.items() if m[0]+m[1]+m[2]<=D and m[2]<=2})
def mul(f,g): return tr(f*g)
fac=sp.factorial
def ser(co,X):   # sum co[k] X^k, X sans terme constant
    o=R(0); P=R(1)
    for c in co: o+=P*QQ(c.p,c.q); P=mul(P,X)
    return o
ex=[sp.Rational(1)/fac(k) for k in range(D+1)]; sig=[ex[k]+(ex[k-1] if k else 0) for k in range(D+1)]; em2=[sp.Rational((-2)**k)/fac(k) for k in range(D+1)]
def integ(f): return R.from_dict({(m[0],m[1],m[2],m[3]+1,m[4]):c/(m[3]+1) for m,c in f.items()})
def at1(f):
    o={}
    for m,c in f.items(): k=(m[0],m[1],m[2],0,m[4]); o[k]=o.get(k,0)+c
    return R.from_dict({k:c for k,c in o.items() if c})
U=V=u
for _ in range(D+1): U,V=tr(u-integ(tr(b*(p-q)*ser(sig,V)))),tr(u+integ(tr(b*q*ser(sig,U))))
U,V=at1(U),at1(V); W=ser(em2,U)
def cq(f,k): return R.from_dict({(m[0],m[1],0,0,m[4]):c for m,c in f.items() if m[2]==k})
W0,W1,W2=[cq(W,k) for k in (0,1,2)]; V1,V2=cq(V,1),cq(V,2); U0=cq(U,0)
# -1/2 d_q^2[W g(V,p-q)]_0 : coefficients de g,g_u,g_p,g_uu,g_up,g_pp
m=lambda *a:__import__('functools').reduce(mul,a)
CL={(0,0):tr(U0*U0)/2-W2,(1,0):-(m(W1,V1)+m(W0,V2)),(0,1):W1,(2,0):-m(W0,V1,V1)/2,(1,1):m(W0,V1),(0,2):-W0/2}
CR={k:R.from_dict({mm:c*(-1)**mm[4] for mm,c in f.items()}) for k,f in CL.items()}
print('L :',{k:str(sum((R.from_dict({mm:c}) for mm,c in f.items() if mm[0]+mm[1]<=1),R(0))) for k,f in CL.items()})
pickle.dump([{k:dict(f) for k,f in C.items()} for C in (CL,CR)],open('com9.pkl','wb'))
# jets : inconnues g_ij=coefficient de u^i p^j ; tout exprimer par (g00,g10,g01,g02)
Kf,bb,E,F=sp.field('b,E,F',QQ)
def conds(CL,CR,bval=None):
    BB=bb if bval is None else Kf(bval)
    def coef(C,i,j):  # coefficient de u^i p^j
        return {k:sum((c*BB**mm[4] for mm,c in f.items() if mm[0]==i and mm[1]==j),Kf(0)) for k,f in C.items()}
    T={}; C0=[{(i,j):coef(C,i,j) for i in range(K-1) for j in range(K-1-i)} for C in (CL,CR)]
    basis=[(0,0),(1,0),(0,1),(0,2)]; G={bk:[Kf(int(i==n)) for i in range(4)] for n,bk in enumerate(basis)}
    out=[]
    for N in range(2,K+1):
        unk=[(i,N-i) for i in range(N+1) if (i,N-i) not in G]; rows=[]
        for C,lam in zip(C0,(E,F)):
            for i in range(N-1):
                j=N-2-i; lhs={}; rhs=[Kf(0)]*4      # coefficient u^i p^j de (C-lam)g
                for a in range(i+1):
                    for c in range(j+1):
                        for (du,dp),cc in C[(a,c)].items():
                            I,J=i-a+du,j-c+dp; w=cc*(sp.ff(I,du)*sp.ff(J,dp)).p if cc else cc
                            if not w: continue
                            if (I,J) in G: rhs=[r+w*g for r,g in zip(rhs,G[(I,J)])]
                            else: lhs[(I,J)]=lhs.get((I,J),Kf(0))+w
                rhs=[r-lam*g for r,g in zip(rhs,G[(i,j)])]; rows.append([lhs.get(k,Kf(0)) for k in unk]+rhs)
        r=0
        for c in range(len(unk)):
            pv=next(k for k in range(r,len(rows)) if rows[k][c]); rows[r],rows[pv]=rows[pv],rows[r]; iv=1/rows[r][c]; rows[r]=[x*iv for x in rows[r]]
            for k in range(len(rows)):
                if k!=r and rows[k][c]: z=rows[k][c]; rows[k]=[x-z*y for x,y in zip(rows[k],rows[r])]
            r+=1
        for c,k in enumerate(unk): G[k]=[-x for x in rows[c][len(unk):]]
        new=[x[len(unk):] for x in rows[r:]]; out.append((N,new))
    return out
if __name__=='__main__':
    t=time.time(); res=conds(CL,CR); print('temps',round(time.time()-t,1))
    M=[]
    for N,new in res:
        for r in new:
            print('ordre',N,[sp.factor(x.as_expr()) for x in r]) if N<=1 else None
            M.append([x.as_expr() for x in r])
    pickle.dump(M,open('M9.pkl','wb')); print(len(M),'conditions')

print('3. E != E\'')
b,E,F,s,d,t=sp.symbols('b E F s d t')
M0=sp.Matrix(pickle.load(open('M9.pkl','rb')))
def st(n):
    n=sp.numer(sp.together(n)); o=sp.Integer(1)
    if sp.expand(n)==0: return None
    for f,e in sp.factor_list(n)[1]:
        if f!=b: o*=f
    return sp.expand(o)
W=M0[:6,:].subs({sp.Symbol('b'):b,sp.Symbol('E'):(s+d)/2,sp.Symbol('F'):(s-d)/2},simultaneous=True).applyfunc(sp.cancel)
m4=[st(W.extract(list(r),[0,1,2,3]).det(method='berkowitz')) for r in itertools.combinations(range(6),4)]
print([sp.factor(x) for x in sp.groebner([x for x in m4 if x is not None]+[b*t-1],t,s,d,b,order='grevlex').exprs],flush=True)
print('4. E = E\'')
b,E=sp.symbols('b E'); M=sp.Matrix(pickle.load(open('M9.pkl','rb'))).subs({sp.Symbol('b'):b,sp.Symbol('E'):E,sp.Symbol('F'):E},simultaneous=True).applyfunc(sp.cancel)
def mi(r):
    n=sp.numer(sp.together(M.extract(list(r),[0,1,3]).det(method='berkowitz'))); o=sp.Integer(1)
    for f,e in sp.factor_list(n)[1]:
        if f!=b: o*=f
    return sp.Poly(sp.expand(o),E,b)
P=mi((1,4,6)); print('coefficient dominant en E :',sp.LC(P.as_expr(),E),flush=True); g=None
for r in ((1,4,11),(1,4,15),(1,6,8),(1,6,11),(1,8,11),(1,6,15)):
    if M.extract(list(r),[0,1,3]).subs({b:sp.Rational(1,5),E:sp.Rational(2,7)}).rank()<3: print(r,'nul'); continue
    Q=mi(r); R=sp.Poly(sp.resultant(P.as_expr(),Q.as_expr(),E),b); g=R if g is None else sp.gcd(g,R); print(r,Q.degree(E),'pgcd :',sp.factor_list(sp.primitive(g.as_expr())[1])[1],flush=True)

print('5. rang des jets : (ordre, equations, inconnues, rang)')
from fractions import Fraction as Q
from math import perm
CL,CR=pickle.load(open('com9.pkl','rb'))
def rank(A):
    r=0; A=[x[:] for x in A]
    for c in range(len(A[0])):
        p=next((k for k in range(r,len(A)) if A[k][c]),None)
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        for k in range(r+1,len(A)):
            if A[k][c]: z=A[k][c]/A[r][c]; A[k]=[x-z*y for x,y in zip(A[k],A[r])]
        r+=1
    return r
def full(bv,e,f,K):
    idx={k:n for n,k in enumerate((i,n-i) for n in range(K+1) for i in range(n+1))}; R=[]
    for C,l in ((CL,e),(CR,f)):
        for i in range(K-1):
            for j in range(K-1-i):
                w=[Q(0)]*len(idx); w[idx[i,j]]-=l
                for (du,dp),pol in C.items():
                    for m,c in pol.items():
                        if m[0]<=i and m[1]<=j: I,J=i-m[0]+du,j-m[1]+dp; w[idx[I,J]]+=Q(int(c.numerator),int(c.denominator))*bv**m[4]*perm(I,du)*perm(J,dp)
                R.append(w)
    return R
for v in ((Q(1,5),Q(2,7),Q(3,11)),(Q(1,5),Q(2,7),Q(2,7)),(Q(1,20),Q(1,20),Q(1,20)),(Q(1,20),Q(1,20),Q(3,20)),(Q(2),Q(-1),Q(5)),(Q(2),Q(5),Q(5))):
    print([str(x) for x in v],[(K,len(full(*v,K)),(K+1)*(K+2)//2,rank(full(*v,K))) for K in (5,6,7,8)],flush=True)

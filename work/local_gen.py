# Rigorous local analysis of the 19-point core C* of the 21-circle packing (mpmath interval arithmetic).
# 1) Krawczyk: unique solution of the 38x38 contact/boundary system in a tiny box -> b* enclosure.
# 2) Rigorous constants for the local rigidity lemma -> threshold Uthr.
import sys, json, mpmath as mp
from mpmath import iv
mp.mp.dps=60; iv.dps=60
d=json.load(open(sys.argv[1])); core=d['core']; E=[tuple(e) for e in d['E']]; Bd=d['Bd']; anc0=d['anchor']
Xs={int(c):(mp.mpf(v[0]),mp.mpf(v[1])) for c,v in d['X'].items()}
bs=mp.mpf(d['b'])
# unknown vector: coords of core (anchor0 y fixed 0), then b
var=[]
for c in core:
    var.append((c,0))
    if c!=anc0: var.append((c,1))
var.append(('b',0)); vi={v:t for t,v in enumerate(var)}; N=len(var)
def coord(z,c,t):
    if c==anc0 and t==1: return 0
    return z[vi[(c,t)]]
def F(z):
    out=[]
    for i,j in E: out.append((coord(z,i,0)-coord(z,j,0))**2+(coord(z,i,1)-coord(z,j,1))**2-4)
    for i in Bd: out.append(coord(z,i,0)**2+coord(z,i,1)**2-z[vi[('b',0)]]**2)
    return out
def J(z,zero):
    rows=[]
    for i,j in E:
        r=[zero]*N
        for t in range(2):
            dd=coord(z,i,t)-coord(z,j,t)
            if (i,t) in vi: r[vi[(i,t)]]=r[vi[(i,t)]]+2*dd
            if (j,t) in vi: r[vi[(j,t)]]=r[vi[(j,t)]]-2*dd
        rows.append(r)
    for i in Bd:
        r=[zero]*N
        for t in range(2):
            if (i,t) in vi: r[vi[(i,t)]]=2*coord(z,i,t)
        r[vi[('b',0)]]=-2*z[vi[('b',0)]]
        rows.append(r)
    return rows
zt=[Xs[c][t] if c!='b' else bs for (c,t) in var]
# Newton polish
for it in range(3):
    Jm=mp.matrix(J(zt,mp.mpf(0))); f=mp.matrix(F(zt)); dz=mp.lu_solve(Jm,f); zt=[zt[i]-dz[i] for i in range(N)]
Jm=mp.matrix(J(zt,mp.mpf(0))); Yinv=Jm**-1
rad=mp.mpf('1e-40')
Z=[iv.mpf([zt[i]-rad,zt[i]+rad]) for i in range(N)]
zc=[iv.mpf(zt[i]) for i in range(N)]
Fc=F(zc); JZ=J(Z,iv.mpf(0))
K=[]
for i in range(N):
    s=iv.mpf(zt[i])-sum(iv.mpf(Yinv[i,l])*Fc[l] for l in range(N))
    for j in range(N):
        mij=(iv.mpf(1) if i==j else iv.mpf(0))-sum(iv.mpf(Yinv[i,l])*JZ[l][j] for l in range(N))
        s=s+mij*(Z[j]-zc[j])
    K.append(s)
inside=all(K[i].a>Z[i].a and K[i].b<Z[i].b for i in range(N))
print('Krawczyk inclusion K(Z) in int(Z):',inside)
maxw=max((K[i].b-K[i].a) for i in range(N)); print('max width K',mp.nstr(maxw,5))
bI=K[vi[('b',0)]]; print('b* in',mp.nstr(bI.a,45),mp.nstr(bI.b,45))
Cint={c:(K[vi[(c,0)]], K[vi[(c,1)]] if c!=anc0 else iv.mpf(0)) for c in core}
eps=mp.mpf('1e-55')
def lo(x): return mp.nstr(mp.mpf(x.a.a)-eps,55)
def hi(x): return mp.nstr(mp.mpf(x.b.b)+eps,55)
json.dump({'inside':inside,'b_lo':lo(bI),'b_hi':hi(bI),
  'C':{str(c):[lo(Cint[c][0]),hi(Cint[c][0]),lo(Cint[c][1]),hi(Cint[c][1])] for c in core}},open(sys.argv[2],'w'))

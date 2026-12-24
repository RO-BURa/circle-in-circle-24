# Rigorous threshold Uthr for the local rigidity lemma, using interval enclosure of C* (cstar_rig.json).
import sys, json, mpmath as mp, numpy as np
from mpmath import iv
mp.mp.dps=50; iv.dps=50
d=json.load(open(sys.argv[1])); core=d['core']; E=[tuple(e) for e in d['E']]; Bd=d['Bd']
R=json.load(open(sys.argv[2])); assert R['inside']
CI={int(c):(iv.mpf([v[0],v[1]]),iv.mpf([v[2],v[3]])) for c,v in R['C'].items()}
def fl(x): return float(mp.mpf(x.mid.a))
def mag(x): return max(abs(mp.mpf(x.a.a)),abs(mp.mpf(x.b.b)))
mid={c:(fl(CI[c][0]),fl(CI[c][1])) for c in core}
rr={c:np.hypot(*mid[c]) for c in core}
inner=[c for c in core if c not in Bd]; anc=max(inner,key=lambda c:rr[c])
# rotation taking anchor to x-axis: use exact interval cos/sin of anchor direction
ax,ay=CI[anc]; an=iv.sqrt(ax*ax+ay*ay); ca=ax/an; sa=ay/an
def rot(p): x,y=p; return (ca*x+sa*y, -sa*x+ca*y)
CR={c:rot(CI[c]) for c in core}
cols=[]
for c in core:
    cols.append((c,0))
    if c!=anc: cols.append((c,1))
ci={cc:t for t,cc in enumerate(cols)}; nc=len(cols); na=len(E)+len(Bd)
Z=iv.mpf(0)
A=[[Z]*nc for _ in range(na)]
Afull=[[Z]*(2*len(core)) for _ in range(na)]; fi={}
for t,c in enumerate(core): fi[(c,0)]=2*t; fi[(c,1)]=2*t+1
for a,(i,j) in enumerate(E):
    for t in range(2):
        dd=CR[i][t]-CR[j][t]
        Afull[a][fi[(i,t)]]+=2*dd; Afull[a][fi[(j,t)]]-=2*dd
for a2,i in enumerate(Bd):
    a=len(E)+a2
    for t in range(2): Afull[a][fi[(i,t)]]=-2*CR[i][t]
for a in range(na):
    for cc,t in ci.items(): A[a][t]=Afull[a][fi[cc]]
Am=np.array([[fl(x) for x in row] for row in A])
Afm=np.array([[fl(x) for x in row] for row in Afull])
# stress: left null vector of Afull (float), make rational-ish
U_,S_,Vt=np.linalg.svd(Afm.T); w=Vt[-1]; w=w/w.sum()
assert (w>0).all()
wq=[mp.mpf(float(x)) for x in w]
W=sum(wq); wmin=min(wq)
rho=[sum(iv.mpf(wq[a])*Afull[a][col] for a in range(na)) for col in range(2*len(core))]
rho1=sum(mag(r) for r in rho)
L=np.linalg.pinv(Am)
Lq=[[mp.mpf(float(x)) for x in row] for row in L]
lam=max(sum(abs(x) for x in row) for row in Lq)
mu=mp.mpf(0)
for i in range(nc):
    s=mp.mpf(0)
    for j in range(nc):
        e=(iv.mpf(1) if i==j else iv.mpf(0))-sum(iv.mpf(Lq[i][a])*A[a][j] for a in range(na))
        s+=mag(e)
    mu=max(mu,s)
tau=(1-mu)-lam*rho1/wmin
Uthr=tau*wmin/(8*lam*W)
print('anchor',anc,'W',mp.nstr(W,10),'wmin',mp.nstr(wmin,10),'rho1',mp.nstr(rho1,5),'lambda',mp.nstr(lam,10),'mu',mp.nstr(mu,5),'tau',mp.nstr(tau,10))
print('Uthr',mp.nstr(Uthr,12))
json.dump({'anchor':anc,'Uthr':mp.nstr(Uthr*(1-mp.mpf('1e-12')),15),'wmin':str(wmin),'lambda':str(lam),'rho1':str(rho1),'mu':str(mu),'W':str(W)},open(sys.argv[3],'w'))

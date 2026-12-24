# Rigorous check that the known 21-circle packing exists with container radius 1+b* (upper bound).
import sys, json, mpmath as mp
from mpmath import iv
iv.dps=50; mp.mp.dps=50
d=json.load(open(sys.argv[1])); core=d['core']; E=[tuple(e) for e in d['E']]; Bd=d['Bd']
R=json.load(open(sys.argv[2])); b=iv.mpf([R['b_lo'],R['b_hi']])
C={int(c):(iv.mpf([v[0],v[1]]),iv.mpf([v[2],v[3]])) for c,v in R['C'].items()}
def hi(x): return mp.mpf(x.b.b)
def lo(x): return mp.mpf(x.a.a)
# rattlers: centre at origin; outer rattler in the wide gap between two boundary points
import math
ang={c: math.atan2(float(mp.mpf(C[c][1].mid.a)),float(mp.mpf(C[c][0].mid.a))) for c in core}
outs=sorted([c for c in core if c in Bd],key=lambda c:ang[c])
gaps=[((ang[outs[(i+1)%len(outs)]]-ang[outs[i]])%(2*math.pi),i) for i in range(len(outs))]
g,i=max(gaps); th=ang[outs[i]]+g/2
P=dict(C)
if len(d['rattlers'])==2 and 'n21' in sys.argv:
    P['c']=(iv.mpf(0),iv.mpf(0))
    rr=mp.mpf('4.2'); P['r']=(iv.mpf(mp.mpf(rr*mp.cos(th))),iv.mpf(mp.mpf(rr*mp.sin(th))))
else:
    # rattlers at their numerically optimised positions (same frame as the core)
    for t,i in enumerate(d['rattlers']):
        x,y=d['P0'][i]; P['rat%d'%t]=(iv.mpf(mp.mpf(repr(x))),iv.mpf(mp.mpf(repr(y))))
keys=list(P.keys()); ok=True; minslack=None
Eset=set(E)|set((j,i) for i,j in E)
for a in range(len(keys)):
    for c2 in keys[a+1:]:
        p,q=P[keys[a]],P[c2]
        d2=(p[0]-q[0])**2+(p[1]-q[1])**2
        if (keys[a],c2) in Eset: continue   # contact pairs: distance exactly 2 (C* solves the contact equations)
        if not lo(d2)>4: ok=False; print('FAIL pair',keys[a],c2,d2)
        s=lo(d2)-4; minslack=s if minslack is None or s<minslack else minslack
for c in keys:
    if c in Bd: continue
    n2=P[c][0]**2+P[c][1]**2
    if not hi(n2)<lo(b)**2: ok=False; print('FAIL norm',c)
print('all non-contact pairs have distance^2 > 4:',ok,' min slack in d^2:',mp.nstr(minslack,6))
print('upper bound R_n <= 1+b*, b* in [%s, %s]'%(R['b_lo'][:30],R['b_hi'][:30]))

import numpy as np, mpmath as mp, sys, json
mp.mp.dps=60
P=np.load(sys.argv[1]); n=len(P); OUT=sys.argv[2]
r=np.sqrt((P**2).sum(1)); b=r.max()
D=np.sqrt(((P[:,None]-P[None])**2).sum(-1))
rat=[i for i in range(n) if r[i]<b-1e-6 and not any(D[i,j]<2+1e-6 for j in range(n) if j!=i)]
core=[i for i in range(n) if i not in rat]
E=[(i,j) for a,i in enumerate(core) for j in core[a+1:] if D[i,j]<2+1e-6]
Bd=[i for i in core if r[i]>b-1e-6]
idx={c:t for t,c in enumerate(core)}
anchor=Bd[0]
# rotate so anchor on x-axis
th=np.arctan2(P[anchor,1],P[anchor,0]); Rm=np.array([[np.cos(-th),-np.sin(-th)],[np.sin(-th),np.cos(-th)]]); P=P@Rm.T
# unknowns: all core coords except y of anchor, plus b
def unpack(z):
    X={}; t=0
    for c in core:
        x=z[t]; t+=1
        if c==anchor: y=mp.mpf(0)
        else: y=z[t]; t+=1
        X[c]=(x,y)
    return X,z[t]
def F(z):
    X,bb=unpack(z); out=[]
    for i,j in E: out.append((X[i][0]-X[j][0])**2+(X[i][1]-X[j][1])**2-4)
    for i in Bd: out.append(X[i][0]**2+X[i][1]**2-bb**2)
    return out
z=[]
for c in core:
    z.append(mp.mpf(P[c,0]))
    if c!=anchor: z.append(mp.mpf(P[c,1]))
z.append(mp.mpf(b))
z=mp.matrix(z)
print(len(E),len(Bd),len(z))
for it in range(30):
    f=mp.matrix(F(z)); J=mp.jacobian(lambda *a: F(mp.matrix(a)), list(z))
    dz=mp.lu_solve(J,f); z=z-dz
    nr=mp.norm(f)
    if it%3==0 or nr<1e-50: print(it, mp.nstr(nr,5), mp.nstr(z[-1],40))
    if nr<mp.mpf(10)**-55: break
X,bb=unpack(z)
print('b*=',mp.nstr(bb,50),' R=',mp.nstr(bb+1,50))
json.dump({'b':str(bb),'core':core,'E':E,'Bd':Bd,'anchor':anchor,'X':{str(c):[str(X[c][0]),str(X[c][1])] for c in core},
           'rattlers':rat,'P0':P.tolist()},open(OUT,'w'))

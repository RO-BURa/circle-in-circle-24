import numpy as np, sys
from scipy.optimize import minimize
n=int(sys.argv[1]); trials=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 0)
iu=np.triu_indices(n,1)
def solve(x0,b0):
    z0=np.concatenate([x0.ravel(),[b0]])
    f=lambda z: z[-1]
    def g(z):
        P=z[:-1].reshape(n,2); D=((P[:,None,:]-P[None,:,:])**2).sum(-1)
        return np.concatenate([D[iu]-4, z[-1]**2-(P**2).sum(1)])
    r=minimize(f,z0,constraints=[{'type':'ineq','fun':g}],method='SLSQP',options={'maxiter':2000,'ftol':1e-15})
    return r.x
best=1e9;bestP=None
for t in range(trials):
    b0=np.sqrt(n)*1.2
    ang=rng.uniform(0,2*np.pi,n); rad=b0*np.sqrt(rng.uniform(0,1,n))
    P=np.c_[rad*np.cos(ang),rad*np.sin(ang)]
    z=solve(P,b0); P=z[:-1].reshape(n,2)
    D=np.sqrt(((P[:,None]-P[None])**2).sum(-1))+np.eye(n)*9
    mind=D.min(); b=np.sqrt((P**2).sum(1)).max()
    bb=2*b/mind  # rescale so min dist =2
    if bb<best-1e-9:
        best=bb;bestP=P*2/mind; print(t,best+1,flush=True)
np.save(f'best{n}.npy',bestP)
r=np.sqrt((bestP**2).sum(1)); a=np.arctan2(bestP[:,1],bestP[:,0])
o=np.argsort(-r)
for i in o: print(f'{r[i]:.8f} {np.degrees(a[i]):9.4f}')

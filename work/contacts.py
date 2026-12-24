import numpy as np,sys
P=np.load(sys.argv[1]); n=len(P)
r=np.sqrt((P**2).sum(1)); b=r.max(); a=np.arctan2(P[:,1],P[:,0])
o=np.lexsort((a,-np.round(r,3)))
P=P[o]; r=r[o]; a=a[o]
D=np.sqrt(((P[:,None]-P[None])**2).sum(-1))
for i in range(n):
    c=[j for j in range(n) if j!=i and D[i,j]<2+1e-6]
    print(i, f'r={r[i]:.6f} ang={np.degrees(a[i]):9.3f}', 'bd' if r[i]>b-1e-6 else '  ', c, [f'{D[i,j]-2:.1e}' for j in range(n) if j!=i and D[i,j]<2.05 and j not in c])

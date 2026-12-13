"""Portable reference solve from numerical operators. No access to MCNP, TASE or a checkpoint."""
from pathlib import Path
import argparse,csv
import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags,load_npz
from scipy.sparse.linalg import splu
p=argparse.ArgumentParser()
p.add_argument('operators',type=Path)
p.add_argument('out',type=Path)
p.add_argument('model',choices=['B0','B1'])
p.add_argument('separation',type=int,choices=[-1,0,45,90,135,180],help='-1 control, 0 single P3, otherwise pair')
p.add_argument('--reduction',choices=['full','half','mixed'],default='full')
a=p.parse_args()
r=a.operators
m=np.load(r/'loads.npz')
M=load_npz(r/('M'+a.model[1]+'.npz'))/.5
L=load_npz(r/'L.npz')
n=int(m['nodes'])
H=m['H']
def sink(j):
    return np.r_[np.zeros(n),H[j].ravel()]
ref=sink(np.zeros(8,dtype=int))
ids=np.zeros(8,dtype=int)
if a.separation>=0:ids[2]=2 if a.reduction=='half' else 1
if a.separation>0:ids[2+a.separation//45]=1 if a.reduction=='full' else 2
h=sink(ids)
base=m['state']
lu=splu((M+L+diags(h)).tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options={'SymmetricMode':True})
b=(ref-h)*base
y=np.zeros(len(base))
beta=m['beta'];decay=m['decay'];gen=m['gen'];alpha=m['alpha'];mean=m['mean'];tc=m['tc'];ring=m['ring'];F=m['force']
pk=np.r_[2750.,2750.*beta/(gen*decay),0.]
A=np.zeros((8,8))
A[0,1:7]=decay;A[1:7,0]=beta/gen;A[1:7,1:7]=-np.diag(decay);A[7,0]=1.
with a.out.open('x',newline='') as f:
    w=csv.writer(f)
    w.writerow('t_s P_W rho_pcm dmean_K contrast_K ring_change_span_K'.split()+['P%d_out_W'%k for k in range(1,9)]+[f'T{i+1}_K' for i in range(56)])
    for i in range(3601):
        if i:
            A[0,0]=(rho-beta.sum())/gen
            pk[-1]=0.
            pk=expm(A*.5)@pk
            y=lu.solve(M@y+b+.94*(2.*pk[-1]-2750.)*F)
        mu=mean@y[:n];rho=alpha*mu
        q=((h if i else ref)*(base+y))[n:].reshape(8,-1).sum(1)
        w.writerow([.5*i,pk[0],rho*1e5,mu,y[tc[:2]].mean()-y[tc[2:]].mean(),np.ptp(y[ring]),*q,*y[ring]])
print('completed',a.out.name,pk[0],mu,np.ptp(y[ring]))

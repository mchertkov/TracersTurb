"""Variation across different orderings at fixed span. Keep time-edge tests separate."""
from pathlib import Path
import numpy as np
from summary import component
from summary import writecsv
def fold(S,i,j,match=False,lo=None,hi=None):
    # Arguments in bin units. S is indexed by the crossing interval origin.
    m=int(max(i,j,0)-min(i,j,0))
    n=len(S);off=(S.shape[1]-1)//2
    a=S[:,off+i,off+j]
    b=S[:,off-i,off-j]
    if match:
        # common *earliest* bin support at each fixed span, with c in the same frame range
        p=-min(i,j,0);q=m-p
        return (a[p:n-m+p]+b[q:n-m+q]).mean()/2
    return (a[lo:hi]+b[lo:hi]).mean()/2
def main():
    z=np.load('long-B.npz')
    S=z["U"];n=len(S)
    q=component(z['means'])['odd']
    rows=[]
    for k in range(1,33):
        for j in range(k+1):
            for role,i1,i2 in [('outer',j,k),('inside',-j,k-j)]:
                value=fold(S,i1,i2)
                assert abs(value-q[32+i1,32+i2])<1e-11
                rows.append(dict(span=k,h=k*.036,j=j,fraction=j/k,role=role,odd=value,
                   aligned=fold(S,i1,i2,match=True),first=fold(S,i1,i2,hi=n//2),
                   second=fold(S,i1,i2,lo=n//2)))
    writecsv("placements",rows)
    a=[]
    for k in (4,8,12,16,24,32):
        row=dict(max_bins=k)
        ij=np.array([(i,j) for i in range(-k,k+1) for j in range(-k,k+1) if abs(j-i)<=k])
        s=np.max(np.abs(np.c_[ij,ij[:,0]-ij[:,1]]),axis=1)
        for key,match in (('crossing',False),('aligned',True)):
            v=np.array([fold(S,i,j,match=match) for i,j in ij])
            p=np.array([np.mean(v[s==j]) for j in range(k+1)])
            row[key+'_share']=np.sum(p[s]**2)/np.sum(v**2)
            row[key+'_R2']=1-np.sum((v-p[s])**2)/np.sum((v-v.mean())**2)
            row[key+'_minimum_origins']=n-k if match else n
        a.append(row)
    writecsv("timing_check",a)
if __name__=='__main__':main()

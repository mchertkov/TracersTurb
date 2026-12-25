"""Hold the bin fixed and widen only the time range. See protocol.md."""
import sys,time
from pathlib import Path
import numpy as np
from spans import lags,read,evaluate,dt,component,relative,writecsv
def measure(side):
    st=time.time()
    if side=='A':
        s,tr=read(np.arange(192),mode=1)
        F=lags(s,tr,16,threads=3,limit=33)
        np.savez_compressed('long-A.npz',F=F,tracks=tr)
    elif side=='B':
        s,tr=read(np.arange(192,384),mode=2)
        out=evaluate(s,tr,mhalf=32,b=16,ell=.1344,mode=2,step=2,threads=3)
        np.savez_compressed('long-B.npz',starts=out['starts'],U=out['series'][1],
                           means=out['means'][1],delete=out['delete'][1],tracks=tr)
    print(side,"longer",time.time()-st,flush=True)
def compare():
    a=np.load('long-A.npz')
    b=np.load('long-B.npz')
    assert len(np.intersect1d(a['tracks']//4,b['tracks']//4))==0
    # All 33-lag predictions use the same support for the first frame.
    F=a['F'][1]
    nn=len(F)-33
    D=F[:nn].mean(0);H=F[1:nn+1].mean(0)
    t=16*dt;q=np.arange(1,33)
    f=np.r_[D[1]/(4*t**3),(D[q+1]-2*D[q]+D[q-1])/(24*q*t**3)]
    p=np.r_[D[1]/(4*t**3),(D[q+1]-D[q]-H[q]+H[q-1])/(24*q*t**3)]
    i,j=np.meshgrid(np.arange(-32,33),np.arange(-32,33))
    s=np.maximum(np.maximum(abs(i),abs(j)),abs(i-j))
    K=b['means'];Ko=component(K)['odd'];Ke=K-Ko
    assert np.allclose(K,b['U'].mean(0)) and np.max(abs(K-K.T))<1e-10
    z=np.array([np.mean(K[s==k]) for k in range(33)])
    rows=[]
    for k in (2,4,8,12,16,24,32):
        h=s<=k
        x=K[h];y=Ko[h];u=Ke[h];yp=z[s[h]]
        assert len(y)==1+3*k*(k+1)
        den=np.sum((y-y.mean())**2)
        est=p[s[h]];ef=f[s[h]]
        rows.append(dict(max_bins=k,max_span=k*t,cells=len(y),n_times=len(b['starts']),
          odd_projection_share=np.sum(yp**2)/np.sum(y**2),even_share=np.sum(u**2)/np.sum(x**2),
          odd_map_R2=1-np.sum((y-yp)**2)/den,
          fixed_R2=1-np.sum((y-ef)**2)/den,shifted_R2=1-np.sum((y-est)**2)/den,
          fixed_relative_rms=relative(ef,y),shifted_relative_rms=relative(est,y),
          fixed_vs_span=relative(ef,yp),shifted_vs_span=relative(est,yp)))
    writecsv('range_control',rows)
    writecsv('long_spans',[dict(span_index=k,span=k*t,count=int(np.sum(s==k)),n_starts=nn,
        X_fixed=f[k],X_shift=p[k],U_span=z[k],SD_odd=np.std(Ko[s==k]),U_min=Ko[s==k].min(),U_max=Ko[s==k].max())
        for k in range(33)])
    print(rows[-1])
if __name__=='__main__':
    if sys.argv[1]=='table':compare()
    else:measure(sys.argv[1])

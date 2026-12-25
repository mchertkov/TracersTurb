"""Additional, exploratory test of a one-variable description of the odd part."""
from pathlib import Path
import argparse,ctypes as ct,subprocess
import numpy as np
import time
from run import read,dt
from map3 import evaluate
from summary import rms,relative,component,writecsv
W=np.array([.0672,.1344])
def lags(S,tr,b,threads=4,limit=9):
    so=Path('lags.so')
    if not so.exists() or so.stat().st_mtime<max(Path(k).stat().st_mtime for k in ("project.cpp","lags.cpp")):
        subprocess.run("c++ -O3 -std=c++17 -ffp-contract=fast -shared -fPIC -pthread lags.cpp -o lags.so".split(),check=True)
    func=ct.CDLL(str(so.resolve())).lags
    I=ct.c_int; P=ct.c_void_p; D=ct.c_double
    func.argtypes=[P,I,I,I,I,P,I,P,D,I,P];func.restype=I
    g=(tr//80).astype('int32')
    n=S.shape[1]; nf=(len(S)-1)//b+1
    x=np.zeros((len(W),nf,limit+1))
    code=func(S.ctypes.data,n,len(S),b,limit,g.ctypes.data,len(W),W.ctypes.data,4.,threads,x.ctypes.data)
    assert code==0
    return x
def measure(side,count=192,threads=4):
    start=0 if side=='A' else 192
    t=time.time()
    S,tr=read(np.arange(start,start+count),mode=1 if side=='A' else 2)
    for width in (16,32,64):
        if side=='A':
            x=lags(S,tr,width,threads=threads)
            np.savez_compressed(f'dispersion-A-{width}.npz',b=width,ell=W,tracks=tr,F=x)
        else:
            for j,w in enumerate(W):
                if j==1 and width==16:continue
                res=evaluate(S,tr,ell=w,b=width,mode=2,threads=threads,step=2)
                np.savez_compressed(f'bin-B-{width}-{16*(j+1)}.npz',
                    **{k:v for k,v in res.items() if k!='series'},U=res['series'][1])
        print(side,width,time.time()-t,flush=True)
def predict(F,b):
    # Common support for fixed and mixed estimates at m=1,...,8.
    # F[j,n] refers to the record from bin j through boundary j+n.
    # All m use the same starts, including m=0 for the intercept.
    n=len(F)-9
    D=F[:n].mean(axis=0)
    D1=F[1:n+1,:9].mean(axis=0)
    t=b*dt
    zero=D[1]/(4*t**3)
    m=np.arange(1,9)
    fixed=np.r_[zero,(D[m+1]-2*D[m]+D[m-1])/(24*m*t**3)]
    mixed=np.r_[zero,(D[m+1]-D[m]-D1[m]+D1[m-1])/(24*m*t**3)]
    return D,fixed,mixed,n
def table():
    i,j=np.meshgrid(np.arange(-8,9),np.arange(-8,9),indexing="ij")
    s=np.maximum(np.maximum(abs(i),abs(j)),abs(i-j))
    assert [int(np.sum(s==k)) for k in range(9)]==[1]+[6*k for k in range(1,9)]
    ranks=[]; rows=[]
    for b in (16,32,64):
        have=np.load(f'dispersion-A-{b}.npz')
        for w,eta in enumerate([16,32]):
            if b==16 and eta==32:
                Z=np.load("map-B.npz")
            else:
                Z=np.load(f"bin-B-{b}-{eta}.npz")
            assert not len(np.intersect1d(have['tracks']//4,Z['tracks']//4))
            K=Z["means"][1]
            Ko=component(K)['odd']; Ke=K-Ko
            D,f,m,n=predict(have['F'][w],b)
            proj=np.array([K[s==k].mean() for k in range(9)])
            pc=np.array([K[s==k].std() for k in range(9)])
            for k in range(9):
                rows.append(dict(eta=eta,frames_per_bin=b,span_index=k,bintime=dt*b,span=dt*b*k,count=int((s==k).sum()),
                    D_A_m=D[k],D_A_next=D[k+1],n_starts=n,X_fixed=f[k],X_shift=m[k],U_span=proj[k],U_SD=pc[k],
                    U_odd_SD=Ko[s==k].std()))
            for sm in (2,4,6,8):
                h=s<=sm
                x=K[h];y=Ko[h];model=proj[s[h]]
                tot=np.sum(x**2)
                assert abs(np.sum((y-model)*model))<1.e-9
                std=np.sum((y-y.mean())**2)
                ranks.append(dict(eta=eta,frames_per_bin=b,span_max=sm,hmax=dt*b*sm,n=int(h.sum()),
                    even_share=np.sum(Ke[h]**2)/tot,span_share=np.sum(model**2)/tot,
                    odd_residual_share=np.sum((y-model)**2)/tot,
                    span_over_odd=np.sum(model**2)/np.sum(y**2),
                    centered_R2=1-np.sum((y-model)**2)/std,
                    fixed_relative_rms=relative(f[s[h]],y),shifted_relative_rms=relative(m[s[h]],y),
                    fixed_R2=1-np.sum((y-f[s[h]])**2)/std,shifted_R2=1-np.sum((y-m[s[h]])**2)/std,
                    fixed_vs_span=relative(f[s[h]],model),shifted_vs_span=relative(m[s[h]],model)))
    writecsv("projection",rows)
    writecsv("compression",ranks)
    for row in ranks:
        if row['span_max']==8:print({k:round(float(v),4) for k,v in row.items()})
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["A","B","table"])
    p.add_argument("--threads",default=4,type=int)
    a=p.parse_args()
    if a.mode=="table":table()
    else:measure(a.mode,threads=a.threads)

"""Compute two-cohort TURB-Lagr estimates from sample.py output."""
import argparse,ctypes as ct,subprocess,time
from pathlib import Path
import numpy as np
dt=.00225
B=64
nt=2000
ids=np.loadtxt(Path(__file__).resolve().with_name('track_ids.txt'),dtype='int64')
DVALS=[8,16,24,32,48,64,96,128,160,192,256]
WIDTHS=[.0336,.0672,.1344]
NAMES=["fixed","rectangle","phi","early","middle","late","pi","mass"]
def build():
    so=Path("project.so")
    if not so.exists() or so.stat().st_mtime<Path("project.cpp").stat().st_mtime:
        subprocess.run("c++ -O3 -std=c++17 -ffp-contract=fast -shared -fPIC -pthread project.cpp -o project.so".split(),check=True)
    func=ct.CDLL(str(so.resolve())).project
    I=ct.c_int; P=ct.c_void_p; D=ct.c_double
    func.argtypes=[I,I,I,I,I,P,P,P,P,I,I,D,I,P,I,I];func.restype=I
    return func

def read(batches,mode=0):
    # Precompute the primitive from saved velocities, independent of positions.
    n=len(batches)*B
    S=np.empty((nt,n,9),np.float64)
    for i,b in enumerate(batches):
        a=np.load(f"sample/batch{b:04d}.npy").transpose(1,0,2)
        r=S[:,i*B:(i+1)*B]
        r[:,:,:3]=a[:,:,:3]
        if mode!=1:
            r[:,:,3:6]=a[:,:,3:]
            r[0,:,6:]=0.
            r[1:,:,6:]=np.cumsum((a[1:,:,3:]+a[:-1,:,3:])*(dt/2),axis=0)
        else:r[:,:,3:]=0.
    tracks=ids.reshape(-1,B)[batches].ravel()
    return S,tracks

def compute(S,tracks,ds=DVALS,widths=WIDTHS,nb=16,start_div=2,step=2,cutoff=4.,threads=5,correct=1,mode=0):
    t,n,_=S.shape
    assert len(tracks)==n and n%nb==0 and len(set(tracks//4))==n
    assert np.all(np.diff(widths)>0) and S.flags.c_contiguous and S.dtype==np.float64
    groups=(tracks//80).astype('int32')
    d=np.asarray(ds,'int32');e=np.asarray(widths,'float64')
    out=np.zeros((len(d),len(e),t+nb,len(NAMES)))
    f=build()
    ret=f(n,t,len(e),len(d),nb,d.ctypes.data,e.ctypes.data,groups.ctypes.data,S.ctypes.data,start_div,step,cutoff,threads,out.ctypes.data,correct,mode)
    assert ret==0,ret
    nh=n-n//nb
    sums=out[:,:,:t].sum(2)
    nobs=np.array([len(range(0,t-3*i,i//start_div)) for i in d])
    means=sums/nobs[:,None,None]
    # Delete each equal-sized block of tracer labels including all incident pairs.
    deleted=(sums[:,:,None,:]-out[:,:,t:])*((n*(n-1))/(nh*(nh-1)))/nobs[:,None,None,None]
    jk=deleted.std(axis=2)*np.sqrt(nb-1)
    return dict(n=n,nt=t,d=d,ell=e,step=step,start_div=start_div,cutoff=cutoff,correct=correct,
        mode=mode,nobs=nobs,fields=NAMES,series=out[:,:,:t],means=means,delete=deleted,jk=jk,tracks=tracks)
def compact(res):
    for w,e in enumerate(res["ell"]):
        print("ell=",e," T   fixed    rect    direct    early    middle   late    phi    Pi    mass    JK(p)   JK(v)")
        for k,d in enumerate(res["d"]):
            r=res["means"][k,w]
            jk=res["delete"][k,w]
            err=jk[:,3:6].sum(-1).std()*np.sqrt(len(jk)-1)
            print('%3d '%(2*d)+' '.join('%7.4f'%q for q in [*r[:2],r[3:6].sum(),*r[3:6],r[2],*r[6:8],res["jk"][k,w,0],err]))
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--batches",type=int,default=384)
    a.add_argument("--step",type=int,default=2)
    a.add_argument("--div",type=int,default=2)
    a.add_argument("--cutoff",type=float,default=4.)
    a.add_argument("--threads",type=int,default=5)
    a.add_argument("--mode",type=int,choices=[0,1,2],default=0)
    a.add_argument("--cohort",type=int,nargs='+',default=[0,1])
    a.add_argument("--no-weight",action="store_true")
    a.add_argument("--widths",nargs='+',type=float,default=WIDTHS)
    a.add_argument("--d",nargs='+',type=int,default=DVALS)
    a.add_argument("--name",default="main")
    a.add_argument("--blocks",type=int,default=16)
    args=a.parse_args()
    assert 2<=args.batches<=384 and args.batches%2==0
    for c in args.cohort:
        print('cohort',c,flush=True)
        tic=time.time()
        S,tracks=read(np.arange(c,args.batches,2),args.mode)
        print(len(tracks),'tracers read in',time.time()-tic,flush=True)
        res=compute(S,tracks,ds=args.d,widths=args.widths,start_div=args.div,step=args.step,
           cutoff=args.cutoff,threads=args.threads,mode=args.mode,correct=int(not args.no_weight),nb=args.blocks)
        del S
        np.savez_compressed(f'{args.name}-{c}.npz',**res)
        compact(res)
        print("elapsed",time.time()-tic,flush=True)

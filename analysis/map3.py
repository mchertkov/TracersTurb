"""Two independent time offsets recovered from three position increments."""
import ctypes as ct
import subprocess
import numpy as np
from pathlib import Path
from run import read,dt,nt
def evaluate(S,tracks,ell=.1344,b=16,mhalf=8,step=1,cutoff=4.,threads=5,nb=16,correct=1,mode=0):
    so=Path("map.so")
    if not so.exists() or so.stat().st_mtime<max(Path(k).stat().st_mtime for k in ("project.cpp","map.cpp")):
        subprocess.run("c++ -O3 -std=c++17 -ffp-contract=fast -shared -fPIC -pthread map.cpp -o map.so".split(),check=True)
    func=ct.CDLL(str(so.resolve())).map3
    I=ct.c_int; P=ct.c_void_p; D=ct.c_double
    func.argtypes=[I,I,I,P,P,I,I,I,D,D,I,P,I,I];func.restype=I
    n=S.shape[1]
    assert len(tracks)==n and n%nb==0 and len(set(tracks//4))==n
    assert S.flags.c_contiguous and S.dtype==np.float64
    nc=(len(S)-1)//b-2*mhalf
    nm=2*mhalf+1
    groups=(tracks//80).astype('int32')
    a=np.zeros((2,nc+nb,nm,nm))
    status=func(n,len(S),nb,groups.ctypes.data,S.ctypes.data,b,mhalf,step,ell,cutoff,threads,a.ctypes.data,correct,mode)
    assert status==0,status
    a+=np.swapaxes(np.tril(a,-1),-2,-1)
    means=a[:,:nc].mean(1)
    nh=n-n//nb
    deleted=(means[:,None]-a[:,nc:]/nc)*(n*(n-1))/(nh*(nh-1))
    jk=deleted.std(axis=1)*np.sqrt(nb-1)
    return dict(ell=ell,dt=dt,n=n,step=step,b=b,mhalf=mhalf,correct=correct,
        cutoff=cutoff,mode=mode,offsets=b*np.arange(-mhalf,mhalf+1),
        starts=b*(np.arange(nc)+mhalf),series=a[:,:nc],means=means,delete=deleted,jk=jk,tracks=tracks)

if __name__=='__main__':
    import argparse,time
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--first',type=int,default=0)
    a.add_argument('--batches',type=int,default=192)
    a.add_argument('--mode',type=int,default=0)
    a.add_argument('--step',type=int,default=1)
    a.add_argument('--width',type=float,default=.1344)
    a.add_argument('--bin',type=int,default=16)
    a.add_argument('--half',type=int,default=8)
    a.add_argument('--cutoff',type=float,default=4.)
    a.add_argument('--threads',type=int,default=5)
    a.add_argument('--name',default='map')
    args=a.parse_args()
    tic=time.time()
    S,tracks=read(np.arange(args.first,args.first+args.batches),args.mode)
    r=evaluate(S,tracks,b=args.bin,step=args.step,ell=args.width,mhalf=args.half,
        mode=args.mode,cutoff=args.cutoff,threads=args.threads)
    np.savez_compressed(args.name+'.npz',**r)
    print("time",time.time()-tic,"n",r['n'])
    if args.mode==0:print("same-track RMS discrepancy",np.sqrt(np.mean(np.diff(r["means"],axis=0)**2)))
    print(np.round(r["means"][int(args.mode==2)],2))

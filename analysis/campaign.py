"""Main comparison. Run from this folder once sample.py has produced its arrays."""
from pathlib import Path
from run import read,compute,DVALS,dt
from map3 import evaluate
import numpy as np
import hashlib,argparse,time
from datetime import datetime

DS=[4]+DVALS+[288,320,384,448,512]

def describe(S,tracks):
    T,n,_=S.shape
    L=2*np.pi
    cols=tracks//80
    centers=(np.stack([cols//64,cols%64],1)+.5)*L/64
    shift=S[0,:,:2]-centers
    shift-=L*np.rint(shift/L)
    u2=err=0.;peak=0.;moves=0.
    for i in range(0,T-1,16):
        block=S[i:i+17]
        dx=np.diff(block[:,:,:3],axis=0)
        peak=max(peak,np.abs(dx).max())
        ubar=.5*(block[1:,:,3:6]+block[:-1,:,3:6])
        u2+=np.sum(ubar*ubar)
        err+=np.sum((dx/dt-ubar)**2)
        moves+=np.sum(dx**2)
    return dict(relative_midpoint_error=np.sqrt(err/u2),max_step=peak,urms_component=np.sqrt(u2/(3*(T-1)*n)),
        fraction_in_nominal_cell=np.mean(np.max(abs(shift),axis=1)<=L/128),
        max_distance_from_column_in_cell_units=abs(shift).max()/(L/64.),
        n_distinct_columns=len(np.unique(cols)),t0=S[0,:,:3],sumv2=np.mean(S[:,:,3:6]**2,axis=(1,2)))
def stage(indices,label,threads):
    assert len(indices)==192
    for i in indices:
        path=Path(f"sample/batch{i:04d}.npy")
        assert hashlib.sha256(path.read_bytes()).hexdigest()==path.with_suffix('.sha256').read_text().strip()
    tic=time.time()
    S,tracks=read(indices)
    print(label,len(tracks),datetime.now().isoformat(),flush=True)
    checks=describe(S,tracks)
    np.savez_compressed(f"quality-{label}.npz",**checks)
    print({k:v for k,v in checks.items() if np.isscalar(v)},flush=True)
    # Disjoint cohorts are the primary comparison. Both readouts on the
    # same tracks are retained separately for kinematic and reversal checks.
    r=evaluate(S,tracks,threads=threads)
    np.savez_compressed(f"map-{label}.npz",**r)
    print(label,'map',time.time()-tic,flush=True)
    z=compute(S,tracks,ds=DS,threads=threads)
    np.savez_compressed(f"curve-{label}.npz",**z)
    print(label,'curve',time.time()-tic,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--set",choices=['A','B','both'],default='both')
    parser.add_argument("--threads",type=int,default=5)
    parser.add_argument("--wait",action='store_true',help="Wait for sample.py outputs for up to 35 minutes")
    a=parser.parse_args()
    for label in ('AB' if a.set=='both' else a.set):
        first=0 if label=='A' else 192
        ix=range(first,first+192)
        if a.wait:
            stop=time.time()+2100
            while not all(Path(f'sample/batch{i:04d}.sha256').exists() for i in ix):
                if time.time()>stop: raise TimeoutError("Check sample.py output files")
                time.sleep(4)
        stage(ix,label,a.threads)

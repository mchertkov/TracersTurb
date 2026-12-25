"""Tests on a prespecified subset of public trajectories. No DNS or fitting."""
import csv, json
from pathlib import Path
import numpy as np
from run import read,compute
from map3 import evaluate
rms=lambda x:float(np.mean(x**2)**.5)
def K(res):
    z=res["means"]
    return {"fixed":z[...,0],"mixed":z[...,1],"direct":z[...,3:6].sum(-1),"mass":z[...,7]}
def compare(out,ref,other,method):
    for field in ref:
        for j,w in enumerate([8,16,32]):
            a,b=ref[field][:,j],other[field][:,j]
            out.append([method,field,w,rms(a-b),rms(a-b)/rms(a),float(np.max(abs(a-b)))])
def main():
    S,tr=read(np.arange(32))
    assert np.all(tr%4==0) and len(set(tr))==len(tr)
    stats=[]
    base=K(compute(S,tr))
    for label,kw in [('crossing_stride_1',dict(step=1)),('cutoff_5',dict(cutoff=5.)),('unweighted',dict(correct=0)),('twice_origins',dict(start_div=4))]:
        comp=K(compute(S,tr,**kw))
        compare(stats,base,comp,label)
    m=evaluate(S,tr)
    for label,kw in [('cutoff_5',dict(cutoff=5.)),('unweighted',dict(correct=0)),('crossing_stride_2',dict(step=2))]:
        comp=evaluate(S,tr,**kw)
        for name,k in [('position_map',0),('velocity_map',1)]:
            x=m['means'][k]
            diff=x-comp['means'][k]
            stats.append([label,name,32,rms(diff),rms(diff)/rms(x),float(np.max(abs(diff)))])
    with open("sensitivity.csv","w",newline='') as f:
        w=csv.writer(f);w.writerow(["variation","quantity","ell_over_eta","rms_change","relative_rms_change","max_abs_change"]);w.writerows(stats)
    # Separation of inputs. Deliberately erase u, Y and recompute position outputs.
    S,tr=S[:1985,:256].copy(),tr[:256]
    Sp=S.copy();Sp[:,:,3:]=0.
    z=compute(S,tr,ds=[8,16,32,64])["means"]
    zm=evaluate(S,tr)["means"]
    b=compute(Sp,tr,ds=[8,16,32,64],mode=1)["means"]
    bm=evaluate(Sp,tr,mode=1)["means"]
    np.testing.assert_array_equal(z[...,:3],b[...,:3])
    np.testing.assert_array_equal(zm[0],bm[0])
    # Reverse the same record, recompute the chronological primitive.
    t=S[::-1].copy();t[:,:,3:6]*=-1;t[:,:,6:]-=t[0,:,6:].copy()
    c=compute(t,tr,ds=[8,16,32,64])["means"]
    cm=evaluate(t,tr)["means"]
    np.testing.assert_allclose(c[...,1],-z[...,1],atol=1e-9,rtol=0)
    np.testing.assert_allclose(c[...,3:6],-z[...,5:2:-1],atol=1e-9,rtol=0)
    np.testing.assert_allclose(cm,-zm[:,::-1,::-1],atol=1e-9,rtol=0)
    ranks=np.loadtxt('track_ids.txt',dtype=int)
    assert len(np.unique(ranks//4))==24576 and np.max(ranks)<327680
    print("Input erasure, chronological reversal and disjoint tetrad checks passed.")
    print("Table of sensitivity written.")
if __name__=='__main__':main()

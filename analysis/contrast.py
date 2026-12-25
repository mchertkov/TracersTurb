"""After the velocity comparison, check the extended ordering contrast on positions."""
import numpy as np
from summary import component,writecsv,metrics,jerr
import json
from pathlib import Path

def main():
    A=np.load("long-check-A.npz")
    B=np.load("long-B.npz")
    assert np.array_equal(A['starts'],B['starts']) and not np.intersect1d(A['tracks']//4,B['tracks']//4).size
    X=A['means'][0];U=B['means']
    p=component(X);v=component(U)
    scores={k:metrics(p[k],v[k]) for k in p}
    Path("map_long.json").write_text(json.dumps(scores,indent=2)+'\n')
    rows=[]
    for k in range(2,33,2):
        l=k//2
        def contrast(m):
            outer=(m[...,32+l,32+k]+m[...,32-l,32-k])/2
            middle=m[...,32-l,32+l]
            return np.stack([outer,middle,outer-middle],axis=-1)
        r=dict(m=k,h=.036*k)
        for lab,M,J in [('positions_A',X,A['delete'][0]),('velocities_B',U,B['delete'])]:
            val=contrast(M)
            err=jerr(contrast(J))
            for name,x,e in zip(('outer','inside','difference'),val,err):
                r[lab+'_'+name]=x
                r[lab+'_JK_'+name]=e
        rows.append(r)
    writecsv('contrast',rows)
    print(rows[7],scores)
if __name__=='__main__':main()

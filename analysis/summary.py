"""Held-out comparison, diagnostics and tables. Requires only NumPy and campaign outputs."""
from pathlib import Path
import json,csv
import numpy as np
from campaign import DS
from run import dt,DVALS
rms=lambda x:float(np.mean(x*x)**.5)
def relative(x,y):
    return rms(x-y)/rms(y)
def metrics(x,y):
    return dict(absolute_rms=rms(x-y),relative_rms=relative(x,y),direct_rms=rms(y),
      pearson=float(np.corrcoef(x.ravel(),y.ravel())[0,1]),mean_bias=float(np.mean(x-y)),maximum_abs=float(np.max(abs(x-y))))
def jerr(x,axis=0):
    return x.std(axis=axis)*np.sqrt(x.shape[axis]-1)
def component(x):
    # Reversal of the movie sends K(i,j) -> -K(-i,-j).
    y=x[...,::-1,::-1]
    return dict(full=x,odd=(x+y)/2,even=(x-y)/2)
def writecsv(name,items):
    with open(name+'.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=items[0].keys())
        writer.writeheader()
        writer.writerows(items)
def curve_series(q,k,slice_t=None):
    d=q['d'][k]
    ix=np.arange(0,q['nt']-3*d,d//int(q['start_div']))
    if slice_t is not None:
        lo,hi=slice_t
        ix=ix[(ix>=lo)&(ix+3*d<hi)]
    return q['series'][k][:,ix,:].mean(axis=1)
def map_series(q,slice_t):
    lo,hi=slice_t
    s=q['starts'];w=int(q['mhalf']*q['b'])
    ix=(s>=lo+w)&(s+w+q['b']<hi)
    return q['series'][:,ix].mean(axis=1),int(ix.sum())
def load_all(tag):
    return tuple(dict(np.load(f"{p}-{tag}.npz")) for p in ('curve','map','quality'))
def uv(q):return q[...,3:6].sum(-1)
def tmean(q,which):
    # Temporal split for the eleven main lags. Each interval is wholly within a half.
    return np.array([curve_series(q,k,which) for k,d in enumerate(q['d']) if d in DVALS])
def describe_map(a,b):
    x=a['means'][0]
    y=b['means'][1]
    cx=component(x);cy=component(y)
    out={k:metrics(cx[k],cy[k]) for k in cx}
    out.update(fraction_even_cross=float(np.sum(cx["even"]*cy["even"])/np.sum(x*y)),
               fraction_even_x=float((rms(cx['even'])/rms(x))**2),
               fraction_even_u=float((rms(cy['even'])/rms(y))**2))
    return out
def main():
    a,m,qa=load_all('A');b,n,qb=load_all('B')
    assert len(np.intersect1d(a["tracks"]//4,b["tracks"]//4))==0
    assert np.array_equal(a['ell'],b['ell']) and np.array_equal(a['d'],b['d'])
    assert np.array_equal(a['tracks'],m['tracks']) and np.array_equal(b['tracks'],n['tracks'])
    assert np.array_equal(a['d'],DS) and np.array_equal(m['offsets'],n['offsets'])
    keep=np.isin(a['d'],DVALS)
    ca=a['means'][keep]
    cb=b['means'][keep]
    stats=dict(nA=len(a['tracks']),nB=len(b['tracks']),curve={},map=describe_map(m,n),map_swap=describe_map(n,m))
    for label,q in (('A',qa),('B',qb)):
        stats['sampling_'+label]={k:float(y) for k,y in q.items() if y.ndim==0}
    for iw,eta in enumerate((8,16,32)):
        A=ca[:,iw];B=cb[:,iw]
        stats["curve"][eta]=dict(fixed=metrics(A[:,0],uv(B)),shifted=metrics(A[:,1],uv(B)),
           swapped=metrics(B[:,0],uv(A)),swapped_shifted=metrics(B[:,1],uv(A)),
           same_A=metrics(A[:,1],uv(A)),same_B=metrics(B[:,1],uv(B)),
           edge_rms=rms(A[:,0]-A[:,1]),edge_max=float(max(abs(A[:,0]-A[:,1]))),
           mass_A=[float(A[:,7].min()),float(A[:,7].max())],
           mass_B=[float(B[:,7].min()),float(B[:,7].max())])
    stats["map_same"]={lab:metrics(o['means'][0],o['means'][1]) for lab,o in [('A',m),('B',n)]}
    rows=[]
    for iw,eta in enumerate((8,16,32)):
        for k,d in enumerate(a['d']):
            A=a['means'][k,iw];B=b['means'][k,iw]
            rows.append(dict(eta=eta,ell=a['ell'][iw],lag_frames=2*d,T=2*d*dt,delta=d*dt,
                main=int(keep[k]),origins=a["nobs"][k],
                X_A=A[0],X_shift_A=A[1],U_B=uv(B),E_B=B[3],M_B=B[4],L_B=B[5],
                JK_X_A=a["jk"][k,iw,0],JK_shift_A=a['jk'][k,iw,1],
                JK_U_B=jerr(uv(b['delete'][k,iw])),JK_E_B=b['jk'][k,iw,3],
                JK_M_B=b['jk'][k,iw,4],JK_L_B=b['jk'][k,iw,5],
                Phi_A=A[2],Pi_B=B[6],mass_A=A[7],mass_B=B[7],
                X_B=B[0],X_shift_B=B[1],U_A=uv(A),edge_A=A[0]-A[1]))
    writecsv('curves',rows)
    X=component(m['means'][0]);V=component(n['means'][1])
    JX={k:jerr(y) for k,y in component(m['delete'][0]).items()}
    JU={k:jerr(y) for k,y in component(n['delete'][1]).items()}
    rows=[]
    for i,o in enumerate(m['offsets']):
        for j,p in enumerate(m['offsets']):
            row=dict(i=o,j=p,offset1=o*dt,offset2=p*dt)
            for k in ('full','odd','even'):
                row.update({f'X_A_{k}':X[k][i,j],f'U_B_{k}':V[k][i,j],
                    f'JK_X_A_{k}':JX[k][i,j],f'JK_U_B_{k}':JU[k][i,j]})
            row.update(X_B=n['means'][0,i,j],U_A=m['means'][1,i,j])
            rows.append(row)
    writecsv('two_offsets',rows)
    # Matched and disjoint portions of the one flow record.
    stats["times"]={}
    splits=[(0,1000),(1000,2000)]
    rows=[]
    for i in range(2):
        h=tmean(a,splits[i])
        M,no=map_series(m,splits[i])
        for j in range(2):
            u=tmean(b,splits[j])
            N,nv=map_series(n,splits[j])
            label=f"A{i+1}_B{j+1}"
            sm=component(M[0]);sn=component(N[1])
            stats["times"][label]=dict(map={k:metrics(sm[k],sn[k]) for k in sm},
               n_origins_x=no,n_origins_u=nv,
               curve={eta:metrics(h[:,w,0],uv(u[:,w])) for w,eta in enumerate((8,16,32))},
               mixed32=metrics(h[:,-1,1],uv(u[:,-1])))
            for k,d in enumerate(DVALS):
                rows.append(dict(comparison=label,T=2*d*dt,X_A=h[k,-1,0],X_shift_A=h[k,-1,1],U_B=uv(u[k,-1])))
    writecsv('time_halves',rows)
    # Verify a projection obtained by summing over all triples of bins. This
    # is a finite-bin statistic of the map independent of the dispersion file.
    more=[]
    for nb in range(1,10):
        t=np.arange(nb)
        i,j,k=np.meshgrid(t,t,t,indexing='ij')
        def project(P):
            return float(P[8+i-k,8+j-k].mean())
        more.append(dict(bins=nb,span=nb*16*dt,Phi_X=project(X['full']),Phi_U=project(V['full']),
                       even_X=project(X['even']),even_U=project(V['even'])))
    assert max(abs(row['even_U']) for row in more)<1.e-12
    writecsv("map_integral",more)
    Path("summary.json").write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n')
    print(json.dumps(stats['map'],indent=1))
    for k,v in stats['curve'].items():print(k,{a:round(b['relative_rms'],5) for a,b in v.items() if isinstance(b,dict)})
if __name__=='__main__':main()

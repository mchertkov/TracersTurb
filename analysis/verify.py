"""Validate the reduced measurements and that the figures use the documented cohorts."""
from pathlib import Path
import numpy as np, json,csv
import sys
from zipfile import ZipFile

def check():
    ids=np.loadtxt("track_ids.txt",dtype=int)
    assert len(ids)==24576 and len(np.unique(ids//4))==len(ids)
    assert np.all(ids%4==0)
    for p in ['curve','map']:
        for j,q in enumerate(['A','B']):
            x=dict(np.load(f'{p}-{q}.npz'))
            assert np.array_equal(x['tracks'],ids[12288*j:12288*(j+1)])
            assert np.isfinite(x['series']).all()
            if p=='curve':
                for k,d in enumerate(x['d']):
                    ix=np.arange(0,2000-3*d,d//2)
                    assert len(ix)==x['nobs'][k]
                    np.testing.assert_allclose(x['series'][k][:,ix,:].mean(1),x['means'][k],atol=1e-10)
            else:
                assert np.array_equal(x['starts'],np.arange(128,1841,16))
                np.testing.assert_allclose(x['series'].mean(1),x['means'],atol=1e-10)
                np.testing.assert_allclose(x['means'].transpose(0,2,1),x['means'],atol=1e-10)
    tab=list(csv.DictReader(open('curves.csv')))
    f=json.loads(Path("summary.json").read_text())
    for e in [8,16,32]:
        v=[r for r in tab if r["eta"]==str(e) and int(r["main"])]
        assert len(v)==11
        u=np.array([float(r['U_B']) for r in v])
        x=np.array([float(r['X_A']) for r in v])
        np.testing.assert_allclose(np.linalg.norm(u-x)/np.linalg.norm(u),f['curve'][str(e)]['fixed']['relative_rms'])
    c=list(csv.DictReader(open('two_offsets.csv')))
    assert len(c)==289
    for key in ['X_A','U_B']:
        x=np.array([float(r[key+'_full']) for r in c])
        o=np.array([float(r[key+'_odd']) for r in c])
        ev=np.array([float(r[key+'_even']) for r in c])
        np.testing.assert_allclose(o+ev,x,atol=1.e-11)
        assert abs(ev@o)<1.e-10
    for r in csv.DictReader(open("compression.csv")):
        assert abs(sum(float(r[k]) for k in ('even_share','span_share','odd_residual_share'))-1)<1.e-10
    print("Verified disjoint cohorts, time origins, error metrics, reversal decomposition and span shares.")
if __name__=='__main__':check()

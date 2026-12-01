"""Reconstruct the five-event stack and six fixed-lag candidate Pearson coefficients from saved arrays."""
from pathlib import Path
import json
import numpy as np
ROOT=Path(__file__).resolve().parent/'results'
def norm(x):
    return (x-np.nanmean(x,axis=-1,keepdims=True))/np.nanstd(x,axis=-1,keepdims=True)
def main():
    with np.load(ROOT/'stack_march23_replay.npz',allow_pickle=False) as a:
        stack=norm(np.nanmean(a['training_windows'].astype(float),axis=0))
        np.testing.assert_allclose(stack,a['stack'],rtol=2e-6,atol=2e-6)
        c=[]
        for v,x in zip(stack,a['segments'].astype(float)):
            # Same 98% criterion and missing-sample treatment as the full NCC numerator.
            assert np.isfinite(x).mean()>=.98
            xx=np.nan_to_num(x,nan=0); vv=np.nan_to_num(v,nan=0)
            xx-=np.mean(xx);vv-=np.mean(vv)
            c.append(float(np.dot(xx,vv)/np.sqrt(np.dot(xx,xx)*np.dot(vv,vv))))
    actual=json.loads((ROOT/'march23.json').read_text())
    target=[actual['stations'][s]['components'][ch] for s in ('s12','s14') for ch in ('mh1','mh2','mhz')]
    np.testing.assert_allclose(c,target,atol=2e-5,rtol=2e-5)
    summ=c[:3],c[3:]
    print(json.dumps(dict(components={'S12':summ[0],'S14':summ[1]},station_means=list(map(np.mean,summ)),
                          pass_mean=all(np.mean(a)>=.5 for a in summ),
                          pass_best=all(max(a)>=.5 for a in summ)),indent=2))
if __name__=='__main__':main()

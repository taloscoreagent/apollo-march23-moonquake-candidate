"""Supplement the frozen results with >=61-minute station slides on the exact same eligible windows."""
import json
import tempfile
from pathlib import Path
import numpy as np
import build as b
from waveform import FS, DAY, LENGTH, correlation

def main():
    with np.load(b.OUT/'stack_march23_replay.npz',allow_pickle=False) as arrays:
        # Original stack was built in float64; reconstruct from the retained float32 training
        # records and test agreement of the observed maximum to 2e-5 before accepting the null.
        stack=b.normalize(np.nanmean(arrays['training_windows'].astype(float),axis=0))
    target=json.loads((b.OUT/'march23.json').read_text())
    coverage=json.loads((b.OUT/'controls.json').read_text())['coverage']
    median=target['heldout_median_residual_s']; rc=target['reference_clock_adjustments_s']
    cat=b.catalog();grid=np.arange(DAY-LENGTH+1)/FS
    min_n=int(np.ceil(61*60*FS)); trials=512; pooled=np.full(trials,-np.inf)
    info=[];obs_max=-np.inf
    with tempfile.TemporaryDirectory() as tmp:
        for day,published in zip(b.DAYS,coverage):
            x=b.read_day(day,Path(tmp),rc)
            cc=np.array([correlation(v,t) for v,t in zip(x,stack)]).reshape(2,3,-1).mean(axis=1)
            for si in range(2):
                good=np.isfinite(cc[si]);ut=grid+rc[si]
                for r in cat:
                    lo=(r['utc']-b.mid(day)).total_seconds()-600;hi=(r['stop']-b.mid(day)).total_seconds()+300
                    if lo<86450 and hi>=-50:good&=~((ut>=lo)&(ut<=hi))
                cc[si,~good]=-np.inf
            best=np.full(len(grid),-np.inf,dtype='float32')
            for n in range(int(np.ceil((median-2)*FS)),int(np.floor((median+2)*FS))+1):
                lo=max(0,-n);hi=min(len(grid),len(grid)-n)
                best[lo:hi]=np.maximum(best[lo:hi],cc[1,lo+n:hi+n])
            good=np.isfinite(cc[0])&np.isfinite(best);ix=np.flatnonzero(good);a=cc[0,good].astype('float32');v=best[good]
            hours=len(ix)/FS/3600
            if hours!=published['eligible_h']:raise AssertionError((day,hours,published))
            obs_max=max(obs_max,float(np.minimum(a,v).max()))
            offsets=np.random.default_rng(61000+day).choice(np.arange(min_n,len(ix)-min_n+1),size=trials,replace=False)
            maxima=[]
            for n in offsets:
                maxima.append(float(max(np.minimum(a[:-n],v[n:]).max(),np.minimum(a[-n:],v[:n]).max())))
            pooled=np.maximum(pooled,maxima)
            # Minimum difference in actual regular-grid coordinates is bounded by number of
            # eligible points shifted divided by fs, since deleting gaps can only increase it.
            info.append(dict(day=day,hours=hours,offsets=offsets.tolist(),maxima=maxima,
                             min_possible_physical_shift_s=float(min(min(offsets),len(ix)-max(offsets))/FS)))
    if abs(obs_max-target['network_min'])>2e-5:raise AssertionError((obs_max,target['network_min']))
    b.dump('hour_slides.json',dict(trials=trials,min_eligible_shift_s=min_n/FS,
           smallest_lower_bound_any_draw_s=min(x['min_possible_physical_shift_s'] for x in info),
           exposure_hours=sum(x['hours'] for x in info),observed_max=obs_max,
           max_over_controls=float(max(pooled)),maxima=pooled.tolist(),daily=info))
if __name__=='__main__':main()

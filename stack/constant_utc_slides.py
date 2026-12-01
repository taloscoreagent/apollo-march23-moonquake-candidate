"""Supplemental constant-elapsed-UTC station slides on complete 24h grids.

A single offset in true corrected-clock time is applied on every date in each
realization, with circular wrap at 86400 s and no waveform wrapping. Unavailable
windows and each station's individual PDS catalogue veto shift with that station.
"""
import json
import tempfile
from pathlib import Path
import numpy as np
from waveform import DAY, FS, LENGTH, correlation
import build as b

N_SLIDES=512
SEED=17710323
MIN_OFFSET_S=61*60

def station_arrays(day,stack,tmp,rc,cat,median):
    x=b.read_day(day,tmp,rc)
    nwin=DAY-LENGTH+1
    time=np.arange(nwin)/FS
    cc=np.array([correlation(v,t) for v,t in zip(x,stack)]).reshape(2,3,-1).mean(axis=1)
    for si in range(2):
        # Each station's own data gaps and catalogue mask move with its score.
        good=np.isfinite(cc[si])
        utc=time+rc[si]
        for row in cat:
            lo=(row['utc']-b.mid(day)).total_seconds()-600
            hi=(row['stop']-b.mid(day)).total_seconds()+300
            if lo<=86450 and hi>=-50:
                good&=~((utc>=lo)&(utc<=hi))
        cc[si,~good]=-np.inf
    s12=np.full(DAY,-np.inf,dtype='float32')
    s14=np.full(DAY,-np.inf,dtype='float32')
    s12[:nwin]=cc[0]
    lag_min=int(np.ceil((median-2)*FS))
    lag_max=int(np.floor((median+2)*FS))
    for k in range(lag_min,lag_max+1):
        lo=max(0,-k);hi=min(nwin,nwin-k)
        s14[lo:hi]=np.maximum(s14[lo:hi],cc[1,lo+k:hi+k])
    return s12,s14

def paired(s12,s14,n):
    """Return maximum score and paired coverage, for s14((t + n/fs) % 86400)."""
    if n==0:
        x=np.minimum(s12,s14)
        return float(x.max()),int(np.count_nonzero(np.isfinite(x)))
    a=np.minimum(s12[:-n],s14[n:])
    bpart=np.minimum(s12[-n:],s14[:n])
    return float(max(a.max(),bpart.max())),int(np.count_nonzero(np.isfinite(a))+np.count_nonzero(np.isfinite(bpart)))

def main():
    with np.load(b.OUT/'stack_march23_replay.npz',allow_pickle=False) as data:
        stack=b.normalize(np.nanmean(data['training_windows'].astype(float),axis=0))
    candidate=json.loads((b.OUT/'march23.json').read_text())
    prior=json.loads((b.OUT/'controls.json').read_text())
    rc=candidate['reference_clock_adjustments_s'];median=candidate['heldout_median_residual_s']
    min_n=int(np.ceil(MIN_OFFSET_S*FS))
    shifts=np.random.default_rng(SEED).choice(np.arange(min_n,DAY-min_n+1),size=N_SLIDES,replace=False)
    maximum=np.full(N_SLIDES,-np.inf);samples=np.zeros(N_SLIDES,dtype='int64')
    observed_samples=0;obs_max=-np.inf;daily=[]
    with tempfile.TemporaryDirectory() as t:
        tmp=Path(t);catalog=b.catalog()
        for d,known in zip(b.DAYS,prior['coverage']):
            a,v=station_arrays(d,stack,tmp,rc,catalog,median)
            mx,n=paired(a,v,0)
            if n/FS/3600 != known['eligible_h']:raise AssertionError((d,n,known))
            observed_samples+=n;obs_max=max(obs_max,mx)
            scores=[];counts=[]
            for j,off in enumerate(shifts):
                score,nwin=paired(a,v,int(off))
                scores.append(score);counts.append(nwin)
                maximum[j]=max(maximum[j],score);samples[j]+=nwin
            daily.append(dict(day=d,observed_eligible_samples=n,observed_max=mx,
                              eligible_samples_by_slide=counts,maxima_by_slide=scores))
            print('day',d,'completed',flush=True)
    if abs(obs_max-candidate['network_min'])>2e-5:raise AssertionError((obs_max,candidate['network_min']))
    hours=samples/FS/3600
    # Both sides of the circular wrap must give physical window-start separations >=1 hour.
    # Subtract maximum lag and absolute station reference correction difference conservatively.
    lim=float(np.min(np.minimum(shifts,DAY-shifts))/FS)
    tol=max(abs(np.ceil((median-2)*FS)/FS),abs(np.floor((median+2)*FS)/FS))
    out=dict(description='Constant UTC offsets with cyclic 24h wrap; all dates use the same offset in each realization.',
             seed=SEED,offset_grid_seconds=1/FS,trials=N_SLIDES,
             minimum_drawn_anchor_separation_s=lim,
             lower_bound_on_waveform_start_separation_s=lim-tol-abs(rc[1]-rc[0]),
             nominal_search_days=list(b.DAYS),observed_exposure_h=observed_samples/FS/3600,
             observed_max=obs_max,maximum_control=float(maximum.max()),
             slides_ge_observed=int(np.sum(maximum>=obs_max)),
             control_exposure_h_min_med_max=np.quantile(hours,[0,.5,1]).tolist(),
             shifts_seconds=(shifts/FS).tolist(),eligible_hours=hours.tolist(),
             maxima=maximum.tolist(),daily=daily)
    b.dump('constant_utc_slides.json',out)
if __name__=='__main__':main()

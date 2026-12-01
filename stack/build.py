"""Build the fixed A1 stack from public NASA PDS data, test candidate and network controls."""
import csv
import datetime as dt
import hashlib
import json
import tempfile
from pathlib import Path
import numpy as np
from obspy import read
from scipy.ndimage import maximum_filter1d
from scipy.signal import find_peaks
from waveform import FS, DAY, LENGTH, CHANNELS, ROOT, raw_path, series, correlation

STATIONS=('s12','s14')
DAYS=(80,81,82,83,94,108,109,110,118,133,134,135,136,137,151,160,161,162)
ALL_DAYS=tuple(sorted(set(DAYS)|{53,163}))
ROW_ORDER=[(s,c) for s in STATIONS for c in CHANNELS]
REF_NOMINAL=15*3600+53*60+50.188
TARGET_NOMINAL=12*3600+44*60+20.226
N_TRIAL=512
PDS='https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_pse/data/xa/continuous_waveform'
CAT_URL='https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_seismic_event_catalog/data/levent.1008weber.csv'
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
def mid(day):return dt.datetime(1971,1,1,tzinfo=dt.timezone.utc)+dt.timedelta(days=day-1)
def dump(name,obj):(OUT/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def cat_file():
    native=ROOT/'raw/levent.1008weber.csv'
    return native if native.exists() else ROOT.parent.parent/'catalogs/sources/levent.1008weber.csv'

def catalog():
    rows=[]
    for r in csv.DictReader(cat_file().open()):
        if r['Y']!='71' or not r['S'].isdigit():continue
        day=int(r['JD']); h,m=divmod(int(r['S']),100)
        t=mid(day)+dt.timedelta(hours=h,minutes=m)
        end=r['E'].strip()
        if end.isdigit() and end!='9999':
            h2,m2=divmod(int(end),100); stop=mid(day)+dt.timedelta(hours=h2,minutes=m2)
            if stop<t:stop+=dt.timedelta(days=1)
        elif end=='9999':stop=None
        else:stop=t+dt.timedelta(minutes=15)
        rows.append(dict(day=day,utc=t,stop=stop,nest=r['T2'].strip()+r['N2'].strip(),
                         amp=[float(r[k]) if r[k].strip() else 0. for k in ['A1','A2']]))
    rows.sort(key=lambda r:r['utc'])
    for i,r in enumerate(rows):
        if r['stop'] is None:r['stop']=rows[i+1]['utc'] if i+1<len(rows) else r['utc']+dt.timedelta(minutes=15)
    return rows

def att(day,st):
    p=raw_path(f'xa.{st}..att.1971.{day:03}.0.mseed')
    nom=[]; true=[]; m=mid(day).timestamp()
    for tr in read(str(p)):
        x=tr.stats.starttime.timestamp-m+np.arange(len(tr))/tr.stats.sampling_rate
        y=tr.data-m; good=abs(x-y)<90
        nom.extend(x[good]);true.extend(y[good])
    nom=np.asarray(nom);true=np.asarray(true); idx=np.argsort(nom)
    nom=nom[idx];true=true[idx]
    # Keep the increasing subsequence after any corrupt backward clock stamp.
    good=np.r_[True,true[1:]>np.maximum.accumulate(true[:-1])]
    return nom[good],true[good]

def map_time(grid,src,dst):
    i=np.searchsorted(src,grid).clip(1,len(src)-1)
    ds=src[i]-src[i-1];dtm=dst[i]-dst[i-1]
    good=(grid>=src[0])&(grid<=src[-1])&(ds>0)&(ds<2)&(dtm>0)&(dtm<2)
    return np.where(good,np.interp(grid,src,dst),np.nan)

def read_day(day,tmp,ref_corr):
    p=tmp/f'warp-{day}.npy'
    if p.exists():return np.load(p,mmap_mode='r')
    grid=np.arange(DAY)/FS
    result=np.empty((6,DAY),dtype='float32')
    for si,st in enumerate(STATIONS):
        nom,tru=att(day,st)
        # Physical grid coordinate = true seconds after midnight minus reference clock adjustment.
        srctime=map_time(grid+ref_corr[si],tru,nom)
        ix_float=np.where(np.isfinite(srctime),srctime,0)*FS
        lo=np.floor(ix_float).astype(int).clip(0,DAY-2); frac=ix_float-lo
        good=np.isfinite(srctime)&(ix_float>=0)&(ix_float<DAY-1)
        for ci,ch in enumerate(CHANNELS):
            x=series(f'{day:03}',ch,st)
            a=x[lo];b=x[lo+1]
            y=a*(1-frac)+b*frac
            result[si*3+ci]=np.where(good,y,np.nan)
    np.save(p,result)
    return result

def normalize(a):
    return (a-np.nanmean(a,axis=-1,keepdims=True))/np.nanstd(a,axis=-1,keepdims=True)

def common_anchor(x,tmpl,center):
    l=max(0,int(np.floor((center-180)*FS)))
    r=min(DAY-LENGTH,int(np.ceil((center+600)*FS)))
    cc=np.array([correlation(v[l:r+LENGTH],t) for v,t in zip(x,tmpl)])
    means=np.mean(cc,axis=0)
    if not np.isfinite(means).any():return None
    i=int(np.nanargmax(means))
    return l+i,float(means[i]),cc[:,i]

def clock_stamp(day,i,rc):
    return (mid(day)+dt.timedelta(seconds=i/FS+rc)).isoformat()

def metrics(x,tmpl,anchor,day,rc):
    m=round(10*FS);lo=max(0,anchor-m); hi=min(DAY-LENGTH,anchor+m)
    if hi<lo:return None,None
    cc=np.array([correlation(v[lo:hi+LENGTH],t) for v,t in zip(x,tmpl)])
    loc=[];stations={};snips=[]
    for si,st in enumerate(STATIONS):
        scores=cc[si*3:(si+1)*3].mean(axis=0)
        if not np.isfinite(scores).any():return None,None
        k=int(np.nanargmax(scores));i=k+lo;loc.append(i)
        comp=cc[si*3:si*3+3,k]
        snips.extend(x[si*3:si*3+3,i:i+LENGTH])
        stations[st]=dict(window_utc=clock_stamp(day,i,rc[si]),mean=float(scores[k]),components=dict(zip(CHANNELS,comp.tolist())),
                          sample_index=i,anchor_offset_s=(i-anchor)/FS,best_component=float(comp.max()))
    return dict(stations=stations,residual_s=(loc[1]-loc[0])/FS,network_min=min(v['mean'] for v in stations.values())),np.array(snips)

def phase():
    """Rebuild the primary stack, positive controls, compact March replay, then full-scan controls."""
    for d in ALL_DAYS:
        for st in STATIONS:
            for ch in (*CHANNELS,'att'):
                loc='' if ch=='att' else '00'
                path=raw_path(f'xa.{st}.{loc}.{ch}.1971.{d:03}.0.mseed')
                if not path.exists():raise FileNotFoundError(path)
    manifest=[]
    for day in ALL_DAYS:
        for st in STATIONS:
            for ch in (*CHANNELS,'att'):
                loc='' if ch=='att' else '00'; filename=f'xa.{st}.{loc}.{ch}.1971.{day:03}.0.mseed'
                p=raw_path(filename)
                manifest.append(dict(file=filename,url=f'{PDS}/{st}/1971/{day:03}/{filename}',bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    manifest.append(dict(file='levent.1008weber.csv',url=CAT_URL,bytes=cat_file().stat().st_size,sha256=hashlib.sha256(cat_file().read_bytes()).hexdigest()))
    dump('manifest.json',manifest)
    cat=catalog(); known=[r for r in cat if r['day'] in ALL_DAYS and r['nest']=='A1']
    train=[r for r in known if min(r['amp'])>0 and r['day'] not in (82,160)]
    positives=[r for r in known if r not in train]
    rc=[float(map_time(np.array([REF_NOMINAL]),*att(53,st))[0]-REF_NOMINAL) for st in STATIONS]
    temp=tempfile.TemporaryDirectory();tmp=Path(temp.name)
    raw=read_day(53,tmp,rc); ri=round(REF_NOMINAL*FS)
    ref=normalize(raw[:,ri:ri+LENGTH].astype(float))
    training=[];inputs=[]
    for r in train:
        day=r['day'];x=read_day(day,tmp,rc)
        if day==53:i=ri;score=1.;coeff=np.ones(6)
        else:
            hit=common_anchor(x,ref,(r['utc']-mid(day)).total_seconds())
            if hit is None:
                training.append(dict(catalog=r['utc'].isoformat(),excluded='no 98% common coverage'));continue
            i,score,coeff=hit
        v=x[:,i:i+LENGTH].astype(float)
        if np.min(np.mean(np.isfinite(v),axis=1))<.98:
            training.append(dict(catalog=r['utc'].isoformat(),excluded='less than 98% common coverage'));continue
        inputs.append(normalize(v))
        training.append(dict(catalog=r['utc'].isoformat(),common_grid_index=i,mean_ref_ncc=score,component_ref_ncc=coeff.tolist(),
                             s12_utc=clock_stamp(day,i,rc[0]),s14_utc=clock_stamp(day,i,rc[1])))
    stack=normalize(np.nanmean(np.array(inputs),axis=0)); dump('training.json',training)
    pos=[]
    for r in positives:
        day=r['day'];x=read_day(day,tmp,rc);hit=common_anchor(x,stack,(r['utc']-mid(day)).total_seconds())
        if hit is None:
            pos.append(dict(catalog=r['utc'].isoformat(),unavailable=True));continue
        i,score,_=hit; val,_=metrics(x,stack,i,day,rc)
        pos.append(dict(catalog=r['utc'].isoformat(),common_anchor_score=score,**(val or {'unavailable':True})))
    dump('heldout.json',pos)
    calibrated=[p['residual_s'] for p in pos if p.get('network_min',0)>=.30]
    median=float(np.median(calibrated)) if len(calibrated)>=2 else 0.
    a=map_time(np.array([TARGET_NOMINAL]),*att(82,'s12'))[0]-rc[0]
    anchor=round(a*FS);x=read_day(82,tmp,rc)
    result,segments=metrics(x,stack,anchor,82,rc)
    ds=result['residual_s']-median
    result.update(reference_clock_adjustments_s=rc,heldout_median_residual_s=median,heldout_calibration_count=len(calibrated),
                  deviation_from_heldout_s=ds,within_2s=abs(ds)<=2,
                  station_mean_gate=all(q['mean']>=.5 for q in result['stations'].values()),
                  single_component_gate=all(q['best_component']>=.5 for q in result['stations'].values()))
    dump('march23.json',result)
    np.savez_compressed(OUT/'stack_march23_replay.npz',stack=stack.astype('float32'),segments=segments.astype('float32'),
                        training_windows=np.array(inputs).astype('float32'))
    print('target',result,flush=True)
    networks(x,stack,tmp,rc,cat,median)
    temp.cleanup()

def networks(unused,stack,tmp,rc,cat,median):
    real=[]; inv=[]; global_null=np.full(N_TRIAL,-np.inf); freq=np.arange(DAY-LENGTH+1)/FS
    coverage=[]; revr=[]; day_null={}
    for day in DAYS:
        x=read_day(day,tmp,rc)
        mask=[]
        for si,st in enumerate(STATIONS):
            utc=freq+rc[si];ok=np.ones(len(freq),dtype=bool)
            for r in cat:
                l=(r['utc']-mid(day)).total_seconds()-600;h=(r['stop']-mid(day)).total_seconds()+300
                if l<=86450 and h>=-50:ok&=~((utc>=l)&(utc<=h))
            mask.append(ok)
        for rev,records in [(False,real),(True,inv)]:
            tmpl=stack[:,::-1] if rev else stack
            cc=np.array([correlation(v,t) for v,t in zip(x,tmpl)]).reshape(2,3,-1)
            means=cc.mean(axis=1)
            s12=np.where(mask[0]&np.isfinite(means[0]),means[0],-np.inf)
            s14=np.where(mask[1]&np.isfinite(means[1]),means[1],-np.inf)
            lo=int(np.ceil((median-2)*FS));hi=int(np.floor((median+2)*FS))
            sj=np.full(len(s14),-np.inf,dtype='float32')
            for lag in range(lo,hi+1):
                a=max(0,-lag);b=min(len(s14),len(s14)-lag)
                sj[a:b]=np.maximum(sj[a:b],s14[a+lag:b+lag])
            ok=np.isfinite(s12)&np.isfinite(sj);score=np.where(ok,np.minimum(s12,sj),-np.inf)
            peaks=find_peaks(score,height=.06,distance=round(600*FS))[0];peaks=sorted(peaks,key=lambda i:-score[i])
            for i in peaks[:8]:
                section=s14[max(0,i+lo):min(len(s14),i+hi+1)]
                k=max(0,i+lo)+int(np.argmax(section))
                records.append(dict(day=day,s12_utc=clock_stamp(day,int(i),rc[0]),s14_utc=clock_stamp(day,k,rc[1]),
                                    s12=float(means[0,i]),s14=float(means[1,k]),joint=float(score[i]),differential_residual_s=(k-i)/FS))
            hours=float(ok.sum()/FS/3600)
            if rev:revr.append(dict(day=day,eligible_h=hours));continue
            coverage.append(dict(day=day,eligible_h=hours))
            left=s12[ok].astype('float32');right=sj[ok]
            if len(left)<2*900*FS:continue
            rng=np.random.default_rng(710323+day)
            offsets=rng.choice(np.arange(round(900*FS),len(left)-round(900*FS)),size=N_TRIAL,replace=False)
            maxima=[float(max(np.minimum(left[:-n],right[n:]).max(),np.minimum(left[-n:],right[:n]).max())) for n in offsets]
            global_null=np.maximum(global_null,maxima)
            day_null[day]=dict(offsets=offsets.tolist(),maxima=maxima)
        print('day',day,'forward hours',coverage[-1]['eligible_h'],flush=True)
    dump('network_peaks.json',sorted(real,key=lambda r:-r['joint']))
    dump('reversed_peaks.json',sorted(inv,key=lambda r:-r['joint']))
    dump('controls.json',dict(coverage=coverage,reversed_coverage=revr,slides=global_null.tolist(),daily_slides=day_null))

if __name__=='__main__':phase()

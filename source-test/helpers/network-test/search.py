"""Full-day Apollo A1 two-station scan with equal-exposure network time slides."""
from __future__ import annotations
import csv
import datetime as dt
import json
import sys
from pathlib import Path
import numpy as np
from obspy import read
from scipy.signal import find_peaks
from fetch import ROOT, DATA, DAYS
sys.path.insert(0,str(ROOT.parent/'scan-a'))
import confirm_s14 as wave
from select_windows import iso
# The functions retain the original raw-data processing exactly, using this run's manifest.
wave.ROOT=ROOT
FS=wave.FS
CH=wave.CHANNELS
TEMPLATES={'February':'1971-02-22T15:53:50.188Z','June':'1971-06-12T06:39:57.283Z'}
N_PERM=2048
GAP_SECONDS=900
MAX_RESIDUAL=2.
UTC=dt.timezone.utc
ARCH=ROOT.parent/'catalogs/sources/levent.1008weber.csv'
TRIG=ROOT.parent/'scan-a/forward_detections_1971_ge_theta.csv'

def mid(day):return dt.datetime(1971,1,1,tzinfo=UTC)+dt.timedelta(days=day-1)
def elapsed(t):return t.hour*3600+t.minute*60+t.second+t.microsecond/1e6
def entries(path):return list(csv.DictReader(path.open(newline='')))

def pds_intervals():
    events=[]
    for r in entries(ARCH):
        if r['Y']!='71' or not r['S'].strip().isdigit():continue
        date=mid(int(r['JD'])); hour,minute=divmod(int(r['S']),100)
        begin=date+dt.timedelta(hours=hour,minutes=minute)
        end=r['E'].strip()
        if end.isdigit() and end!='9999':
            h,m=divmod(int(end),100)
            stop=date+dt.timedelta(hours=h,minutes=m)
            if stop<begin:stop+=dt.timedelta(days=1)
        elif end=='9999':stop=None
        else:stop=begin+dt.timedelta(minutes=15)
        events.append([begin,stop,(r['T2'].strip()+r['N2'].strip()) or (r['T1'].strip()+r['N1'].strip())])
    events.sort(key=lambda row:row[0])
    for i,(t,u,_) in enumerate(events):
        if u is None:events[i][1]=events[i+1][0] if i+1<len(events) else t+dt.timedelta(minutes=15)
    return events

def att(day,site):
    k=mid(day).timestamp()
    path=DATA/f'xa.{site}..att.1971.{day:03}.0.mseed'
    if not path.exists():return None
    xs=[];ys=[]
    for tr in read(str(path)):
        nom=(tr.stats.starttime.timestamp-k)+np.arange(len(tr))/tr.stats.sampling_rate
        raw=tr.data-k; good=(abs(raw-nom)<90)
        xs.append(nom[good]);ys.append(raw[good])
    x=np.concatenate(xs);y=np.concatenate(ys);ii=np.argsort(x)
    return x[ii],y[ii]

def warp(nominal,points):
    if points is None:return np.full(np.shape(nominal),np.nan)
    x,y=points; idx=np.searchsorted(x,nominal).clip(1,len(x)-1)
    # UTC increments and nominal increments must both fit within two seconds.
    ok=(nominal>=x[0])&(nominal<=x[-1])&(x[idx]-x[idx-1]<2)&(y[idx]>y[idx-1])&(y[idx]-y[idx-1]<2)
    return np.where(ok,np.interp(nominal,x,y),np.nan)

def catalog_mask(day,utc,events):
    stamp=mid(day)
    mask=np.isfinite(utc)
    # Reject a 300s waveform intersecting the PDS event span padded by five minutes on each side.
    for start,stop,_ in events:
        l=(start-stamp).total_seconds()-600; r=(stop-stamp).total_seconds()+300
        if l<=86460 and r>=-60:mask&=~((utc>=l)&(utc<=r))
    return mask

def aligned_s14(a12,a14,s14,valid_s14):
    good=np.flatnonzero(np.isfinite(a14)&valid_s14&np.isfinite(s14))
    best=np.full(len(a12),-np.inf,dtype='float32'); location=np.full(len(a12),-1,dtype='int32')
    if not len(good):return best,location
    order=np.argsort(a14[good],kind='stable'); good=good[order]; t=a14[good]
    seek=np.where(np.isfinite(a12),a12,1e8)
    idx=np.searchsorted(t,seek)
    for delta in range(-16,17):
        loc=good[np.clip(idx+delta,0,len(good)-1)]
        win=(np.abs(a14[loc]-seek)<=MAX_RESIDUAL)&(s14[loc]>best)
        best[win]=s14[loc[win]];location[win]=loc[win]
    return best,location

def templates():
    out={}
    for title,utc in TEMPLATES.items():
        time=iso(utc); d=int(time.strftime('%j')); spl=wave.sample(utc)
        for st in ('s12','s14'):
            # Fractional original reference UTC for ATT correction. The waveforms use the grid.
            rc=float(warp(np.array([elapsed(time)]),att(d,st))[0]-elapsed(time))
            if not np.isfinite(rc):raise ValueError((title,st,'timing missing'))
            out[title,st]=dict(corr_s=rc,waves=[])
            for ch in CH:
                arr=wave.series(f'{d:03}',ch,st)[spl:spl+wave.LENGTH].copy()
                if np.isfinite(arr).mean()<.98:raise ValueError((title,st,ch,'template dropout'))
                out[title,st]['waves'].append(arr)
    return out

def nearest(when,items,field):
    return min(items,key=lambda r:abs((r[field]-when).total_seconds()))

def write(name,obj): (ROOT/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')

def null_one(s12,s14,offset):
    # Circular shift of the precomputed NCC series over jointly eligible physical anchor times.
    # No waveform crosses a gap or wraps during correlation; every trial has precisely the same samples.
    a=np.minimum(s12[:-offset],s14[offset:]).max()
    b=np.minimum(s12[-offset:],s14[:offset]).max()
    return float(max(a,b))

def main():
    reverse = '--reverse-template' in sys.argv
    ref=templates(); cat=pds_intervals()
    if reverse:
        for data in ref.values():
            data['waves']=[x[::-1].copy() for x in data['waves']]
    triggers=[dict(time=iso(r['window_start_utc']),D=float(r['D'])) for r in entries(TRIG)]
    rank=sorted(triggers,key=lambda r:-r['D'])
    for i,r in enumerate(rank):r['rank_all_1971']=i+1
    controls={title:np.full(N_PERM,-np.inf) for title in TEMPLATES}
    daily={}; coverage=[]; leads=[]; known=[]; missing=[]
    for day in DAYS:
        stdata={};utc={};valid={};nom=None
        for st in ('s12','s14'):
            for j,ch in enumerate(CH):
                x=wave.series(f'{day:03}',ch,st)
                for title in TEMPLATES:
                    stdata[title,st,j]=wave.correlation(x,ref[title,st]['waves'][j])
            nom=np.arange(len(stdata['February',st,0]))/FS
            utc[st]=warp(nom,att(day,st))
            valid[st]=catalog_mask(day,utc[st],cat)
        epoch=mid(day); cover={}
        for title in TEMPLATES:
            scores={st:np.mean([stdata[title,st,j] for j in range(3)],axis=0) for st in ('s12','s14')}
            a={st:utc[st]-ref[title,st]['corr_s'] for st in ('s12','s14')}
            val,loc=aligned_s14(a['s12'],a['s14'],scores['s14'],valid['s14'])
            ok=valid['s12']&np.isfinite(scores['s12'])&np.isfinite(val)
            joint=np.where(ok,np.minimum(scores['s12'],val),-np.inf)
            ix=np.flatnonzero(ok)
            def event(i,jjs,stat):
                j=int(jjs[i]);proxy=epoch+dt.timedelta(seconds=float(utc['s12'][i]))
                nominal=epoch+dt.timedelta(seconds=i/FS)
                trig=nearest(nominal,triggers,'time')
                nearest_cat=min(cat,key=lambda r:abs((r[0]-proxy).total_seconds()))
                return dict(template=title,day=day,nominal_s12_utc=nominal.isoformat(),corrected_s12_utc=proxy.isoformat(),
                            corrected_s14_utc=(epoch+dt.timedelta(seconds=float(utc['s14'][j]))).isoformat(),
                            s12=float(scores['s12'][i]),s14=float(scores['s14'][j]),joint=float(stat),
                            components={st:[float(stdata[title,st,k][ii]) for k in range(3)] for st,ii in [('s12',i),('s14',j)]},
                            moveout_mismatch_s=float(a['s14'][j]-a['s12'][i]),
                            nearest_trigger_nominal=trig['time'].isoformat(),trigger_delta_s=(nominal-trig['time']).total_seconds(),
                            trigger_s12_published_score=trig['D'],trigger_rank_among_1971=trig['rank_all_1971'],
                            nearest_pds_utc=nearest_cat[0].isoformat(),nearest_pds_type=nearest_cat[2],
                            abs_pds_start_distance_s=abs((nearest_cat[0]-proxy).total_seconds()))
            if not reverse and len(ix)>2*GAP_SECONDS*FS:
                left=scores['s12'][ix].astype('float32');right=val[ix]
                rng=np.random.default_rng(19711201+day)
                offsets=rng.choice(np.arange(round(GAP_SECONDS*FS),len(ix)-round(GAP_SECONDS*FS)),size=N_PERM,replace=False)
                maxima=np.array([null_one(left,right,offset) for offset in offsets])
                controls[title]=np.maximum(controls[title],maxima)
                daily[f'{title}/{day:03}']=dict(offset_samples=offsets.tolist(),max_scores=maxima.tolist())
            elif not reverse:missing.append([title,day,'too little joint coverage'])
            peaks=find_peaks(joint,height=.07,distance=round(FS*600))[0]
            ps=sorted(peaks,key=lambda i:-joint[i])
            leads.extend(event(i,loc,joint[i]) for i in ps[:12]);cover[title]=len(ix)/FS/3600
            # Report positive control maxima around each identified PDS A1 without the catalog veto.
            aval,aloc=aligned_s14(a['s12'],a['s14'],scores['s14'],np.isfinite(utc['s14']))
            aok=np.isfinite(utc['s12'])&np.isfinite(scores['s12'])&np.isfinite(aval)
            jj=np.where(aok,np.minimum(scores['s12'],aval),-np.inf)
            for start,_,kind in cat:
                if kind!='A1' or start.date()!=epoch.date():continue
                center=(start-epoch).total_seconds(); lo=max(0,int((center-180)*FS));hi=min(len(jj),int((center+600)*FS))
                if hi>lo and np.isfinite(jj[lo:hi]).any():
                    i=lo+int(np.argmax(jj[lo:hi])); known.append(dict(catalog=start.isoformat(),**event(i,aloc,jj[i])))
                else:known.append(dict(catalog=start.isoformat(),template=title,day=day,unavailable=True))
            print(day,title,len(ix),round(float(joint[ps[0]]),5) if ps else None,flush=True)
        coverage.append(dict(day=day,exact_hours=cover))
    if reverse:
        write('reversed_template_peaks.json',sorted(leads,key=lambda r:-r['joint']))
        write('reversed_template_coverage.json',coverage)
        write('reversed_template_known.json',known)
        return
    maxima={title:values.tolist() for title,values in controls.items()}
    omnibus=np.maximum(*controls.values()); maxima['both_templates']=omnibus.tolist()
    for row in leads:
        single=controls[row['template']]
        row['slides_ge_single']=int((single>=row['joint']).sum())
        row['slides_ge_omnibus']=int((omnibus>=row['joint']).sum())
        row['published_trigger_within_300s']=abs(row['trigger_delta_s'])<=300
    write('coverage.json',coverage);write('slides.json',maxima);write('daily_slides.json',daily)
    write('network_peaks.json',sorted(leads,key=lambda r:-r['joint']))
    write('known_positives.json',known);write('missing.json',missing)
if __name__=='__main__':main()

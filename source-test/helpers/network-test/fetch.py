"""Resolve shared raw traces, downloading only missing NASA PDS data into this directory."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib,json,os,subprocess

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'raw'
SHARED=ROOT.parent/'scan-a/raw'
BASE='https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_pse/data/xa/continuous_waveform'
# Three reported follow-up dates, plus days adjacent to 27-day A1 recurrence and two control dates.
DAYS=(80,81,82,83,94,108,109,110,118,133,134,135,136,137,151,160,161,162)
REF_DAYS=(53,163)
def get(args):
    day,site,ch=args
    loc='' if ch=='att' else '00'
    name=f'xa.{site}.{loc}.{ch}.1971.{day:03}.0.mseed'
    url=f'{BASE}/{site}/1971/{day:03}/{name}'
    dest=DATA/name
    if not dest.exists() and (SHARED/name).exists():
        dest.symlink_to(os.path.relpath(SHARED/name,DATA))
    if not dest.exists():
        p=dest.with_suffix('.part')
        proc=subprocess.run(['curl','-fsSL','--max-time','75','--retry','2',url,'-o',str(p)],capture_output=True)
        if proc.returncode or p.stat().st_size<256:
            return dict(file=name,url=url,error=proc.stderr.decode())
        p.replace(dest)
    return dict(file=name,url=url,bytes=dest.stat().st_size,sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':
    DATA.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        out=list(pool.map(get,[(d,s,ch) for d in (*REF_DAYS,*DAYS) for s in ['s12','s14'] for ch in ['mh1','mh2','mhz','att']]))
    (ROOT/'sources.json').write_text(json.dumps(out,indent=2)+'\n')
    print(len(out),'files planned,',sum('error' in x for x in out),'missing')

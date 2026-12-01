"""Fetch the exact public data versions listed in the accompanying manifest."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen
import hashlib,json
ROOT=Path(__file__).resolve().parent
def get(item):
    dst=ROOT/'raw'/item['file']
    if dst.exists() and hashlib.sha256(dst.read_bytes()).hexdigest()==item['sha256']:return
    with urlopen(item['url'],timeout=120) as response:body=response.read()
    if hashlib.sha256(body).hexdigest()!=item['sha256']:raise ValueError(f"archive hash changed: {dst.name}")
    tmp=dst.with_suffix('.part');tmp.write_bytes(body);tmp.replace(dst)
if __name__=='__main__':
    (ROOT/'raw').mkdir(exist_ok=True)
    data=json.loads((ROOT/'results/manifest.json').read_text())
    with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(get,data))
    print(f"{len(data)} files verified")

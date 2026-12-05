"""Serial full-history ATLAS queries. Credentials go only to the official host."""
from common import ROOT, RECEIPTS, targets, Target
import requests, time, os, argparse
from urllib.parse import urlparse
from astropy.time import Time
base='https://fallingstar-data.com/forcedphot/'

def call(method,url,**kw):
    assert urlparse(url).hostname=='fallingstar-data.com' and url.startswith('https://')
    for retry in range(5):
        try:
            r=requests.request(method,url,headers={'Authorization':'Token '+os.environ['ATLAS_API_TOKEN'],'Accept':'application/json'},timeout=45,allow_redirects=False,**kw)
            if r.status_code==429 and retry<4:
                time.sleep(max(30,int(r.headers.get('Retry-After','60')))); continue
            if method=='GET' and r.status_code in (500,502,503,504) and retry<4:
                time.sleep(10*(retry+1)); continue
            r.raise_for_status()
            return r
        except (requests.ConnectionError,requests.Timeout):
            if method=='POST' or retry==4: raise
            time.sleep(10)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target', choices=['0558','0738','0514','1455'], required=True)
    parser.add_argument('--refresh', action='store_true', help='Query again; replace saved photometry on success')
    args=parser.parse_args()
    chosen=[t for t in targets if t.name==args.target]
    if args.target=='1455':
        chosen=[Target('1455',1188363918331170048,223.920379,17.897761,(57300,57700))]
    for t in chosen:
        fetch(t,args.refresh)

def fetch(t,refresh=False):
    out=(ROOT/'data/wd1455' if t.name=='1455' else RECEIPTS)/f'atlas_{t.name}.txt'
    state=out.with_suffix('.task')
    if out.exists() and not state.exists() and not refresh:
        print(out.name, "already saved"); return
    if not state.exists():
        data={'ra':t.ra,'dec':t.dec,'mjd_min':57000 if t.name=='1455' else 56000,'mjd_max':61400 if t.name=='1455' else Time('2026-12-06').mjd,'send_email':False}
        state.write_text(call('POST',base+'queue/',data=data).json()['url'])
    url=state.read_text()
    print(t.name,'queued',flush=True)
    while not (status:=call('GET',url).json()).get('finishtimestamp'): time.sleep(15)
    if status.get('result_url'):
        payload=call('GET',status['result_url']).content
        if b'MJD' not in payload[:250]: raise ValueError('Invalid result header')
        tmp=out.with_suffix('.part'); tmp.write_bytes(payload); tmp.replace(out)
        print(t.name,len(payload),'bytes',flush=True)
    else: print(t.name,'finished without photometry',flush=True)
    print(t.name,'delete',call('DELETE',url).status_code,flush=True); state.unlink()

if __name__=='__main__': main()

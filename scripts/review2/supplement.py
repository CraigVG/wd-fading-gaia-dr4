"""Bounded retry of IRSA service outages. Round robin across science epochs."""
from images import download
from common import RECEIPTS,targets
import sys,time
import pandas as pd
def main():
    paths={t.name:RECEIPTS/f'frames_ztf_{t.name}.csv' for t in targets[:2]}
    tables={k:pd.read_csv(p,dtype={'t':str,'fid':str}) for k,p in paths.items()}
    jobs=[]
    for k,df in tables.items():
        for phase,g in df[df.kind=='sci'].groupby('phase'):
            missing=g[g.status!='ok'].sort_values('seeing')
            jobs.append([(k,i) for i in missing.head(5).index])
    for rnd in zip(*jobs):
        for k,i in rnd:
            row=tables[k].loc[i];r=download(row.drop(['status','file']).to_dict())
            if r['status']=='ok':
                for key in ['file','status']:tables[k].loc[i,key]=r[key]
                tables[k].to_csv(paths[k],index=False)
            print(k,row.phase,row.fid,r['status'][:35],flush=True)
            time.sleep(2.0)
if __name__=='__main__':main()

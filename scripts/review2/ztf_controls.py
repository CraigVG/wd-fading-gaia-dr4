"""Same-exposure local controls from SNAD, including stars near the target brightness."""
from common import targets,RECEIPTS
from photometry import windows,refs
import requests,pandas as pd,numpy as np,json
rng=np.random.default_rng(8751)
summary=[]
for t in targets:
    path=RECEIPTS/f'snad_field_{t.name}.json'
    if not path.exists():
        r=requests.get('https://db.ztf.snad.space/api/v3/data/latest/circle/full/json',params={'ra':t.ra,'dec':t.dec,'radius_arcsec':59},timeout=75);r.raise_for_status();path.write_text(r.text)
    objects=json.loads(path.read_text())
    for band in ['zg','zr']:
        chunks=[]
        for oid,q in objects.items():
            meta=q['meta']
            if meta['filter']!=band or meta['fieldid']!={'0558':306,'0514':703,'0738':310}[t.name]:continue
            sep=3600*np.hypot((meta['coord']['ra']-t.ra)*np.cos(np.deg2rad(t.dec)),meta['coord']['dec']-t.dec)
            d=pd.DataFrame(q['lc'])
            if 'catflags' in d:d=d[d.catflags.fillna(0)==0]
            ref=d[d.mjd.between(*refs[t.name])]
            if len(ref)<10:continue
            baseline=ref.mag.median()
            if sep>2.3 and (sep<7 or not 17.5<=baseline<=20.4):continue
            d=d.assign(oid=oid,sep=sep,dm=d.mag-baseline,base=baseline,exp=d.mjd.round(5),night=d.mjd.astype(int))
            chunks.append(d)
        if not chunks:continue
        field=pd.concat(chunks);tg=field[field.sep<2.3].copy()
        if tg.empty:continue
        b=tg.base.median()
        for pool in ['all','matched']:
            comp=field[field.sep>=7]
            if pool=='matched':comp=comp[abs(comp.base-b)<.65]
            m=comp.groupby('exp').dm.agg(['median','size'])
            z=tg.merge(m,left_on='exp',right_index=True);z=z[z['size']>=2].copy();z['diff']=z.dm-z['median']
            baseline=z[z.mjd.between(*refs[t.name])].groupby('night')['diff'].median()
            if len(baseline)<5:continue
            for phase,(lo,hi) in windows[t.name].items():
                subset=z[z.mjd.between(lo,hi)]
                v=subset.groupby('night')['diff'].median()
                if len(v)<2:continue
                boots=np.median(rng.choice(v,(2000,len(v))),axis=1)-np.median(rng.choice(baseline,(2000,len(baseline))),axis=1)
                summary.append(dict(t=t.name,band=band,phase=phase,pool=pool,n=len(v),nref=len(baseline),delta=v.median()-baseline.median(),se=np.std(boots),control_per_exp=subset['size'].median(),field_shift=subset['median'].median()))
pd.DataFrame(summary).to_csv(RECEIPTS/'ztf_same_exposure.csv',index=False)

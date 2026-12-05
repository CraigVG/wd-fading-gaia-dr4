from common import RECEIPTS,targets
from photometry import read,contrast,refs,windows,cut
import pandas as pd,numpy as np
from astropy.time import Time
def run():
    rows=[]
    for t in targets:
        if not (RECEIPTS/f'atlas_{t.name}.txt').exists():continue
        a=read(t)['ATLAS'];a['month']=pd.to_datetime(Time(a.mjd.values,format='mjd').isot).month
        for (cam,band),sub in a.groupby(['camera','band']):
            for phase,(lo,hi) in windows[t.name].items():
                e=sub[sub.mjd.between(lo,hi)];ref=sub[sub.mjd.between(*refs[t.name])]
                if len(e)<2 or len(ref)<4:continue
                for mode,base in [('calendar_match',ref[ref.month.isin(e.month.unique())]),('unrestricted',ref)]:
                    v=contrast(e,base)
                    if v:rows.append(dict(t=t.name,cam=cam,band=band,phase=phase,baseline=mode,n=len(e),nref=len(base),delta_uJy=v[0],se_uJy=v[1]))
            if t.name=='0558':
                r=sub[sub.mjd.between(60920,61000)];e=sub[sub.mjd.between(61286,cut)]
                v=contrast(e,r)
                if v:rows.append(dict(t=t.name,cam=cam,band=band,phase='fall26_minus_fall25',baseline='prior_fall',n=len(e),nref=len(r),delta_uJy=v[0],se_uJy=v[1]))
    d=pd.DataFrame(rows);d.to_csv(RECEIPTS/'atlas_baselines.csv',index=False);summary=[]
    for (t,band,phase,mode),g in d.groupby(['t','band','phase','baseline']):
        w=1/g.se_uJy**2;avg=np.average(g.delta_uJy,weights=w)
        chi=np.sum(w*(g.delta_uJy-avg)**2)
        summary.append(dict(t=t,band=band,phase=phase,baseline=mode,cameras=len(g),delta_uJy=avg,se_uJy=np.sqrt(max(1,chi/max(1,len(g)-1))/w.sum())))
    pd.DataFrame(summary).to_csv(RECEIPTS/'atlas_baselines_combined.csv',index=False)
if __name__=='__main__':run()

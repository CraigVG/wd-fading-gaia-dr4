"""Contrast the event with its immediate neighboring observing seasons on the same telescope."""
from common import targets,RECEIPTS
from photometry import read,contrast,windows
import pandas as pd
results=[]
for t in targets:
    if not (RECEIPTS/f'atlas_{t.name}.txt').exists():continue
    a=read(t)['ATLAS']
    for (cam,band),d in a.groupby(['camera','band']):
        for phase in ['Gaia','repeat','2024–25','2026fall']:
            if phase not in windows[t.name]:continue
            lo,hi=windows[t.name][phase];ev=d[d.mjd.between(lo,hi)]
            for label,(low,high) in [('previous_season',(lo-365,lo-1)),('following_season',(hi+1,hi+365)),('first_120d_after',(hi+1,hi+120))]:
                b=d[d.mjd.between(low,high)];stats=contrast(ev,b)
                if stats:results.append(dict(t=t.name,cam=cam,band=band,phase=phase,baseline=label,event_n=len(ev),reference_n=len(b),event_min=ev.mjd.min(),event_max=ev.mjd.max(),ref_min=b.mjd.min(),ref_max=b.mjd.max(),delta_uJy=stats[0],se_uJy=stats[1]))
pd.DataFrame(results).to_csv(RECEIPTS/'atlas_adjacent.csv',index=False)

"""Atlas image contrast near Gaia's independently specified maximum. Control = alternating reference nights."""
from common import RECEIPTS
import pandas as pd,numpy as np
p=RECEIPTS/'frames_atlas_0514.csv';d=pd.read_csv(p);d['night']=np.floor(d.mjd).astype(int)
peak=pd.read_csv(RECEIPTS/'clean_transits_0514.csv').query('event').nlargest(1,'diff').mjd.iloc[0]
core=d[d.phase.eq('reference') | (abs(d.mjd-peak)<=60)].copy()
core.loc[core.phase=='event','phase']='gaia_peak'
core.to_csv(RECEIPTS/'frames_atlas_core_0514.csv',index=False)
ctrl=d[d.phase=='reference'].copy()
ctrl.loc[ctrl.night.isin(np.sort(ctrl.night.unique())[::2]),'phase']='baseline_null'
ctrl.to_csv(RECEIPTS/'frames_atlas_null_0514.csv',index=False)

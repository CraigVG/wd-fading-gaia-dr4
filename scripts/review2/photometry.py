"""Season contrasts with the observing night as the sampling unit. ATLAS signed difference flux."""
from common import targets, RECEIPTS,OUT
from astropy.time import Time
import numpy as np,pandas as pd,json
import matplotlib.pyplot as plt
rng=np.random.default_rng(4403)
cut=Time('2026-12-06').mjd
windows={'0558':{'Gaia':(57599,57784),'2024–25':(60600,61000),'fall25':(60930,61000),'2026Jan–Mar':(61041,61131),'2026fall':(61286,cut),'latest30':(cut-30,cut),'latest14':(cut-14,cut)},
         '0738':{'Gaia':(58357,58535),'repeat':(60200,60800)},'0514':{'Gaia':(57781,58208),'core':(57831,58045),'tail':(58195,58210)}}
refs={'0558':(58400,60100),'0738':(59100,59800),'0514':(58394,59070)}
def tdate(m):return Time(float(m),format='mjd').isot[:10]
def night(d):
    d=d.copy();d['w']=1/d.err**2;d['wf']=d.val*d.w;d['night']=np.floor(d.mjd)
    a=d.groupby(['camera','band','night']).agg(w=('w','sum'),wf=('wf','sum'),n=('w','size'),mjd=('mjd','mean')).reset_index()
    a['val']=a.wf/a.w;a['err']=a.w**-.5
    return a
def contrast(a,b):
    if len(a)<2 or len(b)<4:return None
    # Bound deep-night leverage. Block resampling is across nights within each camera/filter.
    def mean(x,nboot=2000):
        v=x.val.values;w=np.minimum(x.w.to_numpy(),np.median(x.w)*3)
        k=rng.integers(0,len(v),size=(nboot,len(v)))
        return np.average(v,weights=w),(v[k]*w[k]).sum(axis=1)/w[k].sum(axis=1),np.sqrt(((w*x.err)**2).sum())/w.sum()
    va,ba,ea=mean(a);vb,bb,eb=mean(b)
    return (va-vb,max(np.std(ba-bb),np.hypot(ea,eb)),va,vb)
def read(t):
    out={}
    path=RECEIPTS/f'atlas_{t.name}.txt'
    if path.exists():
        d=pd.read_csv(path,sep=r'\s+').rename(columns={'###MJD':'mjd','uJy':'val','duJy':'err','err':'quality','F':'band'});d['camera']=d.Obs.str[:3]
        d=d[(d['err']>0)&(d['err']<300)&(d['chi/N']<3)&(d['chi/N']>0)&(d.mjd<cut)&(d.quality==0)]
        out['ATLAS']=night(d)
    data=json.loads((RECEIPTS/f'snad_{t.name}.json').read_text());rows=[]
    for oid,src in data.items():
        meta=src['meta'];fld=meta['fieldid']
        if fld!={'0558':306,'0738':310,'0514':703}[t.name]:continue
        for x in src['lc']:
            if x.get('catflags',0)==0 and x['magerr']>0:
                rows.append(dict(camera=str(fld),band=meta['filter'],mjd=x['mjd'],val=x['mag'],err=x['magerr']))
    out['ZTF']=night(pd.DataFrame(rows))
    return out
def run():
    allrows=[]
    fig,axs=plt.subplots(3,2,figsize=(12,9))
    for index,t in enumerate(targets):
        for survey,d in read(t).items():
            d.to_csv(RECEIPTS/f'nights_{survey}_{t.name}.csv',index=False)
            ax=axs[index,0 if survey=='ATLAS' else 1]
            for (cam,band),alln in d.groupby(['camera','band']):
                base=alln[alln.mjd.between(*refs[t.name])];later_cam=False
                # Some telescopes started after the Gaia event. For WDJ0558 use their own pre-repeat baseline.
                if len(base)<10 and t.name=='0558':
                    base=alln[alln.mjd.between(58700,60200)];later_cam=True
                if len(base)<4:continue
                for phase,(lo,hi) in windows[t.name].items():
                    a=alln[alln.mjd.between(lo,hi)]
                    stats=contrast(a,base)
                    if stats:
                        dm,se,av,bv=stats
                        allrows.append(dict(t=t.name,survey=survey,camera=cam,band=band,phase=phase,n=len(a),nref=len(base),start=tdate(a.mjd.min()),last=tdate(a.mjd.max()),change=dm,se=se,z=dm/se,mean=av,refmean=bv,ref_start=tdate(base.mjd.min()),ref_last=tdate(base.mjd.max())))
                for binid,grp in alln.groupby((alln.mjd//60).astype(int)):
                    v=contrast(grp,base)
                    if v and len(grp)>=3: ax.errorbar(grp.mjd.median(),v[0],yerr=v[1],fmt='.',alpha=.65,color={'o':'darkorange','c':'teal','zg':'forestgreen','zr':'firebrick','zi':'gray'}.get(band))
            ax.axhline(0,color='.5',lw=.6)
            ax.set_title(f'WDJ{t.name} · {survey}');ax.set_ylabel('Difference flux (µJy)' if survey=='ATLAS' else 'Magnitude change');ax.set_xlabel('MJD')
            if survey=='ZTF':ax.invert_yaxis()
    fig.tight_layout();fig.savefig(OUT/'history.png',dpi=145);plt.close(fig)
    pd.DataFrame(allrows).to_csv(RECEIPTS/'contrasts.csv',index=False)
if __name__=='__main__': run()

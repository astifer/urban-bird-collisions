"""Offline analysis of paired posterior draws and independent observational NB2 fits."""
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t,f,nbinom
from threadpoolctl import threadpool_limits
threadpool_limits(1)
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
def load():
    n=pd.read_csv(ROOT/'data/nights.csv',float_precision='round_trip')
    w=pd.read_csv(ROOT/'data/reports.csv.gz',dtype={'utc':str},float_precision='round_trip')
    w['unlimited']=w.code.eq(22000)
    w['f']=w.code.where(~w.unlimited,0)/1000
    w['h']=w.code.where(~w.unlimited)
    w['with_cloud']=w.unlimited&w.few_sct.eq(1)
    w['logF']=np.log2(w.f.clip(lower=.03)).where(~w.unlimited,0)
    w['low']=w.code.le(500)
    w['mid']=w.code.between(501,1500)
    w['high']=w.code.between(1501,3000)
    w['top']=w.code.between(3001,21999)
    return n,w
def joined(n,w,mode):
    mask=w.phase_adj.between(.33,.66,inclusive='left')
    if mode=='unshifted':mask=w.phase.between(.33,.66,inclusive='left')
    if mode=='routine':mask &= w.type.eq('FM-15')
    if mode=='qc15':mask &= w.qc.isin([1,5])
    z=w[mask]
    q=z.groupby('date').agg(F=('f','mean'),U=('unlimited','mean'),valid=('code','size'),
        nU=('unlimited','sum'),raw=('code','mean'),with_cloud=('with_cloud','sum'),minH=('h','min'),
        maxH=('h','max'),low=('low','mean'),mid=('mid','mean'),high=('high','mean'),top=('top','mean'),
        logF=('logF','mean'))
    assert np.allclose(q.raw/1000,q.F+22*q.U,rtol=0,atol=1e-10)
    return n.merge(q,on='date',validate='one_to_one')
def design(x,mode):
    z=x[['year_z','day_z','light','moon','u','v','mig','local']].copy()
    z['day2']=z.day_z**2
    z['v2']=(x.vis==2)*1.
    z['v3']=(x.vis==3)*1.
    for a,b in [('light','mig'),('u','mig'),('moon','light'),('v2','light'),('v3','light'),('v2','mig'),('v3','mig')]:
        z[a+'_'+b]=z[a]*z[b]
    z['intercept']=1.
    fields={'coded':{'cloud':x.cloud},'split':{'F':x.F,'U':x.U},'finite':{'F':x.F},'log':{'logF':x.logF,'U':x.U},
            'bins':{k:x[k] for k in ['low','high','top','U']},'none':{}}[mode]
    for k,v in fields.items():
        z[k]=v
        for j in ['light','mig','moon']:z[k+'_'+j]=v*z[j]
    return z
def fit(x,mode,y=None,start=None,robust=True):
    cov=dict(cov_type='cluster',cov_kwds={'groups':x.year}) if robust else {}
    m=sm.NegativeBinomial(x.y if y is None else y,design(x,mode)).fit(start_params=start,disp=False,gtol=1e-7,maxiter=500,**cov)
    assert m.mle_retvals['converged'] and np.isfinite(m.params).all()
    return m
def vec(m,terms):
    assert set(terms)<=set(m.params.index)
    return np.array([terms.get(k,0) for k in m.params.index])
def vtest(m,v,df):
    b=v@m.params.to_numpy()
    se=np.sqrt(v@m.cov_params().to_numpy()@v)
    return [*np.exp(b+np.array([0,-1,1])*t.ppf(.975,df)*se),2*t.sf(abs(b/se),df)]
def params(g):
    # Exact inverse scaling from archived attributes is already in archive_m.
    unit=g.archive_m.std()/g.cloud.std()/1000
    assert np.allclose(g.archive_m/1000,g.archive_m.mean()/1000+g.cloud*unit,rtol=0,atol=1e-9)
    lo,hi=g.light.quantile([.05,.95])
    return unit,{'L05':(1,lo),'L95':(1,hi),'interaction':(0,hi-lo)}
def comparisons(mode,unit):
    if mode=='coded':return {'4v1':{'cloud':3/unit},'Uv1':{'cloud':21/unit}}
    if mode=='log':return {'4v1':{'logF':2},'Uv1':{'U':1}}
    if mode=='bins':return {k+'_vs_mid':{k:1} for k in ['low','high','top','U']}
    out={'4v1':{'F':3}}
    if mode=='split':out['Uv1']={'U':1,'F':-1}
    return out
def contrast(m,terms,a,b):
    return a*vec(m,terms)+b*vec(m,{k+'_light':v for k,v in terms.items()})
def main():
    n,w=load()
    draws=pd.read_csv(ROOT/'data/draws.csv.gz',float_precision='round_trip')
    x=joined(n,w,'main')
    assert len(x)==len(n)==3193 and (x.archive_m-x.raw).abs().max()<1e-6
    u=joined(n,w,'unshifted')
    assert len(u)==len(x)
    check=x[['date','season','archive_m','raw','F','U','valid','nU','with_cloud','minH','maxH']].merge(
        u[['date','raw','valid','U']].rename(columns={'raw':'unshifted_m','valid':'unshifted_valid','U':'unshifted_U'}),on='date')
    check.to_csv(OUT/'reconciliation.csv',index=False)
    check[(check.raw-check.unshifted_m).abs()>1e-6].to_csv(OUT/'clock_discrepancies.csv',index=False)
    subset=w[w.phase_adj.between(.33,.66,inclusive='left')&w.date.eq('2018-04-28')]
    assert subset.code.tolist()==[1067,1067,22000,22000]
    assert abs(x.loc[x.date.eq('2018-04-28'),'archive_m'].item()-11533.5)<1e-7
    rows=[];audit=[];tests=[];original=[];cv=[]
    for season,g in x.groupby('season'):
        unit,lights=params(g)
        d=draws.query('season==@season')
        for term in ['alpha.cloud','alpha.cloud.light','alpha.light']:
            v=np.quantile(np.exp(d[term]),[.5,.025,.975])
            original.append([season,len(d),term,*v])
        for k,a in comparisons('coded',unit).items():
            for light,(c0,c1) in lights.items():
                z=a['cloud']*(c0*d['alpha.cloud']+c1*d['alpha.cloud.light'])
                rows.append([season,'posterior','coded',len(g),k,light,*np.quantile(np.exp(z),[.5,.025,.975]),None])
        for sub in ['main','unshifted','routine','qc15']:
            h=joined(n[n.season==season],w,sub)
            high=h.raw>10000
            audit.append([season,sub,len(h),h.y.sum(),h.valid.sum(),h.nU.sum(),h.with_cloud.sum(),
                (h.U==0).sum(),h.U.between(0,1,inclusive='neither').sum(),(h.U==1).sum(),high.sum(),
                (high&(h.U>0)).sum(),(h.raw>15000).sum(),h[h.U==0].raw.max(),h.raw.corr(h.U)**2,
                (abs(h.archive_m-h.raw)>1e-6).sum(),unit*1000,g.archive_m.mean()])
        for spec in ['main','unshifted','routine','qc15','no2020','bright','good_visibility']+['omit_'+str(k) for k in sorted(g.year.unique())]:
            h=g
            if spec in ['unshifted','routine','qc15']:h=joined(n[n.season==season],w,spec)
            if spec=='no2020':h=g[g.year<2020]
            if spec=='bright':h=g[g.lit_fraction.round(12)>=.90]
            if spec=='good_visibility':h=g[g.vis==1]
            if spec.startswith('omit_'):h=g[g.year!=int(spec[-4:])]
            modes=['coded','split','finite','log','bins'] if spec=='main' else ['bins'] if spec in ['bright','good_visibility'] else ['split']
            for mode in modes:
                b=h[h.U==0] if mode=='finite' else h
                df=b.year.nunique()-1
                if spec=='good_visibility':
                    tmp=design(b,mode)
                    m=sm.NegativeBinomial(b.y,tmp.loc[:,tmp.abs().sum()>0]).fit(disp=False,maxiter=500,gtol=1e-7,cov_type='cluster',cov_kwds={'groups':b.year})
                    assert m.mle_retvals['converged']
                else:m=fit(b,mode)
                for k,a in comparisons(mode,unit).items():
                    for light,(c0,c1) in lights.items():
                        if spec=='bright' and light!='L95':continue
                        rows.append([season,spec,mode,len(b),k,light,*vtest(m,contrast(m,a,c0,c1),df)])
                if mode=='split' and not spec.startswith('omit_'):
                    R=np.array([vec(m,{'U'+s:1,'F'+s:-22}) for s in ['','_light','_moon','_mig']])
                    for name,D in [('light',R[[1]]),('joint',R),('at_L95',R[[0]]+lights['L95'][1]*R[[1]])]:
                        delta=D@m.params.values;cov=D@m.cov_params().values@D.T
                        stat=delta@np.linalg.solve(cov,delta)/len(D)
                        tests.append([season,spec,name,stat,len(D),df,f.sf(stat,len(D),df)])
        for year,test in g.groupby('year'):
            tr=g[g.year!=year]
            for mode in ['none','coded','split','bins']:
                m=fit(tr,mode,robust=False)
                mu=m.predict(design(test,mode));r=1/m.params.alpha
                loss=-nbinom.logpmf(test.y,r,r/(r+mu))
                cv.append([season,year,mode,len(test),loss.mean(),np.mean(abs(test.y-mu))])
    for rows1,cols,name in [(rows,'season sample model n contrast light ratio lo hi p','contrasts'),
            (tests,'season sample test F df1 df2 p','restrictions'),
            (original,'season draws coefficient ratio lo hi','original'),
            (audit,'season sample n birds valid unlimited few_sct finite mixed all_U above10 above10_U above15 max_noU R2 mismatched scale_m center_m','audit'),
            (cv,'season year model n mean_logloss mae','leave_year_out')]:
        out=pd.DataFrame(rows1,columns=cols.split())
        out.to_csv(OUT/(name+'.csv'),index=False)
        if name in ['audit','original']:print(out.round(5).to_string(index=False))
if __name__=='__main__':main()

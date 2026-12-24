"""Independent checks on the aggregate results and NB2 parameters."""
from pathlib import Path
from collections import defaultdict
import csv,gzip,statistics
import pandas as pd
import numpy as np
from scipy.special import gammaln, digamma
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits
threadpool_limits(1)
root=Path(__file__).resolve().parent
def csvread(name):return pd.read_csv(root/name,float_precision='round_trip')
readings=defaultdict(list)
with gzip.open(root/'data/reports.csv.gz','rt') as f:
    for r in csv.DictReader(f):
        if .33<=float(r['phase_adj'])<.66:readings[r['date']].append(int(r['code']))
a=csvread('data/nights.csv')
q=csvread('results/reconciliation.csv')
assert len(a)==len(readings)==len(q)==3193
assert a.date.is_unique and q.date.is_unique
for row in a.itertuples():
    codes=readings[row.date]
    assert 99999 not in codes and abs(statistics.mean(codes)-row.archive_m)<1e-6
    assert (pd.Timestamp(row.date).year,pd.Timestamp(row.date).day_of_year)==(row.year,row.day)
assert readings['2018-04-28']==[1067,1067,22000,22000]
for s,expected in [('spring',(1405,5292,1737,731,263,411,602,601,525)),('fall',(1788,7823,3371,696,410,682,967,967,839))]:
    grouped=[readings[k] for k in a[a.season==s].date]
    facts=(len(grouped),sum(map(len,grouped)),sum(x.count(22000) for x in grouped),
           sum(max(x)<22000 for x in grouped),sum(min(x)<22000 and max(x)==22000 for x in grouped),
           sum(min(x)==22000 for x in grouped),sum(statistics.mean(x)>10000 for x in grouped),
           sum(statistics.mean(x)>10000 and 22000 in x for x in grouped),sum(statistics.mean(x)>15000 for x in grouped))
    assert facts==expected
    print(s,'confirmed:',facts)
# Check Table 3 independently against the reconciled Midway means and the six
# station extracts. Use regression residuals rather than squared correlation.
expected_sites = {
    'MDW': (1405, 95.3, 601, 602), 'ORD': (1405, 95.9, 643, 643),
    'CYYZ': (743, 96.8, 381, 381), 'CYTZ': (744, 98.6, 422, 422),
    'LGA': (273, 95.4, 113, 113), 'JFK': (273, 95.4, 111, 111),
    'EWR': (273, 95.2, 105, 105),
}
summary = csvread('results/stations.csv').set_index('station', verify_integrity=True)
extra = csvread('data/station_nights.csv')
assert set(summary.index) == set(expected_sites)
assert set(extra.station) == set(expected_sites) - {'MDW'}
assert not extra.duplicated(['station', 'date']).any()
midway = q[q.season == 'spring'].set_index('date')
assert readings['2016-03-12'] == [10668]*4
assert list(midway.index[(midway.raw > 10000) & (midway.U == 0)]) == ['2016-03-12']
for station, expected in expected_sites.items():
    if station == 'MDW':
        means, fractions = midway.raw, midway.U
    else:
        sub = extra[extra.station == station].set_index('date')
        assert (sub.reports > 0).all() and sub.unlimited.between(0, sub.reports).all()
        means, fractions = sub.sum_codes/sub.reports, sub.unlimited/sub.reports
    x = np.column_stack([np.ones(len(means)), fractions])
    residual = means - x @ np.linalg.lstsq(x, means, rcond=None)[0]
    r2 = 1 - (residual**2).sum()/((means - means.mean())**2).sum()
    high = means > 10000
    site = summary.loc[station]
    assert (len(means), round(r2*100, 1), (high & (fractions > 0)).sum(), high.sum()) == expected
    assert abs(r2 - site.r_squared) < 1e-12
    assert (site.nights, site.above_10000_with_22000, site.above_10000) == (expected[0], *expected[2:])
    assert (site.first_year, site.last_year) == (int(min(means.index)[:4]), int(max(means.index)[:4]))
print('Seven stations confirmed by independent regressions and counts.')
# Original published tables S1/S2, printed to three decimals.
orig=csvread('results/original.csv').set_index(['season','coefficient'])
for key,exp in [(('spring','alpha.cloud'),[.739,.671,.810]),(('spring','alpha.cloud.light'),[.863,.788,.943]),
                (('fall','alpha.cloud'),[1.020,.957,1.086]),(('fall','alpha.cloud.light'),[.991,.932,1.055])]:
    assert np.allclose(orig.loc[key,['ratio','lo','hi']],exp,atol=.0005,rtol=0)
v=csvread('results/contrasts.csv')
# Second likelihood implementation with different starting points and centered columns.
# F and U are formed anew from raw codes. Intervals use cluster scores from analytic derivatives.
g=a[a.season=='spring'].copy()
g['ff']=[np.mean([i/1000 if i!=22000 else 0 for i in readings[k]]) for k in g.date]
g['uu']=[readings[k].count(22000)/len(readings[k]) for k in g.date]
L,M,H,U=g.light.values,g.mig.values,g.ff.values,g.uu.values
y=g.y.values
cols=[np.ones(len(y)),L,M,g.local,g.moon,g.u,g.v,g.year_z,g.day_z,g.day_z**2,L*M,g.u*M,g.moon*L]
for c in [2,3]:
    vis=(g.vis==c).astype(float)
    cols.extend([vis,L*vis,M*vis])
for Z in [H,U]:
    Z=Z-Z.mean()
    cols.extend([Z,Z*L,Z*M,Z*g.moon])
X=np.column_stack(cols)
def parts(b):
    logmu=X@b[:-1]
    mu=np.exp(logmu);r=np.exp(b[-1])
    likelihood=gammaln(y+r)-gammaln(r)-gammaln(y+1)+r*np.log(r)+y*logmu-(r+y)*np.log(r+mu)
    weight=(y-mu)*r/(r+mu)
    d=r*(digamma(y+r)-digamma(r)+np.log(r/(r+mu))+1-(y+r)/(r+mu))
    return likelihood,np.column_stack((X*weight[:,None],d))
def obj(b):
    logp,score=parts(b)
    return -logp.sum(),-score.sum(0)
b=minimize(obj,np.zeros(X.shape[1]+1),jac=True,method='BFGS',options={'gtol':1e-6,'maxiter':500}).x
assert np.max(np.abs(obj(b)[1]))<1e-4
step=1e-5
hessian=np.array([(obj(b+delta)[1]-obj(b-delta)[1])/(2*step) for delta in np.eye(len(b))*step])
S=np.array([parts(b)[1][g.year.values==year].sum(0) for year in range(2000,2021)])
jac=S@np.linalg.inv(hessian)
cov=jac.T@jac*(21/20)*(len(y)-1)/(len(y)-len(b))
L1,L2=np.quantile(L,[.05,.95])
from scipy.stats import t
for label,dH,dU in [('4v1',3,0),('Uv1',-1,1)]:
    for light,main,mult in [('L05',1,L1),('L95',1,L2),('interaction',0,L2-L1)]:
        vec=np.zeros(len(b));vec[-9:-7]=[dH*main,dH*mult];vec[-5:-3]=[dU*main,dU*mult]
        effect=np.exp(vec@b+np.array([0,-1,1])*t.ppf(.975,20)*np.sqrt(vec@cov@vec))
        row=v.query('season=="spring" and sample=="main" and model=="split" and contrast==@label and light==@light')
        assert len(row)==1 and np.allclose(effect,row[['ratio','lo','hi']].iloc[0],atol=1e-4,rtol=0),effect
        print('Independent NB2',label,light,effect.round(5))
c=csvread('results/calibration.csv').query('id>0')
assert len(c)==500
print('Simulation frequency',len(c.query('coded<.05 and finite>=.05 and Uv1<.05')))
print('Audit passed.')

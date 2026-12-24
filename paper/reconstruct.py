"""Reconstruct the Chicago analysis from the raw files in Mendeley Data v1.
Run python reconstruct.py PATH_TO_data/final_analysis. No fit to the observed scale.
"""
from pathlib import Path
import sys,gzip,re,struct
import numpy as np
import pandas as pd
import rdata

BASE=Path(__file__).resolve().parent
DATA=BASE/'data'
DATA.mkdir(exist_ok=True)
RESULTS=BASE/'results'
RESULTS.mkdir(exist_ok=True)
def decode(p,s):
    obj=rdata.parser.parse_file(p).object
    names=rdata.conversion.convert(obj.attributes)['names']
    cols=dict(zip(names,obj.value))
    def back(k):
        a=cols[k]
        z=rdata.conversion.convert(a.attributes)
        return a.value*float(z['scaled:scale'][0])+float(z['scaled:center'][0])
    b=pd.DataFrame({k:cols[v].value for k,v in dict(light='count_light_linear',cloud='count_cloud_linear',
       moon='count_moon_linear',u='count_uwind_linear',v='count_vwind_linear',vis='cat_vis',
       mig='migration_regional_log_selected',local='migration_local_log_selected',year_z='count_year_linear',
       day_z='count_date_linear',window='window_number',y='N').items()})
    for key,col in [('year','count_year_linear'),('day','count_date_linear')]:
        numeric=back(col)
        assert abs(numeric-np.rint(numeric)).max()<1e-7
        b[key]=np.rint(numeric).astype(int)
    b['date']=pd.to_datetime(b.year*1000+b.day,format='%Y%j')
    b['archive_m']=back('count_cloud_linear')
    b['lit_fraction']=back('count_light_linear')
    b['season']=s
    assert np.array_equal(np.sort(b.window.unique()),np.arange(1,21))
    assert not b.duplicated(['date','window']).any()
    q=b.groupby('date')
    assert (q.size()==20).all()
    assert (q.nunique().drop(columns=['window','y'])==1).all().all()
    a=q.first().drop(columns='window')
    a['y']=q.y.sum()
    return a
def event(day,lat,lon,sign):
    """UTC minutes after midnight. Two passes, zenith 90.833 deg.
    Solar equations as in the NOAA method used by maptools 1.1-1, sunriset.
    sign +1 for setting, -1 for rising. East longitude is positive.
    """
    rad=np.deg2rad
    epoch=(day-pd.Timestamp('2000-01-01 12:00:00'))/pd.Timedelta(days=1)
    minutes=0.
    for _ in range(2):
        t=(epoch+minutes/1440.)/36525.
        m=rad(357.52911+t*(35999.05029-.0001537*t))
        L=rad((280.46646+t*(36000.76983+.0003032*t))%360)
        e=.016708634-t*(.000042037+.0000001267*t)
        omega=rad(125.04-1934.136*t)
        ob=rad(23+(26+(21.448-t*(46.815+t*(.00059-.001813*t)))/60)/60+.00256*np.cos(omega))
        y=np.tan(ob/2)**2
        eq=4*np.rad2deg(y*np.sin(2*L)-2*e*np.sin(m)+4*e*y*np.sin(m)*np.cos(2*L)
                         -.5*y*y*np.sin(4*L)-1.25*e*e*np.sin(2*m))
        correction=(1.914602-t*(.004817+.000014*t))*np.sin(m)+(.019993-.000101*t)*np.sin(2*m)+.000289*np.sin(3*m)
        lam=L+rad(correction-.00569-.00478*np.sin(omega))
        dec=np.arcsin(np.sin(ob)*np.sin(lam))
        phi=rad(lat)
        angle=np.rad2deg(np.arccos((np.cos(rad(90.833))-np.sin(phi)*np.sin(dec))/(np.cos(phi)*np.cos(dec))))
        minutes=720-4*lon+sign*4*angle-eq
    return day+pd.to_timedelta(minutes,unit='m')
def raw_reports(folder,panel):
    files=sorted(folder.glob('725340-14819-*'))
    assert len(files)==21
    def rows():
        for f in files:
            with f.open('rt',encoding='ascii') as src:
                for line in src:
                    v=line[70:75]
                    if v=='99999':continue
                    yield (line[15:27],float(line[28:34])/1000,float(line[34:41])/1000,line[41:46].strip(),
                           int(v),line[75],int(bool(re.search(r'(FEW|SCT)[0-9]{3}',line.partition('REM')[2].partition(' RMK')[0]))))
    w=pd.DataFrame(rows(),columns=['utc','lat','lon','type','code','qc','few_sct'])
    w['ts']=pd.to_datetime(w.utc,format='%Y%m%d%H%M')
    w['date']=(w.ts+pd.Timedelta(hours=6)).dt.normalize()
    w=w[w.date.isin(panel.index)].copy()
    w['start']=event(w.date-pd.Timedelta(days=1),w.lat,w.lon,1)
    w['end']=event(w.date,w.lat,w.lon,-1)
    w['phase']=(w.ts-w.start)/(w.end-w.start)
    # A sensitivity check motivated by date-to-local-time conversion on DST boundaries.
    def dst_change(d):
        midday=d+pd.Timedelta(hours=16)
        def offset(t):
            return t-t.dt.tz_localize("America/Chicago").dt.tz_convert("UTC").dt.tz_localize(None)
        return offset(midday)-offset(d)
    begin=w.start+dst_change(w.date-pd.Timedelta(days=1))
    finish=w.end+dst_change(w.date)
    w['phase_adj']=(w.ts-begin)/(finish-begin)
    return w[w.phase.between(.24,.75)|w.phase_adj.between(.24,.75)].sort_values(['date','utc']).drop(columns=['ts','start','end'])
def samples(p,season,N):
    # V1-specific XDR stream. Skip two 100000 x N arrays, keep paired draws only.
    with gzip.open(p) as f:
        header=f.read(115)
        assert header[:2]==b'X\n' and struct.unpack_from('>d',header,39)[0]==100000
        modes=[struct.unpack_from('>i',header,i)[0] for i in (71,83,95)]
        assert struct.unpack_from('>I',header,111)[0]==100000*N
        f.seek(115+8*100000*N)
        head=f.read(20806213+8)
        assert struct.unpack('>I',head[-4:])[0]==100000*N
        f.seek(8*100000*N,1)
        tail=f.read()
    values={}
    for buf in (head,tail):
        tag=b'\x00\x00\x03\x0e'+struct.pack('>I',100000)
        for m in re.finditer(tag,buf):
            off=m.end()+800000
            name=re.search(rb'mcarray.{24}([a-z_.]+)\x00',buf[off:off+195],re.S)
            if name:
                values[name[1].decode()]=np.frombuffer(buf,dtype='>f8',count=100000,offset=m.end()).astype(float)
    mask=np.ones(100000,bool)
    for mode,key in zip(modes,['scale.local','scale.timing.migration','scale.timing.weather']):
        assert mode==np.bincount(values[key].astype(int)).argmax()
        mask &= values[key]==mode
    assert modes[-1]==2
    assert mask.sum()==dict(spring=22222,fall=31863)[season]
    print(season,'scales',modes,mask.sum())
    k=['alpha.cloud','alpha.cloud.light','alpha.light','alpha.intercept']
    z=pd.DataFrame({key:values[key][mask] for key in k})
    z['iteration']=np.flatnonzero(mask)+1
    z['season']=season
    return z
def main(root):
    a=root/'cached_analyses'
    panels=[];draws=[]
    for s,k,n in [('spring','spr',1405),('fall','fall',1788)]:
        g=decode(a/f'data.df.{k[:2]}_11Apr2021.rds',s)
        assert len(g)==n
        panels.append(g)
        draws.append(samples(a/f'BLISS_{k}_9Apr2021.rds',s,n))
    panel=pd.concat(panels).sort_index()
    reports=raw_reports(root/'weather/isd/direct',panel)
    panel.to_csv(DATA/'nights.csv')
    reports.to_csv(DATA/'reports.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    pd.concat(draws).to_csv(DATA/'draws.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':main(Path(sys.argv[1]))

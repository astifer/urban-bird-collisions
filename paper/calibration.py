"""Parametric illustration under the coded NB2 model. Rows are independent given X."""
from analyze import *
def main():
    n,w=load()
    g=joined(n[n.season=='spring'],w,'main')
    ref=fit(g,'coded')
    mu=ref.predict()
    theta=1/ref.params.alpha
    unit,lights=params(g)
    A=design(g,'coded')
    B=design(g,'split')
    b0=ref.params.reindex(list(B.columns)+['alpha'],fill_value=0.)
    for suffix in ['','_light','_moon','_mig']:
        beta=ref.params['cloud'+suffix]/unit
        b0['F'+suffix]=beta
        b0['U'+suffix]=22*beta
        b0[suffix[1:] if suffix else 'intercept']-=beta*(g.archive_m.mean()/1000)
    assert np.allclose(B@b0.iloc[:-1],A@ref.params.iloc[:-1])
    rng=np.random.default_rng(417003)
    out=[]
    for i in range(501):
        y=g.y if i==0 else rng.negative_binomial(theta,theta/(theta+mu))
        a=fit(g,'coded',y,ref.params.copy())
        b=fit(g,'split',y,b0.copy())
        out.append([i,vtest(a,vec(a,{'cloud_light':1}),20)[-1],vtest(b,vec(b,{'F_light':1}),20)[-1],
                     vtest(b,vec(b,{'U_light':1,'F_light':-1}),20)[-1],vtest(b,vec(b,{'U_light':1,'F_light':-22}),20)[-1]])
    z=pd.DataFrame(out,columns=['id','coded','finite','Uv1','restriction'])
    z.to_csv(OUT/'calibration.csv',index=False)
    s=z.iloc[1:]
    print(z.iloc[0])
    print('Occurrence',len(s.query('coded<.05 and finite>=.05 and Uv1<.05')), 'out of',len(s))
if __name__=='__main__':main()

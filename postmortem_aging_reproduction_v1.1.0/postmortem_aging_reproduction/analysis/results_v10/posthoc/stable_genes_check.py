# 事后探索（2026-12-22，问题 302）：不校正时显著（FDR<0.05）的基因中，只加 Hardy（H2）后仍显著且同向的“稳定基因”，
# 与活人方向一致的比例是否高于其余基因；按不校正 |t| 的二十分位分层匹配，排除信号强度的影响。t 近似正态。
import json,glob,os,numpy as np,pandas as pd
from scipy import stats
P=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
def fdr(x):
    p=2*stats.norm.sf(abs(x)); q=np.full(len(p),np.nan); i=np.argsort(p); m=len(i); r=p[i]*m/np.arange(1,m+1); q[i]=np.minimum.accumulate(r[::-1])[::-1]; return q<.05
A=lambda v:np.array([np.nan if x is None else x for x in v],float); R=[]
for f in sorted(glob.glob(os.path.join(P,'agecheck_tool/viewer/data/tissue/*.json'))):
    t=json.load(open(f,encoding='utf-8'))
    if not t.get('bench_z'): continue
    h1,h2=A(t['t']['H1']),A(t['t']['H2']); s1,s2=fdr(h1),fdr(h2)
    for b,z in t['bench_z'].items():
        z=A(z); ok=np.isfinite(z)&s1; st=ok&s2&(h1*h2>0); ot=ok&~st; ag=np.sign(h1)==np.sign(z)
        e=np.quantile(abs(h1[ok]),np.linspace(0,1,21)); k=np.clip(np.searchsorted(e,abs(h1),side='right')-1,0,19); num=den=exp=0
        for j in range(20):
            a,c=st&(k==j),ot&(k==j)
            if a.sum() and c.sum()>=10: num+=ag[a].sum(); den+=a.sum(); exp+=a.sum()*ag[c].mean()
        R.append(dict(tissue=t['name'],benchmark=b,n_stable=int(st.sum()),n_other=int(ot.sum()),agree_stable=100*ag[st].mean(),agree_other=100*ag[ot].mean(),
                      n_matched=int(den),matched_stable=100*num/den if den else np.nan,matched_other=100*exp/den if den else np.nan))
d=pd.DataFrame(R); d['diff']=d.matched_stable-d.matched_other
d.to_csv(os.path.join(P,'results_v10/posthoc/stable_genes_check.tsv'),sep='\t',index=False,float_format='%.1f')
print(d.round(1).to_string()); print('raw higher',(d.agree_stable>d.agree_other).sum(),'matched higher',(d['diff']>0).sum(),'of',d['diff'].notna().sum(),'median diff',round(d['diff'].median(),1)); print(d.groupby('tissue')['diff'].mean().round(1).to_string())

"""Independent check of the genomic results (restricted maximum likelihood, no sampling; other random partitions).
Usage: python 09_independent_check.py t|s   (t = tilapia, s = salmon)
Env: DATA_TILAPIA = folder with pheno.txt, genotypes.txt, map_all.txt; DATA_SALMON = folder with geno.salmon.rda, pheno.salmon.rda (needs pyreadr)"""
import os,numpy as np,pandas as pd,sys
from scipy import stats,optimize
R=os.environ.get('DATA_TILAPIA','data_tilapia')+'/'
def qc(M):
    call=np.mean(~np.isnan(M),0); f=np.nanmean(M,0)/2; maf=np.minimum(f,1-f); k=(call>=.95)&(maf>=.05)
    print('mono',(maf==0).sum(),'kept',k.sum(),'miss',np.isnan(M[:,k]).mean()); M=M[:,k]; m=np.nanmean(M,0); return np.where(np.isnan(M),m,M),k
def tilapia():
    P=pd.read_csv(R+'pheno.txt',sep='\t').replace(-999,np.nan); raw=[l.split() for l in open(R+'genotypes.txt')]
    ix={a:i for i,(a,_) in enumerate(raw)}; M=np.array([np.frombuffer(g.encode(),'u1')-48 for _,g in raw],float); mp=pd.read_csv(R+'map_all.txt',sep='\t')
    P['Animal_ID']=P.Animal_ID.astype(str); P=P[P.Animal_ID.isin(ix)]; print('pheno+geno',len(P),'-999 FY',P.Fillet_yield.isna().sum()); P=P[P.Contemporany_group=='A']
    M,k=qc(M[[ix[a] for a in P.Animal_ID]]); return P,M,mp[k],['Harvest_weight','Fillet_yield'],stats.zscore(P.Age.values.astype(float))[:,None]
def salmon():
    import pyreadr,glob
    d={}
    for f in glob.glob(os.environ.get('DATA_SALMON','data_salmon')+'/*salmon*.rda'):
        for k,v in pyreadr.read_r(f).items(): d[k]=v
    return d
def reml(y,X,K):
    n=len(y); q=X.shape[1]; w,U=np.linalg.eigh(K); y2=U.T@y; X2=U.T@X
    def f(l,full=False):
        d=w.clip(0)*np.exp(l)+1; Xd=X2/d[:,None]; A=X2.T@Xd; b=np.linalg.solve(A,Xd.T@y2); r=y2-X2@b; s=(r*r/d).sum()/(n-q)
        if full: return s,b
        return .5*((n-q)*np.log(s)+np.log(d).sum()+np.linalg.slogdet(A)[1])
    l=optimize.minimize_scalar(f,bounds=(-6,4),method='bounded').x; s,b=f(l,True); return np.exp(l),s,b   # Vu/Ve, Ve
def cv(y,X,K,rep=10):
    o=[]; ok=~np.isnan(y); n=len(y)
    for r in range(rep):
        p=np.random.default_rng(r).permutation(n); tr=p[:round(.8*n)]; te=p[round(.8*n):]; tr=tr[ok[tr]]; te=te[ok[te]]
        l,s,b=reml(y[tr],X[tr],K[np.ix_(tr,tr)]); V=K[np.ix_(tr,tr)]*l+np.eye(len(tr)); h=X[te]@b+l*K[np.ix_(te,tr)]@np.linalg.solve(V,y[tr]-X[tr]@b)
        mu=(X[tr]@b).mean(); rm=lambda e:np.sqrt((e**2).mean()); o.append([np.corrcoef(y[te],h)[0,1],rm(y[te]-h),rm(y[te]-h)/y[te].mean(),rm(y[te]-h-mu)/y[te].mean()])
    return np.round(np.mean(o,0),4),np.round(np.std(o,0,ddof=1),4)
def gwas(y,C,M,K,npc,mp=None):
    ok=~np.isnan(y); w,U=np.linalg.eigh(K); X=np.column_stack([np.ones(len(y)),C]+[U[:,-1-i] for i in range(npc)])[ok]; y=y[ok]; n=len(y); Kk=K[np.ix_(ok,ok)]
    l,_,_=reml(y,X,Kk); L=np.linalg.cholesky(Kk*l+np.eye(n)); s=lambda A:np.linalg.solve(L,A); Q,_=np.linalg.qr(s(X)); z=lambda A:A-Q@(Q.T@A); ry=z(s(y)); rM=z(s(M[ok])); ss=(rM**2).sum(0); b2=(rM.T@ry)**2/ss; df=n-X.shape[1]-1
    pv=stats.f.sf(b2/((ry@ry-b2)/df),1,df); lam=np.median(stats.chi2.isf(pv,1))/stats.chi2.ppf(.5,1); m=len(pv); o=np.argsort(pv); bh=(pv[o]<=.05*np.arange(1,m+1)/m); nf=bh.nonzero()[0].max()+1 if bh.any() else 0
    print('nPC',npc,'lambda %.3f'%lam,'Bonf',(pv<.05/m).sum(),'FDR',nf,'max %.2f'%-np.log10(pv.min()),flush=True)
    if mp is not None and nf: print(mp.iloc[o[:nf]].assign(s=-np.log10(pv[o[:nf]]))[['Name','CHR','POS','s']].to_string())
def run(M,Y,names,C,mp):
    Z=(M-M.mean(0))/M.std(0,ddof=1); K=Z@Z.T/Z.shape[1]; n=len(K); sc=np.trace(K)/n-K.mean()
    for t in names:
        y=Y[t].values.astype(float); ok=~np.isnan(y); X=np.column_stack([np.ones(n)]+([C] if C.shape[1] else []))
        l,_,_=reml(y[ok],X[ok],K[np.ix_(ok,ok)]); print('==',t,'n',ok.sum(),'h2 %.3f'%(l*sc/(l*sc+1))); print(' CV COR,RMSE,NRMSE,NRMSE(mean twice)',*cv(y,X,K))
        for k in (0,1,3,5,10): gwas(y,C,M,K,k,mp if k==3 else None)
if sys.argv[1]=='t':
    P,M,mp,nm,C=tilapia(); run(M,P,nm,C,mp); g=M[:,(mp.Name.astype(str)=='32001').values][:,0]; print(P.groupby(g).Harvest_weight.agg(['size','mean']))
else:
    d=salmon(); print({k:v.shape for k,v in d.items()})
    G=[v for k,v in d.items() if 'geno' in k][0]; P=[v for k,v in d.items() if 'pheno' in k][0]; print(P.head(3)); print(G.index[:3])
    G=G.loc[P.ID.astype(str)] ; M,_=qc(G.values.astype(float)); run(M,P,['mean_gill_score','amoebic_load'],np.zeros((len(P),0)),None)
    print('phen cor',P[['mean_gill_score','amoebic_load']].corr().iloc[0,1])

"""Random vs video/time-blocked evaluation (10 replicates each) of the EfficientNetB2 habitat classifier."""
import os; os.environ['TF_CPP_MIN_LOG_LEVEL']='3'
import numpy as np,pandas as pd,tensorflow as tf,cv2
O=os.environ['OUT']; CL=['LCR','MM','RM','UM']; NREP=10
T=pd.read_csv(O+'/frames.csv'); X=np.load(O+'/x224.npy'); y=T.cls.map({c:i for i,c in enumerate(CL)}).values
F0=np.load(O+'/maps.npy').mean((1,2)); FA=np.concatenate([F0[:,None],np.load(O+'/aug.npy')],1)
def split_random(r):
    g=np.random.default_rng(1000+r); s=np.empty(len(T),object)
    for c in CL: i=g.permutation(np.where(T.cls==c)[0]); s[i[:80]]='train'; s[i[80:90]]='val'; s[i[90:]]='test'
    return s
def split_blocked(r):
    s=np.full(len(T),'train',object)
    for c in ('LCR','MM'):                              # one video only: contiguous blocks of 10 frames, 10-frame buffer
        i=np.where(T.cls==c)[0]; te=i[10*r:10*r+10]; v=(r+5)%10; va=i[10*v:10*v+10]; s[te]='test'; s[va]='val'; fr=T.frame.values
        for j in i:
            if s[j]=='train' and min(abs(fr[te]-fr[j]).min(),abs(fr[va]-fr[j]).min())<=10: s[j]='drop'
    clips=sorted(T.loc[T.cls=='RM','clip'].unique())
    s[T['clip']==clips[r%5]]='test'; s[T['clip']==clips[(r+1+r//5)%5]]='val'                 # whole videos
    u=sorted(T.loc[T.cls=='UM','clip'].unique(),key=lambda c:(T['clip']==c).sum()); te,tr=(u[0],u[1]) if r%2==0 else (u[1],u[0])
    i=np.where(T['clip']==tr)[0]; n=max(5,len(i)//8); s[T['clip']==te]='test'; s[i[-n:]]='val'
    if len(i)>30: s[i[-n-10:-n]]='drop'
    return s
def head():
    m=tf.keras.Sequential([tf.keras.Input((1408,)),tf.keras.layers.Dropout(.55),tf.keras.layers.Dense(128,'relu'),tf.keras.layers.Dropout(.55),tf.keras.layers.Dense(4)])
    m.compile(tf.keras.optimizers.Adam(1e-3),tf.keras.losses.SparseCategoricalCrossentropy(from_logits=True),metrics=['accuracy']); return m
def fit(s,r,max_ep=50,pat=10):
    tf.keras.utils.set_random_seed(r); g=np.random.default_rng(r); m=head(); tr=np.where(s=='train')[0]; va=np.where(s=='val')[0]
    n=np.bincount(y[tr],minlength=4); w=(len(tr)/(4*n))[y[tr]]; vw=(len(va)/(4*np.bincount(y[va],minlength=4)))[y[va]]; best=(1e9,None,0); H=[]
    for e in range(max_ep):
        h=m.fit(FA[tr,g.integers(0,FA.shape[1],len(tr))],y[tr],batch_size=16,sample_weight=w,verbose=0).history
        vl,_=m.evaluate(F0[va],y[va],sample_weight=vw,verbose=0); pv=m.predict(F0[va],verbose=0).argmax(1); H.append((r,e+1,h['loss'][0],h['accuracy'][0],vl,(pv==y[va]).mean()))
        if vl<best[0]-1e-4: best=(vl,m.get_weights(),e)
        elif e-best[2]>=pat: break
    m.set_weights(best[1]); return m,H
if __name__=='__main__':
    th=np.stack([cv2.resize(x[49:175],(16,9),interpolation=cv2.INTER_AREA) for x in X]).reshape(len(X),-1).astype('f4')
    R=[];HH=[];CM={}
    for name,sp in (('random',split_random),('blocked',split_blocked)):
        for r in range(NREP):
            s=sp(r); m,H=fit(s,r); te=np.where(s=='test')[0]; tr=np.where(s=='train')[0]; p=m.predict(F0[te],verbose=0).argmax(1)
            d=((th[te][:,None]-th[tr][None])**2).sum(2); nn=y[tr][d.argmin(1)]
            near=[min([abs(T.frame[j]-T.frame[k]) for k in tr if T['clip'][k]==T['clip'][j]] or [np.nan]) for j in te]
            cm=np.zeros((4,4),int); np.add.at(cm,(y[te],p),1); CM.setdefault(name,np.zeros((4,4),int)); CM[name]+=cm; rec=np.diag(cm)/cm.sum(1)
            nr=np.array([(nn[y[te]==k]==k).mean() for k in range(4)])
            R.append(dict(scheme=name,rep=r+1,n_train=len(tr),n_val=int((s=='val').sum()),n_test=len(te),acc=(p==y[te]).mean(),bal_acc=rec.mean(),**{'rec_'+c:rec[k] for k,c in enumerate(CL)},nn_acc=(nn==y[te]).mean(),nn_bal=nr.mean(),same_clip=np.mean(~np.isnan(near)),med_gap=np.nanmedian(near),epochs=len(H),rm_test=T.loc[te][T.cls[te]=='RM']['clip'].iloc[0] if name=='blocked' else '',um_n=int((T.cls[te]=='UM').sum())))
            HH+=[(name,)+h for h in H]; print(R[-1],flush=True)
            if r==0: m.save_weights(O+f'/head_{name}.weights.h5'); np.save(O+f'/split_{name}.npy',s.astype(str))
    pd.DataFrame(R).to_csv(O+'/classification.csv',index=False); pd.DataFrame(HH,columns=['scheme','rep','epoch','loss','acc','val_loss','val_acc']).to_csv(O+'/curves.csv',index=False)
    np.savez(O+'/cm.npz',**CM); print(CM); print(pd.DataFrame(R).groupby('scheme')[['acc','bal_acc','rec_LCR','rec_MM','rec_RM','rec_UM','nn_acc','nn_bal','same_clip','med_gap']].agg(['mean','std']).T.to_string())

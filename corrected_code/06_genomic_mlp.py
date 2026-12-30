"""Multilayer perceptron benchmark on the same 10 training/testing partitions used for GBLUP."""
import os,sys,itertools; os.environ['TF_CPP_MIN_LOG_LEVEL']='3'
import numpy as np,pandas as pd,tensorflow as tf
O=os.environ['OUTG']; R=[]
GRID=list(itertools.product([(64,),(128,64)],[.3,.6],[1e-3,1e-1]))   # hidden layers, dropout, L2 weight decay
def net(p,h,d,w):
    m=tf.keras.Sequential([tf.keras.Input((p,)),tf.keras.layers.Dropout(d/2)])
    for u in h: m.add(tf.keras.layers.Dense(u,'relu',kernel_regularizer=tf.keras.regularizers.l2(w))); m.add(tf.keras.layers.Dropout(d))
    m.add(tf.keras.layers.Dense(1)); m.compile(tf.keras.optimizers.Adam(1e-3),'mse'); return m
for name in sys.argv[1:]:
    P=pd.read_csv(f'{O}/{name}_pheno.csv'); Z=np.fromfile(f'{O}/{name}_pc.bin').reshape(-1,len(P)).T.astype('f4')
    Z=Z/Z[:, :].std()                                                     # PC scores of the standardised SNP matrix (all ranks kept)
    if 'Age' in P: Z=np.column_stack([Z,P.Age.values.astype('f4')])
    part=pd.read_csv(f'{O}/{name}_partitions.csv')
    for t in P.columns[1:3]:
        Y=P[t].values.astype('f4')
        for r in range(1,11):
            te=part.tst[part.rep==r].values-1; tr=np.setdiff1d(np.arange(len(P)),te); tr=tr[~np.isnan(Y[tr])]; te=te[~np.isnan(Y[te])]
            mu,sd=Y[tr].mean(),Y[tr].std(); g=np.random.default_rng(r); q=g.permutation(tr); va,tn=q[:len(q)//8],q[len(q)//8:]; best=(1e9,)
            for cfg in GRID:
                tf.keras.utils.set_random_seed(r); m=net(Z.shape[1],*cfg)
                h=m.fit(Z[tn],(Y[tn]-mu)/sd,epochs=60,batch_size=32,verbose=0,validation_data=(Z[va],(Y[va]-mu)/sd),callbacks=[tf.keras.callbacks.EarlyStopping(monitor='val_loss',patience=8,restore_best_weights=True)])
                v=((m.predict(Z[va],verbose=0)[:,0]-(Y[va]-mu)/sd)**2).mean()
                if v<best[0]: best=(v,cfg,m)
                tf.keras.backend.clear_session() if False else None
            p=best[2].predict(Z[te],verbose=0)[:,0]*sd+mu; e=np.sqrt(((p-Y[te])**2).mean())
            R.append(dict(Data=name,Model='MLP',Rep=r,Trait=t,COR=np.corrcoef(p,Y[te])[0,1],RMSE=e,NRMSE=e/Y[te].mean(),cfg=str(best[1]))); print(R[-1],flush=True); pd.DataFrame(R).to_csv(f'{O}/{sys.argv[1]}_mlp.csv',index=False)
print(pd.DataFrame(R).groupby('Trait')[['COR','RMSE','NRMSE']].agg(['mean','std']))

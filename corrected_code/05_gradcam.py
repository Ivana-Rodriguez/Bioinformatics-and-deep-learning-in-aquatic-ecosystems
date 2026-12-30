"""Grad-CAM for held-out frames of the blocked split, plus an occlusion test of the camera rod / scale bar."""
import os; os.environ['TF_CPP_MIN_LOG_LEVEL']='3'
import importlib.util,numpy as np,cv2,pandas as pd,tensorflow as tf
here=os.path.dirname(os.path.abspath(__file__))
def imp(n): s=importlib.util.spec_from_file_location('m'+n[:2],f'{here}/{n}'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
f=imp('03_image_features.py'); c=imp('04_image_classification.py'); O=c.O; CL=c.CL
A=np.load(O+'/maps.npy'); X=f.X; T=c.T; y=c.y
def poly(ls,w=11):                                  # line segments in 312x175 panel coordinates -> 224 letterbox mask
    m=np.zeros((224,224),np.uint8)
    for a,b,p,q in ls: cv2.line(m,(int(a*.718),int(b*.718+49)),(int(p*.718),int(q*.718+49)),1,w)
    m[:49]=0; m[175:]=0; return m.astype(bool)
ROD={'MM':poly([(62,178,152,120),(152,120,196,68)]),'UM':poly([(50,178,120,96),(120,96,174,132)])}
bar=np.zeros((224,224),bool); bar[49:175]=True      # picture area without the black letterbox bars
def cams(m,idx):
    g=tf.Variable(A[idx].mean((1,2)))
    with tf.GradientTape() as t: s=tf.reduce_sum(tf.gather(m(g,training=False),y[idx],axis=1,batch_dims=1))
    a=t.gradient(s,g).numpy()/49; M=np.maximum(np.einsum('nk,nhwk->nhw',a,A[idx]),0)
    return np.stack([cv2.resize(k,(224,224),interpolation=cv2.INTER_CUBIC).clip(0) for k in M])
out=[];occ=[];ex={}
net=f.build()
Xo=X.copy()
for h,mk in ROD.items():
    for i in np.where(T.cls==h)[0]: Xo[i]=cv2.inpaint(X[i],mk.astype(np.uint8)*255,5,cv2.INPAINT_TELEA)
io=np.where(T.cls.isin(list(ROD)))[0]; Fo=np.concatenate([net.predict_on_batch(f.pre(Xo[io[j:j+16]])).mean((1,2)) for j in range(0,len(io),16)]); pos={i:k for k,i in enumerate(io)}
for r in range(c.NREP):
    s=c.split_blocked(r); m,_=c.fit(s,r); te=np.where(s=='test')[0]; K=cams(m,te); p=m.predict(c.F0[te],verbose=0).argmax(1)
    for h in CL:
        q=np.where(T.cls.values[te]==h)[0]; k=K[q]; inside=k[:,bar].sum()/k.sum(); d=dict(rep=r+1,cls=h,in_picture=inside,area=bar.mean())
        if h in ROD:
            d.update(rod_share=(k[:,ROD[h]].sum()/k[:,bar].sum()),rod_area=ROD[h].sum()/bar.sum()); po=m.predict(Fo[[pos[i] for i in te[q]]],verbose=0).argmax(1)
            d.update(rec=(p[q]==y[te[q]]).mean(),rec_no_rod=(po==y[te[q]]).mean())
        out.append(d)
        if r==0: j=q[len(q)//2]; ex[h]=(te[j],K[j],int(p[j]))
    print(r,flush=True)
D=pd.DataFrame(out); D.to_csv(O+'/gradcam.csv',index=False); print(D.groupby('cls').mean(numeric_only=True).drop(columns='rep').round(3).to_string())
np.savez(O+'/cam_examples.npz',**{h+'_img':X[v[0]] for h,v in ex.items()},**{h+'_cam':v[1] for h,v in ex.items()},**{h+'_norod':Xo[v[0]] for h,v in ex.items()}); print({h:(T['clip'][v[0]],int(T.frame[v[0]]),CL[v[2]]) for h,v in ex.items()})

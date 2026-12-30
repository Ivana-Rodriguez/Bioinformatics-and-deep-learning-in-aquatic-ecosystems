"""Frozen EfficientNetB2 (ImageNet) features for the 400 DeepFish frames + 8 augmented copies of each.
Env: DATA_IMG = folder with LCR/ MM/ RM/ UM/, WEIGHTS = EfficientNetB2 ImageNet weights (.npz), OUT = output folder"""
import os,re,glob,time,sys; os.environ['TF_CPP_MIN_LOG_LEVEL']='3'
import numpy as np,cv2,pandas as pd,tensorflow as tf
D=os.environ['DATA_IMG']; O=os.environ['OUT']; CL=['LCR','MM','RM','UM']; S=224
rows=[]
for c in CL:
    for f in glob.glob(f'{D}/{c}/**/*.jpg',recursive=True):
        clip,fr=re.match(r'(.*)_f(\d+)$',os.path.basename(f)[:-4]).groups(); rows.append((c,clip,int(fr),f))
T=pd.DataFrame(rows,columns=['cls','clip','frame','path']).sort_values(['cls','clip','frame']).reset_index(drop=True); T.to_csv(O+'/frames.csv',index=False)
def box(im,s=S):                                    # letterbox to a square, as in the original pipeline
    h,w=im.shape[:2]; k=s/max(h,w); r=cv2.resize(im,(round(w*k),round(h*k)),interpolation=cv2.INTER_AREA)
    o=np.zeros((s,s,3),np.uint8); y=(s-r.shape[0])//2; x=(s-r.shape[1])//2; o[y:y+r.shape[0],x:x+r.shape[1]]=r; return o
X=np.stack([box(cv2.cvtColor(cv2.imread(p),cv2.COLOR_BGR2RGB)) for p in T.path]); np.save(O+'/x224.npy',X)
def build():
    m=tf.keras.applications.EfficientNetB2(include_top=False,weights=None,input_shape=(S,S,3))
    P=np.load(os.environ['WEIGHTS'])                    # ImageNet weights (EfficientNet-PyTorch b2) as named arrays, same block order as Keras
    conv=[k for k in P.files if re.search(r'(conv\w*|_se_reduce|_se_expand)\.weight$',k) and 'depthwise' not in k]; dw=[k for k in P.files if k.endswith('_depthwise_conv.weight')]; bn=[k[:-7] for k in P.files if re.search(r'bn\d\.weight$',k)]
    ic,idw,ib=iter(conv),iter(dw),iter(bn)
    for l in m.layers:
        t=type(l).__name__
        if t=='Conv2D': k=next(ic); w=[P[k].transpose(2,3,1,0)]; l.set_weights(w+([P[k[:-6]+'bias']] if l.use_bias else []))
        elif t=='DepthwiseConv2D': l.set_weights([P[next(idw)].transpose(2,3,0,1)])
        elif t=='BatchNormalization': k=next(ib); l.set_weights([P[k+'.'+x] for x in ('weight','bias','running_mean','running_var')])
    assert all(next(i,None) is None for i in (ic,idw,ib)); m.trainable=False
    return m
mean=np.array([.485,.456,.406],'f4'); std=np.array([.229,.224,.225],'f4')
pre=lambda x:255*((x.astype('f4')/255-mean)/std)    # network divides by 255 internally
def aug(im,rng):                                    # rotation, zoom, shift, horizontal flip, brightness/contrast
    M=cv2.getRotationMatrix2D((S/2,S/2),rng.uniform(-10,10),rng.uniform(.9,1.1)); M[:,2]+=rng.uniform(-.05,.05,2)*S
    o=cv2.warpAffine(im,M,(S,S)); o=o[:,::-1] if rng.random()<.5 else o
    return np.clip(o.astype('f4')*rng.uniform(.8,1.2)+rng.uniform(-15,15),0,255).astype(np.uint8)
if __name__=='__main__':
    m=build(); print(T.groupby(['cls','clip']).size())
    if len(sys.argv)>1:                             # check: ImageNet classes predicted for two ordinary photographs
        from sklearn.datasets import load_sample_images
        P=np.load(os.environ['WEIGHTS']); I=load_sample_images().images
        g=m.predict(pre(np.stack([box(i[:,106:533]) for i in I])),verbose=0).mean((1,2)); L=g@P['_fc.weight'].T+P['_fc.bias']; p=np.exp(L-L.max(1,keepdims=True)); p/=p.sum(1,keepdims=True)
        for q in p: print([(int(j),round(float(q[j]),3)) for j in q.argsort()[::-1][:4]])
        sys.exit()
    t=time.time(); A=m.predict(pre(X),batch_size=16,verbose=0); np.save(O+'/maps.npy',A); rng=np.random.default_rng(0)
    F=[]
    for k in range(8):
        F.append(np.concatenate([m.predict_on_batch(pre(np.stack([aug(i,rng) for i in X[j:j+16]]))).mean((1,2)) for j in range(0,len(X),16)])); print(k,round(time.time()-t),flush=True)
    np.save(O+'/aug.npy',np.stack(F,1))

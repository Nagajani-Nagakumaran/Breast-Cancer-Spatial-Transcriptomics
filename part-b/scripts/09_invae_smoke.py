#!/usr/bin/env python3
"""Synthetic-only FinVAE runtime and category-transfer probe."""
import importlib.metadata as im
import inspect,json,random
import numpy as np
import pandas as pd
import torch
from anndata import AnnData
from inVAE import FinVAE
SEED=20261212
random.seed(SEED); np.random.seed(SEED); torch.manual_seed(SEED); torch.set_num_threads(2)
rng=np.random.default_rng(SEED)
def make(n,age=('under40','40plus'),fraction=('stroma','epithelial'),drop=None):
    a=np.resize(age,n); b=np.resize(np.repeat(fraction,3),n)
    rate=np.ones((n,60))*2
    rate[:,0:10]+= (a=='40plus')[:,None]*2
    rate[:,10:20]+= (b=='epithelial')[:,None]*2
    obs=pd.DataFrame({'age_band':pd.Categorical(a),'fraction':pd.Categorical(b)},index=[f'cell{i}' for i in range(n)])
    if drop: obs=obs.drop(columns=drop)
    return AnnData(rng.poisson(rate).astype(np.float32),obs=obs,var=pd.DataFrame(index=[f'g{i}' for i in range(60)]))
def array(z):
    if hasattr(z,'detach'): z=z.detach().cpu().numpy()
    return np.asarray(z)
def encode(model,data):
    out={}
    for typ,dim in [('full',20),('invariant',15),('spurious',5)]:
        z=array(model.get_latent_representation(data.copy(),latent_type=typ))
        if z.shape!=(data.n_obs,dim) or not np.isfinite(z).all(): raise ValueError(f'{typ}: invalid shape/values {z.shape}')
        out[typ]=list(z.shape)
    return out
train=make(512); known=make(96)
print('FinVAE constructor:',inspect.signature(FinVAE),flush=True)
print('FinVAE train:',inspect.signature(FinVAE.train),flush=True)
print('FinVAE latent:',inspect.signature(FinVAE.get_latent_representation),flush=True)
model=FinVAE(adata=train,layer=None,inv_covar_keys={'cont':[],'cat':['age_band']},spur_covar_keys={'cont':[],'cat':['fraction']},latent_dim_inv=15,latent_dim_spur=5,device='cpu',decoder_dist='nb')
model.train(n_epochs=2,lr_train=.001,weight_decay=.0001)
result={'versions':{k:im.version(k) for k in ['inVAE','torch','scanpy','anndata','numpy','pandas','scipy']},'known_train':encode(model,train),'known_heldout':encode(model,known),'probes':{}}
for name,q in [('unseen_fraction',make(96,fraction=('new_fraction',))),('missing_fraction',make(96,drop=['fraction'])),('unseen_age',make(96,age=('new_age',))),('missing_age',make(96,drop=['age_band']))]:
    try: result['probes'][name]={'status':'finite_output','shapes':encode(model,q)}
    except Exception as e: result['probes'][name]={'status':'unsupported_or_error','error':f'{type(e).__name__}: {e}'}
result['known_heldout_after_probes']=encode(model,known)
result['real_expression_accessed']=False
print(json.dumps(result,indent=2)); print('SYNTHETIC KNOWN-CATEGORY SMOKE PASS')

"""Frozen input tables and conditional resampling helpers."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata, beta

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / 'analysis'  # per-sample inputs and result tables from Online Resource 2
SEED = 56127
REGISTRY = json.loads((ROOT/'gene_sets/gene_set_registry.json').read_text(encoding='utf-8-sig'))['records']
PANELS = {r['id']: set(r['genes']) for r in REGISTRY if r['category']=='NET'}
MEMBERS = set().union(*PANELS.values())
assert (len(PANELS),len(MEMBERS))==(22,580)


def table(path, index=None):
    return pd.read_csv(ROOT/f'{path}.tsv',sep='\t',index_col=index,low_memory=False)


def write(out,name,frame):
    out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(frame).to_csv(out/f'{name}.tsv',sep='\t',index=False,na_rep='NA',float_format='%.9g')


def strata(frame, exact, quantiles):
    """Make empirical quantile groups within immutable coverage classes."""
    keys = frame[list(exact)].copy()
    if not exact:
        keys['_all']=0
    groups=keys.groupby(list(keys),dropna=False,sort=False).indices
    for feature,bins in quantiles.items():
        col=np.zeros(len(frame),dtype=int)
        for ix in groups.values():
            x=frame[feature].iloc[ix].to_numpy()
            if not np.isfinite(x).all():
                raise ValueError(f'Missing matching feature: {feature}')
            col[ix]=np.minimum(bins-1,((rankdata(x)-1)*bins/len(ix)).astype(int))
        keys[feature]=col
    return keys.groupby(list(keys),dropna=False,sort=False).ngroup().to_numpy(dtype=int)


def group_draws(rng,pool,n,draws):
    """Independent ordered draws, one-to-one within each realization."""
    if n>len(pool): raise ValueError('A matching stratum is smaller than the target')
    return np.array([rng.choice(pool,n,replace=False) for _ in range(draws)],dtype=np.int32)


def matched(rng,keys,targets,draws,eligible=None,fallback=False):
    result=np.empty((draws,len(targets)),dtype=np.int32)
    if eligible is None: eligible=np.ones(len(keys),bool)
    fallback_slots=0
    for key in sorted(set(keys[targets])):
        positions=np.flatnonzero(keys[targets]==key)
        pool=np.flatnonzero((keys==key)&eligible)
        if len(pool)<len(positions) and fallback:
            pool=np.flatnonzero(keys==key)
            fallback_slots+=len(positions)
        result[:,positions]=group_draws(rng,pool,len(positions),draws)
    return result,fallback_slots


def rho_rows(x,y):
    a=rankdata(x,axis=-1);b=rankdata(y,axis=-1)
    a-=a.mean(axis=-1,keepdims=True);b-=b.mean(axis=-1,keepdims=True)
    den=np.sqrt(np.sum(a*a,axis=-1)*np.sum(b*b,axis=-1))
    num=np.sum(a*b,axis=-1)
    return np.divide(num,den,out=np.full_like(num,np.nan,dtype=float),where=den>0)


def tails(values, observed):
    v=np.asarray(values,dtype=float);v=v[np.isfinite(v)];n=len(v)
    if not n or not np.isfinite(observed):
        return dict(observed=observed,n_valid=n)
    lo,hi=np.quantile(v,[.025,.975]); center=v.mean()
    p={}
    for side,k in [('upper',int(sum(v>=observed))),('lower',int(sum(v<=observed)))]:
        p.update({f'k_{side}':k,f'p_{side}':(k+1)/(n+1),
                  f'mc_lo_{side}':beta.ppf(.025,k,n-k+1) if k else 0.,
                  f'mc_hi_{side}':beta.ppf(.975,k+1,n-k) if k<n else 1.})
    return dict(observed=observed,n_valid=n,reference_mean=center,reference_q025=lo,reference_q975=hi,
                difference=observed-center,p_two_sided=min(1.,2*min(p['p_upper'],p['p_lower'])),**p)


def developmental():
    data=table('panel_maturity/all_measured_gene_trajectories','gene')
    stages=['P/M','MM','BN','SN','PMN']
    for assay in ['rna','lfq']:
        data[f'{assay}_detection']=data[[f'{assay}_{s}_n' for s in stages]].sum(axis=1,min_count=1)
        data[f'{assay}_baseline']=data[[f'{assay}_P/M',f'{assay}_MM']].max(axis=1)
    data['granule']=data.independent_fraction_dominant.fillna('unannotated')
    data['decline']=data.rna_PMN_vs_early.le(-1)&data.rna_SN_vs_early.le(-1)
    return data

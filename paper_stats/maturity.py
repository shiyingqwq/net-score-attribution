"""Structure-preserving developmental labels and exact leave-one-out scores."""
import argparse
from math import lgamma, log
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from stats_base import DATA, SEED, PANELS, MEMBERS, developmental, group_draws, strata, table, tails, rho_rows, write

METHODS=['equal_weight','rank']


def score_signs(meta,panels):
    """Score unchanged samples and assay universes for original and deletion panels."""
    signs=[]; blocks=[]
    group_cols=['study','platform']
    donor_groups=meta.groupby(group_cols+['donor'],sort=False).indices
    grouped={}
    for (study,platform,_),ix in donor_groups.items():grouped.setdefault((study,platform),[]).append(ix)
    for i in range(len(meta)):
        z=np.load(DATA/'inputs'/f'state_{i+1:02d}.npz');genes=pd.Index(z['genes']);c=z['counts']
        r=rankdata(c,axis=0);e=np.log2(1+c/c.sum(axis=0)*1e6)
        w=r**.25;rw=r*w; n=len(r);total=n*(n+1)/2
        scores=np.full((len(panels),2),np.nan)
        for i,(key,subset) in enumerate(panels):
            ids=np.flatnonzero(genes.isin(subset))
            if len(ids):
                score=(rw[ids].sum(axis=0)/w[ids].sum(axis=0)-(total-r[ids].sum(axis=0))/(n-len(ids)))/n
                scores[i]=[np.diff(e[ids].mean(axis=0))[0],np.diff(score)[0]]
        signs.append(scores)
    x=np.asarray(signs)
    for donors in grouped.values():
        z=np.array([np.nanmean(x[ix],axis=0) for ix in donors]);n=np.isfinite(z).sum(axis=0)
        blocks.append(np.divide(np.nansum(np.sign(z),axis=0),n,out=np.full(n.shape,np.nan),where=n>=3))
    return x,np.nanmedian(blocks,axis=0)


def run(out,n):
    m=table('panel_maturity/panel_maturity_and_lupus','panel_id')
    panel_keys=m.query('n_development_evaluable>=3').maturity_equal_weight.dropna().index.tolist()
    assert len(panel_keys)==15
    data=developmental().sort_index()
    q=data.loc[data.index.isin(MEMBERS)&data.lfq_both_evaluable.eq(True)].copy()
    q=q.dropna(subset=['rna_baseline','lfq_baseline','rna_detection','lfq_detection'])
    members=np.array([q.index.isin(PANELS[k]) for k in panel_keys]).T
    denom=members.sum(axis=0);flag=q.lfq_retained_both.eq(True).to_numpy();counts=flag.astype(float)@members
    original=m.loc[panel_keys,['maturity_equal_weight','maturity_rank']].to_numpy()
    assert np.all(denom==m.loc[panel_keys,'n_development_evaluable'])
    assert np.allclose(counts/denom,m.loc[panel_keys,'fraction_strict_retained'])
    obs=rho_rows(counts[None,:]/denom,original.T)
    rng=np.random.default_rng(SEED+3); out_rows=[]; raw=[]; spaces=[]
    for name,exact in [('expression_coverage',[]),('plus_granule',['granule'])]:
        labels=strata(q,exact,{'rna_baseline':3,'lfq_baseline':3,'lfq_detection':2,'rna_detection':2})
        y=np.tile(flag,(n,1)); mixed=0; support=0.; groups=0
        for k in np.unique(labels):
            i=np.flatnonzero(labels==k);hits=int(flag[i].sum())
            if 0<hits<len(i):
                mixed+=len(i);groups+=1
                support+=(lgamma(len(i)+1)-lgamma(hits+1)-lgamma(len(i)-hits+1))/log(10)
                sel=group_draws(rng,i,hits,n);y[:,i]=False;y[np.arange(n)[:,None],sel]=True
        spaces.append(dict(background=name,n_eligible_union=len(q),n_groups=len(set(labels)),n_exchangeable=mixed,
                           n_mixed_groups=groups,log10_support=support,strict_count=int(flag.sum())))
        rand=y.astype(float)@members/denom
        for idx,method in enumerate(METHODS):
            rs=rho_rows(rand,original[:,idx]);out_rows.append(dict(background=name,method=method,n_draws=n,**tails(rs,obs[idx])))
            raw.append(pd.DataFrame(dict(background=name,method=method,draw=np.arange(1,n+1),rho=rs)))
    records=[]
    def record(kind,drop,new_n,new_counts,state,extra=0):
        keep=new_n>=3
        for idx,method in enumerate(METHODS):
            rho=rho_rows(new_counts[keep]/new_n[keep],state[keep,idx]);dropped=np.array(panel_keys)[~keep].tolist()
            if kind=='panel':dropped=[drop]
            records.append(dict(analysis=kind,omitted=drop,method=method,n_panels=int(keep.sum()),rho=rho,
                                delta=rho-obs[idx],lost_panels=';'.join(dropped),n_affected_panels=extra))
    for j,k in enumerate(panel_keys):
        d=denom.copy();d[j]=0;record('panel',k,d,counts,original,1)
    # Changes in state include any member of these 15 panels, even if its development is unevaluable.
    present=set().union(*(PANELS[k] for k in panel_keys)); scheduled=[]
    for gene in sorted(present):
        for j,k in enumerate(panel_keys):
            if gene in PANELS[k]:scheduled.append(((gene,j),PANELS[k]-{gene}))
    baseline=[((None,j),PANELS[k]) for j,k in enumerate(panel_keys)]
    meta=pd.read_csv(DATA/'inputs/state_profiles.tsv',sep='\t',dtype={'donor':str})
    effects,bas=score_signs(meta,baseline+scheduled)
    if not np.allclose(bas[:len(panel_keys)],original):
        raise ValueError(f'Frozen maturity balances differ\n{bas[:len(panel_keys)]}\n{original}')
    frozen=table('readouts/state_sample_effects').query("axis=='immaturity_AZU1_LTF' and marker_mode=='S2_NET_members_removed'")
    for j,key in enumerate(panel_keys):
        matrix=frozen.query('panel_id==@key').pivot(index='sample_id',columns='method',values='effect')
        expect=matrix.reindex(meta.sample_id)[METHODS].to_numpy()
        if not np.allclose(expect,effects[:,j,:],equal_nan=True,atol=1e-12):raise ValueError(f'Sample differences for {key}')
    table_state={k:bas[len(baseline)+i] for i,(k,_) in enumerate(scheduled)}
    for gene in sorted(present):
        code=q.index.get_indexer([gene])[0]
        d=denom.copy();c=counts.copy()
        if code!=-1:d-=members[code];c-=members[code]&flag[code]
        state=original.copy();affected=0
        for j,k in enumerate(panel_keys):
            if (gene,j) in table_state:state[j]=table_state[gene,j];affected+=1
        record('gene_composition_only',gene,d,c,original,affected)
        record('gene_composition_and_rescore',gene,d,c,state,affected)
    sens=pd.DataFrame(records)
    summaries=sens.groupby(['analysis','method']).agg(n_runs=('rho','size'),min_rho=('rho','min'),max_rho=('rho','max'),
                    min_panels=('n_panels','min'),max_panels=('n_panels','max')).reset_index()
    for name,obj in [('C_permutation',out_rows),('C_draws',pd.concat(raw)),('C_exchangeability',spaces),
                     ('C_leave_one_out',sens),('C_sensitivity_summary',summaries)]:write(out,name,obj)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('draws',type=int);a=cli.parse_args()
    run(DATA/('pilot' if a.draws==999 else 'results'),a.draws)

"""Lupus matched backgrounds (A) and cross-study concordance (D)."""
import argparse
from hashlib import sha256
import re
import numpy as np
import pandas as pd
from scipy.stats import kendalltau, rankdata
from stats_base import ROOT, SEED, PANELS, MEMBERS, developmental, rho_rows, table, tails, write


def read_lupus_expression():
    path = ROOT / "readouts" / "data" / "sle18.xlsx"
    expected = "9ca099ec524d5abd68fab365149895b3fe9b6962d19dc4688a0b5c1f01247d07"
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("GSE139358 workbook checksum does not match the frozen study input.")
    workbook = pd.read_excel(path, header=5, usecols=list(range(19)), na_values=["?"]).dropna()
    matrix = workbook.iloc[:, 1:].copy()
    matrix.index = pd.Index(workbook.ID).fillna("").str.strip()
    matrix = matrix.loc[matrix.index != ""]
    if matrix.index.has_duplicates:
        matrix = matrix.groupby(level=0, sort=False).mean()
    values = matrix.to_numpy()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Abundance must be nonnegative and finite.")
    return matrix


def lupus(out,n):
    raw=read_lupus_expression()
    x=np.log2(1+raw)
    arms=[{re.search(r'LDG_(\d+)_',s)[1]:s for s in x if s.endswith('CD10_'+label)} for label in ('neg','pos')]
    neg,pos=arms; assert set(neg)==set(pos) and len(neg)==6
    columns=sorted(neg)
    base=x[[neg[u] for u in columns]].to_numpy();exposed=x[[pos[u] for u in columns]].to_numpy()
    delta=pd.DataFrame(exposed-base,index=x.index,columns=columns)
    dev=developmental(); frozen=table('panel_maturity/panel_maturity_and_lupus','panel_id')
    union=dev.join(pd.DataFrame(dict(lupus_baseline=base.mean(axis=1),lupus_detected=(base>0).sum(axis=1),
                    lupus_mean=delta.mean(axis=1)),index=x.index),how='inner')
    qualified=union.loc[union.lfq_both_evaluable.eq(True)&union.lfq_class.ne('insufficient_coverage')].copy()
    qualified=qualified.dropna(subset=['rna_baseline','lfq_detection','lfq_class']).sort_index()
    qualified['is_net']=qualified.index.isin(MEMBERS)
    write(out,'A_universe',qualified.rename_axis('gene').reset_index()[['gene','lfq_class','decline','granule','lupus_baseline','lupus_detected',
                                                    'rna_baseline','lfq_detection','lupus_mean','is_net']])
    rng=np.random.default_rng(SEED+1); rows=[]; desc=[]; balance=[]; donor=[]; raw_draws=[]
    decline=qualified.decline.to_numpy(); values=qualified.lupus_mean.to_numpy(); candidates=~qualified.is_net.to_numpy()
    original_decline=dev.index[dev.decline]
    for panel,genes in PANELS.items():
        measured=delta.index[delta.index.isin(genes)]; count=len(measured)
        actual=delta.loc[measured].mean(axis=0)
        old_component=delta.loc[measured.intersection(original_decline)].sum(axis=0)/count
        assert np.isclose(actual.mean(),frozen.loc[panel,'lupus_equal_weight'])
        assert np.isclose(old_component.mean(),frozen.loc[panel,'lupus_any_early_rna_fall_component'])
        target=np.flatnonzero(qualified.index.isin(genes)); m=len(target)
        unknown=measured.difference(qualified.index[target]); unknown_component=delta.loc[unknown].sum(axis=0)/count
        declining=target[decline[target]]; down_genes=qualified.index[declining]
        full_qualified=delta.loc[qualified.index[target]]
        for donor_id in columns:
            dc=delta.loc[down_genes,donor_id].sum()/count
            qc=full_qualified[donor_id].sum()/count
            donor.append(dict(panel_id=panel,donor=donor_id,decline_contribution=dc,other_classified=qc-dc,
                              unclassified=unknown_component[donor_id],complete_effect=actual[donor_id],
                              original_RNA_decline_contribution=old_component[donor_id]))
        desc.append(dict(panel_id=panel,n_frozen=len(genes),n_lupus=count,n_classified=m,n_unclassified=len(unknown),
                         n_declining=len(declining),observed_total=actual.mean(),
                         unclassified_contribution=unknown_component.mean(),original_decline_contribution=old_component.mean()))
        if not m: continue
        cols=['lupus_baseline','lupus_detected','rna_baseline','lfq_detection']
        feat=qualified[cols].to_numpy(); scale=feat.std(axis=0);scale[scale==0]=1
        for design,exact in [('expression_coverage',False),('plus_granule',True)]:
            keys=qualified.granule.to_numpy() if exact else np.ones(len(qualified),int)
            pools=[]
            for k in sorted(set(keys[target])):
                locations=np.flatnonzero(keys[target]==k); pool=np.flatnonzero(candidates&(keys==k))
                pools.append((locations,pool))
            if any(len(pool)<len(positions) for positions,pool in pools):
                rows.append(dict(panel_id=panel,background=design,statistic='no_feasible_match',n_draws=n));continue
            draws=np.empty((n,m),dtype=np.int32)
            for loc,pool in pools:
                draws[:,loc]=pool[unique_near(rng,feat[pool],feat[target[loc]],n,scale=scale,bandwidth=.30)]
            for feature in cols:
                v=qualified[feature].to_numpy(); ref=v[draws].mean();obs=v[target].mean();sd=v.std()
                balance.append(dict(panel_id=panel,background=design,feature=feature,observed=obs,reference=ref,
                                    smd=(obs-ref)/sd if sd else 0,match_rule='nearest without replacement',
                                    n_classified=m,n_background=int(candidates.sum()),
                                    minimum_pool_ratio=min(len(pool)/len(loc) for loc,pool in pools)))
            def metrics(ix):
                status=decline[ix]; v=values[ix]; k=status.sum(axis=-1); summed=(v*status).sum(axis=-1)
                return dict(decline_fraction=k/m,decline_mean_change=np.divide(summed,k,out=np.full_like(summed,np.nan),where=k>0),
                            decline_contribution=summed/count,other_classified=(v*~status).sum(axis=-1)/count,
                            classified_contribution=v.sum(axis=-1)/count)
            ref=metrics(draws); obs=metrics(target[None,:])
            for metric,v in ref.items():
                rows.append(dict(panel_id=panel,background=design,statistic=metric,n_draws=n,**tails(v,obs[metric][0])))
            raw_draws.append(pd.DataFrame(dict(panel_id=panel,background=design,draw=np.arange(1,n+1),**ref)))
    for name,obj in [('A_observed',desc),('A_match_balance',balance),('A_donor_contributions',donor),
                     ('A_summary',rows),('A_draws',pd.concat(raw_draws,ignore_index=True))]:write(out,name,obj)


def unique_near(rng,source,target,n,scale=None,bandwidth=.65):
    if scale is None:
        scale=np.vstack([source,target]).std(axis=0);scale[scale==0]=1
    distance=np.sum(((source[None,:,:]-target[:,None,:])/scale)**2,axis=-1)
    k=min(len(source),max(48,len(target)+2)); ix=np.argsort(distance,axis=1)[:,:k]
    ans=np.empty((n,len(target)),dtype=np.int32); used=np.zeros((n,len(source)),bool)
    order=np.argsort(np.sum(distance<2,axis=1),kind='stable')
    for i in order:
        nearest=ix[i]; d=distance[i,nearest]; weights=np.exp(-(d-d.min())/bandwidth).clip(1e-100)
        cumulative=np.cumsum(weights*(~used[:,nearest]),axis=1)
        j=(cumulative<=rng.random((n,1))*cumulative[:,-1:]).sum(axis=1)
        ans[:,i]=nearest[j];used[np.arange(n),ans[:,i]]=True
    return ans


def comparative_stats(x):
    r1,p1,r2,p2=np.moveaxis(x,-1,0); g1=p1-r1;g2=p2-r2
    result={}
    for name,a,b in [('RNA',r1,r2),('protein',p1,p2),('gap',g1,g2)]:
        result[f'{name}_rho']=rho_rows(a,b)
        result[f'{name}_same_direction']=(np.sign(a)==np.sign(b)).mean(axis=-1)
    return result


def rank_residuals(x):
    ra,pa,rb,pb=x.T
    design=np.column_stack([np.ones(len(x)),rankdata(ra),rankdata(rb)])
    gap=np.column_stack([rankdata(pa-ra),rankdata(pb-rb)])
    resid=gap-design@np.linalg.lstsq(design,gap,rcond=None)[0]
    return np.corrcoef(resid.T)[0,1]


def atlas(out,n):
    dev=developmental(); ext=table('atlas_data/atlas_all_gene_stage_values','gene')
    stage=table('atlas_data/stage_value_counts','gene')
    endpoints=['rna_PMN_vs_early','lfq_PMN_vs_early','rna_delta_PMN','pro_delta_PMN']
    q=dev.join(ext[['rna_delta_PMN','pro_delta_PMN']],how='inner').dropna(subset=endpoints).sort_index()
    stage=pd.DataFrame({assay+'_atlas_detection':stage.filter(regex=f'^{assay}_').sum(axis=1) for assay in ('rna','protein')})
    q=q.join(stage)
    q['d2_discovery_strict']=q.lfq_retained_both.eq(True)&q.copies_retained_both.eq(True)
    ev=table('atlas_data/frozen_580_external_evidence','gene')
    frozen=ev.index[ev.frozen_29.eq(True)]
    groups={'all_NET':q.loc[q.index.isin(MEMBERS)],'frozen_candidates':q.loc[q.index.isin(frozen)]}
    assert [len(x) for x in groups.values()]==[229,22]
    rng=np.random.default_rng(SEED+4); obs=[]; comparisons=[]; balance=[]; raws=[]; covariances=[]; permutations=[]
    for name,subset in groups.items():
        x=subset[endpoints].to_numpy(); metrics=comparative_stats(x); partial=rank_residuals(x)
        r1,p1,r2,p2=x.T
        for modality,a,b in [('RNA',r1,r2),('protein',p1,p2),('gap',p1-r1,p2-r2)]:
            obs.append(dict(group=name,measurement=modality,n=len(x),rho=metrics[modality+'_rho'],
                            same_direction=metrics[modality+'_same_direction'],kendall_tau=kendalltau(a,b).statistic,
                            gap_rank_RNA_adjusted=partial if modality=='gap' else np.nan))
        cov=lambda a,b:float(np.cov(a,b,ddof=1)[0,1])
        terms={'protein_protein':cov(p1,p2),'RNA_RNA':cov(r1,r2),'minus_protein_RNA':-cov(p1,r2),'minus_RNA_protein':-cov(r1,p2)}
        total=cov(p1-r1,p2-r2);assert np.isclose(sum(terms.values()),total)
        for term,v in terms.items():covariances.append(dict(group=name,term=term,covariance=v,gap_covariance=total))
        # Stay within independent-study RNA strata when breaking cross-study protein alignment.
        shuffled=np.tile(p2,(n,1)); bins=3 if len(x)<30 else 6
        labels=np.minimum(bins-1,((rankdata(r2)-1)*bins/len(r2)).astype(int))
        for label in np.unique(labels):
            ix=np.flatnonzero(labels==label)
            shuffled[:,ix]=p2[ix][np.argsort(rng.random((n,len(ix))),axis=1)]
        ref=rho_rows(p1-r1,shuffled-r2)
        permutations.append(dict(group=name,design='atlas_protein_within_atlas_RNA_bins',bins=bins,n_draws=n,**tails(ref,metrics['gap_rho'])))
        raws.append(pd.DataFrame(dict(group=name,background='RNA_fixed_protein_permutation',draw=np.arange(1,n+1),gap_rho=ref)))
        # D1 for both groups; D2 evaluates selection into the same biological class as the frozen candidates.
        for design in (['D1','D2'] if name=='frozen_candidates' else ['D1']):
            keys=['rna_PMN_vs_early','rna_baseline','lfq_baseline','rna_detection','lfq_detection',
                  'rna_atlas_detection','protein_atlas_detection']
            pool=q.loc[~q.index.isin(MEMBERS)].dropna(subset=keys)
            if design=='D2':pool=pool.loc[pool.d2_discovery_strict]
            z=subset.dropna(subset=keys)
            if len(pool)<len(z) or len(z)<3:
                comparisons.append(dict(group=name,background=design,statistic='insufficient_match',n_target=len(z),n_pool=len(pool)));continue
            draws=unique_near(rng,pool[keys].to_numpy(),z[keys].to_numpy(),n)
            for col in keys:
                orig=z[col].mean(); value=pool[col].to_numpy()[draws].mean(); sd=pd.concat([z[col],pool[col]]).std()
                balance.append(dict(group=name,background=design,feature=col,observed=orig,reference=value,
                                    smd=(orig-value)/sd if sd else 0))
            result=comparative_stats(pool[endpoints].to_numpy()[draws]); observed=comparative_stats(z[endpoints].to_numpy())
            for metric,vals in result.items():
                comparisons.append(dict(group=name,background=design,statistic=metric,n_target=len(z),n_pool=len(pool),
                                        n_draws=n,**tails(vals,observed[metric])))
            raws.append(pd.DataFrame(dict(group=name,background=design,draw=np.arange(1,n+1),**result)))
    cov=table('atlas_data/fixed_panel_coverage','panel_id')
    coverage=[('Frozen NET union',580,'Registry membership'),('Frozen candidates',29,'Discovery: retained at SN and PMN on both protein scales'),
        ('Candidate joint PMN gap',22,'Baseline and PMN RNA and protein available in both studies'),
        ('Candidate RNA-only PMN change',ev.loc[frozen,['rna_PMN_vs_early','atlas_rna_delta_PMN']].dropna().shape[0],'Both studies; no protein requirement'),
        ('Candidate protein-only PMN change',ev.loc[frozen,['lfq_PMN_vs_early','atlas_pro_delta_PMN']].dropna().shape[0],'Both studies; no RNA requirement'),
        ('Candidate common trajectory',int(cov.loc['frozen_29','n_common']),'Cross-study fixed trajectory support; atlas S protein unavailable by design'),
        ('NET joint PMN gap',229,'Same joint four-endpoint rule as the 22 candidates'),
        ('NET common trajectory',int(cov.loc['frozen_580','n_common']),'Cross-study fixed trajectory support'),
        ('Lupus paired donors',6,'Within-donor CD10-positive versus CD10-negative LDG'),
        ('Shortlist contrasts',4,'Three paired effects per comparison; some donors recur across conditions'),
        ('Eligible maturity panels',15,'At least three evaluable developmental members; overlapping panels')]
    write(out,'coverage_reference',pd.DataFrame(coverage,columns=['quantity','n','definition']))
    write(out,'D_genes',q.reset_index()[['gene',*endpoints,'d2_discovery_strict']].assign(
        frozen_NET=q.index.isin(MEMBERS),frozen_candidate=q.index.isin(frozen)))
    for label,obj in [('D_concordance',obs),('D_matched_summary',comparisons),('D_match_balance',balance),
                      ('D_protein_permutation',permutations),('D_gap_covariance',covariances),
                      ('D_draws',pd.concat(raws,ignore_index=True))]:write(out,label,obj)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument('draws',type=int);a=cli.parse_args()
    for f in (lupus,atlas):
        f(ROOT/'analysis'/('pilot' if a.draws==999 else 'results'),a.draws)
        print(f'{f.__name__} complete ({a.draws} draws)',flush=True)

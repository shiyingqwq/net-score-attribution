"""Two post hoc checks on frozen result tables; no new input datasets."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, norm

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'paper_stats'))
from stats_base import REGISTRY, PANELS, MEMBERS, developmental, table, write

OUT=ROOT/'control_outputs'/'results'
RULE={'PMA_vs_control_60min':'up','A23187_vs_control_60min':'up',
      'PMA_vs_control_1h':'up','PMA_H2_vs_PMA_1h':'down'}
METHODS=['rank','equal_weight']


def biological_references():
    x=table('gene_sets/all_effects'); y=table('gene_sets/pair_effects')
    net=table('analysis/results/B_panel_rates').query("design=='B2'").set_index('panel_id')
    registry={r['id']:r for r in REGISTRY}; refs=[k for k in registry if k not in PANELS]
    assert len(refs)==18
    assay=x.loc[x.contrast.isin(RULE)].copy()
    assay['required_direction']=assay.contrast.map(RULE)
    for kind in ['up','down']:
        expected=y.loc[y.contrast.isin(RULE)].assign(direction=lambda t: t.effect.gt(0) if kind=='up' else t.effect.lt(0))
        expected=expected.groupby(['panel_id','contrast','method']).direction.sum().rename('checked').reset_index()
        compare=assay.merge(expected,on=['panel_id','contrast','method'],validate='1:1')
        assert (compare.checked==compare[f'pairs_{kind}']).all()
    assay['pass_majority']=np.where(assay.required_direction.eq('up'),assay.pairs_up,assay.pairs_down)*2>assay.n_pairs
    assay['pass']=assay.pass_majority & assay.coverage.ge(.7) & assay.status.eq('ok')
    rows=[]
    for key,record in registry.items():
        a=assay.query('panel_id==@key')
        assert len(a)==8 and set(a.method)==set(METHODS)
        if key in PANELS:
            assert bool(a['pass'].all())==bool(net.loc[key,'observed_pass'])
            continue
        genes=set(record['genes'])
        row=dict(panel_id=key,name=record['name'],category=record['category'],total_members=len(genes),
                 min_coverage=a.coverage.min(),pass_joint=bool(a['pass'].all()),
                 members_in_NET_union=len(genes & MEMBERS),max_NET_Jaccard=max(len(v&genes)/len(v|genes) for v in PANELS.values()))
        for contrast in RULE:
            q=a.loc[a.contrast.eq(contrast)].set_index('method').loc[METHODS]
            row[contrast+'_pass_both']=bool(q['pass'].all())
        rows.append(row)
    assay=assay.loc[assay.panel_id.isin(refs)].copy()
    assay['majority_direction']=np.select([2*assay.pairs_up>assay.n_pairs,2*assay.pairs_down>assay.n_pairs],['up','down'],'no_majority')
    assay['mean_direction']=np.select([assay.mean_effect.gt(0),assay.mean_effect.lt(0)],['up','down'],'zero_or_missing')
    assay['category']=assay.panel_id.map({k:v['category'] for k,v in registry.items()})
    fields=['panel_id','category','cohort','contrast','method','required_direction','majority_direction','mean_direction','pass',
            'pairs_up','pairs_down','n_pairs','mean_effect','measured_genes','total_genes','coverage','pairing_status']
    write(OUT,'reference_direction_details',assay[fields]);write(OUT,'reference_screen_summary',rows)


def wilson(k,n):
    if not n:return np.nan,np.nan
    z2=norm.ppf(.975)**2; p=k/n; d=1+z2/n
    mid=(p+z2/(2*n))/d; radius=np.sqrt(z2*(p*(1-p)+z2/(4*n))/n)/d
    return max(0.,mid-radius),min(1.,mid+radius)


def newcombe(k1,n1,k2,n2):
    if not n1 or not n2:return np.nan,np.nan,np.nan
    p1,p2=k1/n1,k2/n2; l1,u1=wilson(k1,n1);l2,u2=wilson(k2,n2)
    difference=p1-p2
    return difference,difference-np.hypot(p1-l1,u2-p2),difference+np.hypot(u1-p1,p2-l2)


def endpoint(q):
    p=q.pro_delta_PMN; r=q.rna_delta_PMN; both=p.notna()&r.notna(); chosen=p.dropna()
    lo,hi=wilson(p.ge(-.5).sum(),len(chosen))
    return dict(n_discovery=len(q),n_protein=len(chosen),n_protein_missing=int(p.isna().sum()),
                n_protein_retained=int(p.ge(-.5).sum()),retention_fraction=p.ge(-.5).sum()/len(chosen) if len(chosen) else np.nan,
                retention_wilson_lo=lo,retention_wilson_hi=hi,atlas_protein_median=chosen.median(),
                atlas_protein_q25=chosen.quantile(.25),atlas_protein_q75=chosen.quantile(.75),
                atlas_protein_min=chosen.min(),atlas_protein_max=chosen.max(),
                n_joint=int(both.sum()),n_joint_missing=int((~both).sum()),
                n_joint_pass=int((p.ge(-.5)&r.le(-1)).sum()),
                joint_fraction=(p.ge(-.5)&r.le(-1)).sum()/both.sum() if both.any() else np.nan)


def protein_correlation(q):
    observed=q[['lfq_PMN_vs_early','pro_delta_PMN']].dropna()
    a,b=observed.to_numpy().T
    metrics={f'{axis}_{stat}':getattr(value,stat)() if len(value) else np.nan
             for axis,value in [('discovery',observed.iloc[:,0]),('atlas',observed.iloc[:,1])]
             for stat in ('min','median','max', 'std')}
    for axis,v in [('discovery',observed.iloc[:,0]),('atlas',observed.iloc[:,1])]:
        metrics[f'{axis}_IQR']=v.quantile(.75)-v.quantile(.25)
    correlation=spearmanr(a,b).statistic if len(a)>2 and len(set(a))>1 and len(set(b))>1 else np.nan
    return dict(n_discovery=len(q),n_joint_protein=len(observed),n_missing=len(q)-len(observed),rho=correlation,**metrics)


def protein_validation():
    dev=developmental(); atlas=table('atlas_data/atlas_all_gene_stage_values','gene')
    ev=table('atlas_data/frozen_580_external_evidence','gene'); frozen=set(ev.index[ev.frozen_29.eq(True)])
    q=dev.loc[dev.decline].join(atlas[['rna_delta_PMN','pro_delta_PMN','pass_PMN']],how='left').copy()
    q['NET']=q.index.isin(MEMBERS)
    q['protein_rule_evaluable']=q.lfq_both_evaluable.eq(True)&q.copies_both_evaluable.eq(True)
    q['strict_retention']=q.lfq_retained_both.eq(True)&q.copies_retained_both.eq(True)
    assert set(q.index[q.NET&q.strict_retention])==frozen and len(frozen)==29
    assert q.loc[q.strict_retention,'protein_rule_evaluable'].all()
    q['group']=np.select([q.NET&q.strict_retention,q.NET&q.protein_rule_evaluable&~q.strict_retention,
                          ~q.NET&q.strict_retention,q.NET&~q.protein_rule_evaluable],
                          ['A','B','C','NET_insufficient_discovery_protein'],'other_RNA_declining')
    q['atlas_protein_retained']=q.pro_delta_PMN.ge(-.5).where(q.pro_delta_PMN.notna())
    checked=q.dropna(subset=['rna_delta_PMN','pro_delta_PMN'])
    assert (checked.pass_PMN.eq(True)==(checked.pro_delta_PMN.ge(-.5)&checked.rna_delta_PMN.le(-1))).all()
    coverage_cols=[f'lfq_{s}_n' for s in ('P/M','MM','SN','PMN')]
    q['min_discovery_LFQ_stage_n']=q[coverage_cols].min(axis=1)
    q['high_copy_accuracy']=q['Absolute.quantification.accuracy'].eq('high')
    q['high_LFQ_coverage']=q.min_discovery_LFQ_stage_n.ge(3)
    baseline=q.loc[q.group.isin(['A','B']),'lfq_baseline'].median()
    q['high_baseline']=q.lfq_baseline.ge(baseline)
    q['atlas_gap']=q.pro_delta_PMN-q.rna_delta_PMN
    q['atlas_rna_drop']=q.rna_delta_PMN.le(-1).where(q.rna_delta_PMN.notna())
    q['provenance_joint_PMN_gap']=(q.lfq_PMN_RNA_protein_gap.notna()&q.atlas_gap.notna())
    q['gap_sign_agrees']=(np.sign(q.atlas_gap)==np.sign(q.lfq_PMN_RNA_protein_gap)).where(q.provenance_joint_PMN_gap)
    joint_A=q.loc[q.group.eq('A')&q.provenance_joint_PMN_gap]
    same=joint_A.gap_sign_agrees.eq(True)
    assert (len(joint_A),same.sum())==(22,21)
    prior=table('analysis/results/D_genes','gene')
    assert len(prior.query('d2_discovery_strict and not frozen_NET'))==32
    groups=['A','B','C','NET_insufficient_discovery_protein','other_RNA_declining']
    masks={'primary':pd.Series(True,index=q.index),'discovery_LFQ_3plus_per_stage':q.high_LFQ_coverage,
           'high_copy_number_accuracy':q.high_copy_accuracy,'at_or_above_pooled_AB_discovery_LFQ_median':q.high_baseline}
    rows=[]; diffs=[]; cor=[]
    for design,keep in masks.items():
        vals={group:endpoint(q.loc[keep&q.group.eq(group)]) for group in groups}
        for k,v in vals.items():rows.append(dict(branch=design,group=k,**v))
        for group in ('B','C'):
            a,b=vals['A'],vals[group]
            d,lo,hi=newcombe(a['n_protein_retained'],a['n_protein'],b['n_protein_retained'],b['n_protein'])
            diffs.append(dict(branch=design,contrast=f'A_minus_{group}',difference=d,descriptive_newcombe_lo=lo,
                              descriptive_newcombe_hi=hi,n_A=a['n_protein'],n_comparator=b['n_protein']))
        for key,group in {'A':q.group.eq('A'),'B':q.group.eq('B'),'C':q.group.eq('C'),
                          'other_RNA_declining_NET':q.NET&~q.group.eq('A'),'D_all_RNA_declining':pd.Series(True,index=q.index)}.items():
            cor.append(dict(branch=design,group=key,**protein_correlation(q.loc[keep&group])))
    cols=['group','NET','protein_rule_evaluable','strict_retention','rna_SN_vs_early','rna_PMN_vs_early',
          'lfq_SN_vs_early','lfq_PMN_vs_early','copies_SN_vs_early','copies_PMN_vs_early','lfq_baseline',
          'min_discovery_LFQ_stage_n','high_LFQ_coverage','high_copy_accuracy','high_baseline',
          'rna_delta_PMN','pro_delta_PMN','atlas_rna_drop','atlas_protein_retained','pass_PMN','lfq_PMN_RNA_protein_gap',
          'atlas_gap','provenance_joint_PMN_gap','gap_sign_agrees']
    write(OUT,'protein_gene_endpoints',q[cols].reset_index());write(OUT,'protein_thresholds',rows)
    write(OUT,'protein_paired_class_differences',diffs);write(OUT,'protein_cross_study_correlation',cor)
    write(OUT,'candidate_RNA_gap_check',joint_A[cols].reset_index())
    write(OUT,'discovery_sensitivity_cutoffs',[dict(min_LFQ_replicates_each_required_stage=3,
           pooled_AB_median_discovery_LFQ_baseline=baseline,high_accuracy_label='high')])


if __name__=='__main__':
    biological_references();protein_validation()

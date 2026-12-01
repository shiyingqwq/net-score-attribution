"""Repeat the frozen four-contrast screen with matched identity-preserving draws."""
import argparse
import numpy as np
import pandas as pd
from stats_base import DATA, SEED, PANELS, MEMBERS, matched, strata, table, tails, write

DESIGNS={'GSE80489': [('PMA_vs_control_60min',1),('A23187_vs_control_60min',1)],
         'GSE178883':[('PMA_vs_control_1h',1),('PMA_H2_vs_PMA_1h',-1)]}


def input_data():
    pairs=table('gene_sets/sample_pairing'); assets={}; metadata=[]
    for key,designs in DESIGNS.items():
        p=np.load(DATA/'inputs'/f'{key}.npz'); genes=pd.Index(p['genes']);samples=pd.Index(p['samples'])
        data=p['expression']; rank=p['ranks']; locations=[]
        features={key+'_present':np.ones(len(genes),int)}
        for j,(contrast,direction) in enumerate(designs):
            s=pairs.query('contrast==@contrast and cohort==@key');assert len(s)==3
            ref=samples.get_indexer(s.reference); exp=samples.get_indexer(s.exposed)
            assert min(*ref,*exp)>=0
            features[f'{key}_base{j}']=data[:,ref].mean(axis=1)
            locations.append((contrast,ref,exp,direction))
        assets[key]=(genes,data,rank,locations)
        metadata.append(pd.DataFrame(features,index=genes))
    base=pd.concat(metadata,axis=1).reindex(sorted(set.union(MEMBERS,*(set(a[0]) for a in assets.values())))).fillna(0)
    keys=strata(base,[k+'_present' for k in assets],{'GSE80489_base0':5,'GSE178883_base0':4,'GSE178883_base1':3})
    return assets,base,keys


def evaluate(assets,universe,identity,expected_counts,validate=None):
    n=len(identity); outcomes=np.ones(n,bool); out=[]
    for key,(genes,data,ranks,locations) in assets.items():
        lookup=genes.get_indexer(universe); indexed=lookup[identity]
        count=expected_counts[key]; assert (np.sum(indexed>=0,axis=1)==count).all()
        m=len(genes); w=ranks**.25; rw=ranks*w
        screen=np.empty((n,len(locations)*2),dtype=bool)
        for start in range(0,n,256):
            raw=indexed[start:start+256]; ix=np.sort(raw[raw>=0].reshape(len(raw),count),axis=1)
            rv=ranks[ix].sum(axis=1)
            sr=(rw[ix].sum(axis=1)/w[ix].sum(axis=1)-(m*(m+1)/2-rv)/(m-count))/m
            ex=data[ix].mean(axis=1)
            for j,(name,b,e,direction) in enumerate(locations):
                for k,(method,scores) in enumerate([('rank',sr),('equal_weight',ex)]):
                    dif=scores[:,e]-scores[:,b]; passes=(dif*direction>0).sum(axis=1)*2>len(b)
                    if validate is not None:
                        expected=validate.query('contrast==@name and method==@method').effect.to_numpy()
                        if not np.allclose(dif.ravel(),expected,rtol=1e-8,atol=1e-10):
                            raise ValueError(f'Frozen pair effects differ: {name}, {method}')
                        out.append(dict(cohort=key,contrast=name,method=method,directions_matched=int((dif*direction>0).sum()),passes=bool(passes[0])))
                    screen[start:start+len(raw),2*j+k]=passes
        outcomes&=screen.all(axis=1)
    return outcomes,out


def run(out,n):
    assets,base,keys=input_data();rng1=np.random.default_rng(SEED+2);rng2=np.random.default_rng(SEED+20)
    pairs=table('gene_sets/pair_effects'); truth=table('gene_sets/screen_decisions','panel_id')
    union=np.flatnonzero(base.index.isin(MEMBERS)); family,_=matched(rng2,keys,union,n)
    per_panel=[]; observed=[]; bal=[]; nulls=[]; count=np.zeros(n,int); count_i=np.zeros(n,int)
    mappings=[]
    for panel,genes in PANELS.items():
        at=np.flatnonzero(base.index.isin(genes));positions=np.searchsorted(union,at)
        measured={key:int(base[key+'_present'].iloc[at].sum()) for key in assets}
        yes,records=evaluate(assets,base.index,at[None,:],measured,pairs.query('panel_id==@panel'))
        expected=truth.loc[panel,'passes_exploratory_direction_screen']
        assert bool(yes[0])==bool(expected); observed.extend(dict(panel_id=panel,**v) for v in records)
        sampled,relaxed=matched(rng1,keys,at,n,~base.index.isin(genes),fallback=True)
        independent,_=evaluate(assets,base.index,sampled,measured)
        family_result,_=evaluate(assets,base.index,family[:,positions],measured)
        count+=family_result;count_i+=independent
        for branch,flags,ref in [('B1',independent,sampled),('B2',family_result,family[:,positions])]:
            per_panel.append(dict(panel_id=panel,design=branch,n_draws=n,n_pass=int(flags.sum()),
                                  pass_rate=flags.mean(),smoothed_rate=(flags.sum()+1)/(n+1),
                                  n_total=len(at),n_fallback_slots=relaxed if branch=='B1' else 0,
                                  observed_pass=bool(yes[0]),**measured,**{k:v for k,v in tails(flags,1).items()
                                                                          if k.startswith('mc_') and k.endswith('upper')}))
            for feature in [f for f in base.columns if '_base' in f]:
                visible=base[feature.split('_')[0]+'_present'].to_numpy(dtype=bool)
                if not visible[at].any(): continue
                x=base[feature].to_numpy(); target=x[at[visible[at]]].mean(); pool=x[ref[:,visible[at]]].mean()
                bal.append(dict(panel_id=panel,design=branch,feature=feature,observed=target,reference=pool,
                                smd=(target-pool)/x[visible].std()))
        nulls.append(pd.DataFrame(dict(panel_id=panel,draw=np.arange(1,n+1),B1_pass=independent,B2_pass=family_result)))
        mappings.extend(dict(panel_id=panel,gene=base.index[j],stratum=int(keys[j])) for j in at)
        print(panel,flush=True)
    assert sum(r['observed_pass'] for r in per_panel if r['design']=='B2')==5
    family_cross=pd.DataFrame(dict(draw=np.arange(1,n+1),individually_matched=count_i,overlap_preserved=count))
    records=[dict(design=k,n_draws=n,**tails(family_cross[k],5)) for k in ['overlap_preserved','individually_matched']]
    write(out,'B_panel_rates',per_panel);write(out,'B_observed_checks',observed);write(out,'B_panel_draws',pd.concat(nulls))
    write(out,'B_family_draws',family_cross);write(out,'B_family_summary',records);write(out,'B_match_balance',bal)
    write(out,'B_membership_strata',mappings)
    write(out,'B_universe',base.assign(stratum=keys).rename_axis('gene').reset_index())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('draws',type=int);a=p.parse_args()
    run(DATA/('pilot' if a.draws==999 else 'results'),a.draws)

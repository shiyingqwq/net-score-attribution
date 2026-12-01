"""Attribute gene-set score changes in paired or unpaired expression contrasts."""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import t

ROOT = Path(__file__).resolve().parent
ATTRIBUTION = ROOT.parent / "attribution"
sys.path.insert(0, str(ATTRIBUTION))
from score_attribution import METHODS, score_profiles  # noqa: E402

METRICS = ("member_expression", "member_rank", "background_rank", "interaction",
           "member_alone", "background_alone", "total", "scale_effect")
COMMON = ("panel", "covered", "total_members", "coverage", "method")
SCHEMAS = (COMMON + ("sample_id", "score"),
           COMMON + ("sample_ref", "sample_exp", *METRICS, "direction_agrees"),
           COMMON + ("status", "metric", "mean", "lower", "upper", "interval",
                     "n_ref", "n_exp", "n_pairs", "direction_fraction"))


def read_expression(fname):
    with open(fname, encoding="utf-8-sig", newline="") as f:
        labels = next(csv.reader(f, delimiter="\t"), [])
    if len(labels)<2 or len(set(labels[1:]))!=len(labels[1:]) or not all(labels[1:]):
        raise ValueError("Expression requires unique, nonempty sample column names")
    table = pd.read_csv(fname, sep="\t", dtype={labels[0] or "Unnamed: 0": str})
    genes=table.iloc[:,0]
    x=table.iloc[:,1:].set_axis(genes)
    if (x.empty or not x.index.is_unique or x.index.hasnans
        or not np.issubdtype(x.to_numpy().dtype,np.number) or not np.isfinite(x.to_numpy()).all()):
        raise ValueError("Expression must have unique gene/sample IDs and finite numeric values")
    return x


def parse_gmt(path):
    rows = (line.rstrip("\r\n").split("\t") for line in Path(path).read_text(encoding="utf-8-sig").splitlines())
    sets = {}
    for name, _, *members in rows:
        if not name or name in sets or not members or not all(members):
            raise ValueError(f"Invalid or duplicate set {name}")
        sets[name] = set(members)
    return sets


def to_log(x, counts):
    if not counts:
        return x
    if x.min().min() < 0 or x.sum(axis=0).le(0).any():
        raise ValueError("Counts require nonnegative values and nonzero sample totals")
    return np.log2(1 + x.div(x.sum(axis=0), axis=1)*1e6)


def matching(meta, reference, exposed, paired):
    a = meta[meta.condition.eq(reference)]
    b = meta[meta.condition.eq(exposed)]
    if min(len(a),len(b)) < 2:
        raise ValueError("Two or more observations in each group are required")
    if not paired:
        return [(x,y) for x in a.sample_id for y in b.sample_id]
    if ("unit" not in meta or pd.concat([a.unit,b.unit]).isna().any()
        or a.unit.duplicated().any() or b.unit.duplicated().any() or set(a.unit)!=set(b.unit)):
        raise ValueError("Paired analysis requires one matched sample per unit in both conditions")
    b_index = b.set_index("unit").sample_id
    return list(zip(a.sample_id,b_index.loc[a.unit],strict=True))


def interval(tab, key, paired):
    if tab[key].notna().sum() == 0:
        return np.nan,np.nan,np.nan,"unavailable"
    values=tab[key]
    mean=values.mean()
    if paired:
        n=len(values)
        se=values.std(ddof=1)/np.sqrt(n)
        half=t.ppf(.975,n-1)*se
        return mean,mean-half,mean+half,"paired_t"
    # Two-way influence intervals for separately sampled groups.
    a=tab.groupby("sample_ref")[key].mean()
    b=tab.groupby("sample_exp")[key].mean()
    va=a.var(ddof=1)/len(a)
    vb=b.var(ddof=1)/len(b)
    variance=va+vb
    if variance==0:
        return mean,mean,mean,"two_way_influence_t"
    df=variance**2/(va**2/(len(a)-1)+vb**2/(len(b)-1))
    half=t.ppf(.975,df)*np.sqrt(variance)
    return mean,mean-half,mean+half,"two_way_influence_t"


def components(a,b,mask,fixed):
    profiles=np.column_stack((a,np.where(mask,b,a),np.where(mask,a,b),b))
    base,m,c,end=score_profiles(profiles,mask,fixed).T
    member=m-base
    background=c-base
    total=end-base
    interaction=total-member-background
    return member+interaction/2,background+interaction/2,interaction,member,background,total


def attribute_scores(x, meta, sets, reference, exposed, paired=False, external=None):
    if reference==exposed or meta.sample_id.isna().any() or meta.sample_id.duplicated().any():
        raise ValueError("Sample IDs must be unique and both conditions must differ")
    meta=meta[meta.condition.isin([reference,exposed])]
    pairs=matching(meta,reference,exposed,paired)
    x=x.loc[:,meta.sample_id]
    fixed=x.loc[:,meta.loc[meta.condition.eq(reference),"sample_id"]].mean(axis=1).to_numpy()
    if external is not None:
        if set(x.index)!=set(external.index) or not set(x.columns)<=set(external.columns):
            raise ValueError("External-scale expression must contain the identical gene universe and study samples")
        external=external.loc[x.index,x.columns]
    scores=[]; effects=[]; summaries=[]
    for panel,members in sets.items():
        mask=x.index.isin(members)
        k=int(mask.sum())
        common=dict(panel=panel,covered=k,total_members=len(members),coverage=k/len(members))
        status="ok" if 0<k<len(mask) else "ineligible_gene_universe"
        if status!="ok":
            for method in METHODS:
                summaries.append(dict(common,method=method,status=status))
            continue
        values=score_profiles(x.to_numpy(),mask,fixed)
        for method, row in zip(METHODS,values,strict=True):
            scores.extend(dict(common,method=method,sample_id=s,score=value)
                          for s,value in zip(x.columns,row,strict=True))
        rows=[]
        for ref,exp in pairs:
            a=x[ref].to_numpy(); b=x[exp].to_numpy()
            member,bg,interaction,m,c,total=components(a,b,mask,fixed)
            delta=float((b[mask]-a[mask]).mean())
            # Both scales must be in comparable log units; report the change in mean member effect.
            ext_mean=(external.loc[mask,exp]-external.loc[mask,ref]).mean() if external is not None else np.nan
            for i,method in enumerate(METHODS):
                rows.append(dict(common,method=method,sample_ref=ref,sample_exp=exp,member_expression=delta,
                                 member_rank=member[i],background_rank=bg[i],interaction=interaction[i],
                                 member_alone=m[i],background_alone=c[i],total=total[i],
                                 scale_effect=delta-ext_mean,
                                 direction_agrees=bool(np.sign(total[i])==np.sign(delta))))
        effects.extend(rows)
        for method,tab in pd.DataFrame(rows).groupby("method",sort=False):
            for metric in METRICS:
                mean,lo,hi,method_ci=interval(tab,metric,paired)
                summaries.append(dict(common,method=method,status=status,metric=metric,mean=mean,lower=lo,upper=hi,
                                      interval=method_ci,n_ref=tab.sample_ref.nunique(),n_exp=tab.sample_exp.nunique(),
                                      n_pairs=len(tab) if paired else 0,
                                      direction_fraction=tab.direction_agrees.mean()))
    return tuple(pd.DataFrame(rows,columns=schema) for rows,schema in
                 zip((scores,effects,summaries),SCHEMAS,strict=True))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("expression","samples","sets","output"):
        p.add_argument(f"--{key}",type=Path,required=True)
    for key in ("reference","exposed"):
        p.add_argument(f"--{key}",required=True)
    p.add_argument("--paired",action="store_true")
    p.add_argument("--counts",action="store_true")
    p.add_argument("--external-expression",type=Path,help="Comparable log2 expression on external scale")
    o=p.parse_args()
    o.output.mkdir(parents=True,exist_ok=True)
    external=read_expression(o.external_expression) if o.external_expression else None
    result=attribute_scores(to_log(read_expression(o.expression),o.counts),pd.read_csv(o.samples,sep="\t",dtype=str),
                 parse_gmt(o.sets),o.reference,o.exposed,o.paired,external)
    for name,frame in zip(("scores","comparisons","summary"),result,strict=True):
        frame.to_csv(o.output/f"{name}.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()

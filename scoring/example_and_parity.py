"""Generate a deterministic example and compare independent Python/R outputs."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
EX=ROOT/"example"


def generate():
    EX.mkdir(exist_ok=True)
    rng=np.random.default_rng(20261127)
    labels=[f"{arm}{i}" for i in range(1,5) for arm in ("C","E")]
    genes=[f"gene_{i:03d}" for i in range(1,401)]
    samps=pd.DataFrame({"sample_id":labels,"condition":["control","exposed"]*4,
                        "unit":[i for i in range(1,5) for _ in range(2)]})
    base=rng.normal(3.5,1.3,(400,1))
    shared=np.repeat(rng.normal(0,.22,(400,4)),2,axis=1)
    actual=base+shared+rng.normal(0,.16,(400,8))
    actual[:9,1::2]+=.45
    actual[9:17,1::2]-=.25
    actual[85:,1::2]+=1.6
    abs_count=np.exp2(actual)
    measured=rng.poisson(abs_count*15).astype(float)
    measured[[4,5,67],:]=0
    counts=pd.DataFrame(measured,index=genes,columns=labels)
    expression=np.log2(1+counts.div(counts.sum())*1e6)
    abs_scale=pd.DataFrame(abs_count,index=genes,columns=labels)
    abs_scale=abs_scale.div(abs_scale.iloc[:,::2].sum().mean())*1e6
    external=np.log2(1+abs_scale)
    for name,tab in (("counts",counts),("expression",expression),("external_expression",external)):
        tab.to_csv(EX/f"{name}.tsv",sep="\t",float_format="%.15g",index_label="gene")
    samps.to_csv(EX/"samples.tsv",sep="\t",index=False)
    sets=[["induced_members","simulated",*genes[:9],"unmeasured_member"],
          ["repressed_members","simulated",*genes[9:17]],
          ["unchanged_members","simulated",*genes[35:47]],
          ["unmeasured","simulated","other_gene"]]
    (EX/"sets.gmt").write_text("".join("\t".join(s)+"\n" for s in sets),encoding="utf-8")


def parity(folder):
    results=[]
    for name,keys in [("scores",["panel","method","sample_id"]),
                       ("comparisons",["panel","method","sample_ref","sample_exp"]),
                       ("summary",["panel","method","metric"])]:
        p,r=(pd.read_csv(folder/engine/f"{name}.tsv",sep="\t").sort_values(keys).reset_index(drop=True)
             for engine in ("python","R"))
        pd.testing.assert_frame_equal(p[keys],r[keys],check_dtype=False)
        # t quantile implementations can differ slightly for very small degrees of freedom.
        bounds=[c for c in ("lower","upper") if c in p]
        cols=p.columns.difference(bounds,sort=False)
        pd.testing.assert_frame_equal(p[cols],r[cols],check_dtype=False,rtol=2e-10,atol=2e-10)
        if bounds:
            pd.testing.assert_frame_equal(p[bounds],r[bounds],rtol=2e-10,atol=1e-7)
        numeric=p.select_dtypes("number").columns
        err=(p[numeric]-r[numeric]).abs().max().max()
        results.append({"output":name,"rows":len(p),"max_absolute_numeric_difference":err})
    pd.DataFrame(results).to_csv(folder/"parity.tsv",sep="\t",index=False)


if __name__=="__main__":
    if len(sys.argv)==1:
        generate()
    else:
        parity(Path(sys.argv[1]))

"""Extract the paired GSE178883 vignette from the paper's frozen source-data archive."""

from argparse import ArgumentParser
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import json

import numpy as np
import pandas as pd


def prepare(archive, output):
    with ZipFile(archive) as source:
        with source.open("gene_sets/sample_pairing.tsv") as stream:
            pairs = pd.read_csv(stream, sep="\t", dtype=str, encoding="utf-8-sig")
        with source.open("gene_sets/gene_set_registry.json") as stream:
            panels = [row for row in json.load(stream)["records"] if row["category"] == "NET"]
        with np.load(BytesIO(source.read("analysis/inputs/GSE178883.npz"))) as data:
            genes, samples, values = data["genes"], data["samples"], data["expression"]

    pairs = pairs.loc[pairs["cohort"].eq("GSE178883") & pairs["contrast"].eq("PMA_vs_control_1h")]
    if len(pairs) != 3 or pairs["pair_id"].nunique() != 3 or len(panels) != 22:
        raise ValueError("Expected three frozen GSE178883 pairs and 22 frozen NET panels.")
    arms = {"reference": "Control", "exposed": "PMA"}
    metadata = pairs.melt(id_vars="pair_id", value_vars=list(arms), var_name="arm", value_name="sample_id")
    metadata["condition"] = metadata["arm"].map(arms)
    metadata = metadata.rename(columns={"pair_id": "unit"})[["sample_id", "condition", "unit"]]
    matrix = pd.DataFrame(values, columns=samples, index=genes).loc[:, metadata["sample_id"]]

    output.mkdir(exist_ok=True, parents=True)
    matrix.to_csv(output / "expression.tsv", sep="\t", index_label="gene", float_format="%.16g")
    metadata.to_csv(output / "samples.tsv", sep="\t", index=False)
    with (output / "sets.gmt").open("w", encoding="utf-8") as stream:
        for panel in panels:
            stream.write("\t".join([panel["id"], panel["source"], *panel["genes"]]) + "\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    prepare(options.archive, options.output)

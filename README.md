# NET Score Attribution

Core analysis code accompanying *Neutrophil maturation and ranking context shape transcriptomic scores for extracellular traps*. NET Score Attribution scores gene sets and decomposes contrasts into member and ranking-background contributions. It also compares member expression changes across conventional and externally calibrated scales when both are supplied.

## Run the synthetic example

Use Python 3.11 or newer, or base R 4.1 or newer. The Python dependencies below also cover the paper's core statistical scripts. From the repository root:

```sh
python -m pip install -r requirements.txt
python scoring/net_score_attribution.py --expression examples/synthetic/counts.tsv --samples examples/synthetic/samples.tsv --sets examples/synthetic/sets.gmt --reference control --exposed exposed --paired --counts --external-expression examples/synthetic/external_expression.tsv --output runs/synthetic/python
Rscript scoring/net_score_attribution.R --expression examples/synthetic/counts.tsv --samples examples/synthetic/samples.tsv --sets examples/synthetic/sets.gmt --reference control --exposed exposed --paired --counts --external-expression examples/synthetic/external_expression.tsv --output runs/synthetic/R
python scoring/example_and_parity.py runs/synthetic
```

Run either engine on its own, or run both and use the last command to check agreement. The expression table has genes in rows and samples in columns. Metadata lists `sample_id`, `condition`, and a shared `unit` for paired designs. Sets use GMT. By default the input is comparable log expression. Use `--counts` to apply log₂(CPM + 1). An optional external-scale table uses compatible log units for the same genes and samples.

If a portable Windows R installation cannot open a path containing non-ASCII characters, run the examples from a checkout with an ASCII-only path.

| Output | Contents |
| --- | --- |
| `scores.tsv` | Sample-level scores and measured member coverage |
| `comparisons.tsv` | Total score change, member and background contributions, member-only direction, mean member expression change, and optional scale effect |
| `summary.tsv` | Group-level effects and uncertainty |

For optional package comparisons, install GSVA, singscore and AUCell from Bioconductor. The runner invokes the official R packages, separate from the decomposable score implementations.

```sh
Rscript scoring/official_algorithms.R scoring examples/synthetic runs/official
```

### Real-data example

Use the source data archive released with the paper (`ESM_2.zip`, Online Resource 2) to extract the frozen six-library, three-donor one-hour PMA comparison from [GSE178883](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178883). The extraction uses the archived expression, pairing and panel definitions. Output is already log-transformed.

```sh
python examples/prepare_gse178883.py /path/to/ESM_2.zip runs/gse178883/inputs
python scoring/net_score_attribution.py --expression runs/gse178883/inputs/expression.tsv --samples runs/gse178883/inputs/samples.tsv --sets runs/gse178883/inputs/sets.gmt --reference Control --exposed PMA --paired --output runs/gse178883/python
Rscript scoring/net_score_attribution.R --expression runs/gse178883/inputs/expression.tsv --samples runs/gse178883/inputs/samples.tsv --sets runs/gse178883/inputs/sets.gmt --reference Control --exposed PMA --paired --output runs/gse178883/R
python scoring/example_and_parity.py runs/gse178883
```

Each row of `comparisons.tsv` refers to an RNA comparison. Refer to the source paper and the [reporting checklist](NET_Score_Reporting_Checklist.md) for the level of linkage to functional NET measurements.

### Paper statistics

Extract Online Resource 2 to the repository root, preserving its directories and frozen tables. The archive carries the inputs and result tables in `gene_sets/`, `readouts/`, `score_attr/`, `measurements/`, `panel_maturity/`, `atlas_data/`, `analysis/` and `control_outputs/`; the code modules live in `attribution/`, `scoring/`, `paper_stats/` and `external_checks/`. Use a working copy because the scripts write result tables into the same directory structure. The GSE139358 18-library RPKM workbook is included at `readouts/data/sle18.xlsx`. The loader checks the archived SHA-256 before parsing the workbook. The scripts reproduce the paper's matched shortlist, lupus and developmental contrasts, structural permutation and external control summaries.

```sh
python paper_stats/screen.py 9999
python paper_stats/lupus_atlas.py 9999
python paper_stats/maturity.py 9999
python external_checks/external_controls.py
```

## License

Released under the MIT License. See [LICENSE](LICENSE) for the full text.


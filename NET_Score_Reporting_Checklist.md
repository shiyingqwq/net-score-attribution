# NET Score Reporting Checklist

Use this checklist when reporting a transcriptomic score labeled as NET related.

| Item | What to report |
| --- | --- |
| 1. Panel provenance | Published source, gene-set release and species. Give the exact member list with identifiers, alias handling and deduplication. |
| 2. Coverage | Report the intended and measured member counts for each assay and cohort. State the treatment of missing, zero and duplicated measurements. |
| 3. Score definition | Supply the formula, weights and signs, rank convention and score anchors. Identify an unsigned membership score or a signed prognostic formula. |
| 4. Gene universe | State which genes enter ranks, reference subtraction and any competitive background. Provide filtering rules and cross-cohort alignment. |
| 5. Expression scale | State the transformation, library normalization and any external calibration. Indicate the scale on which score changes and member changes were measured. |
| 6. Member behavior | Provide the signed member expression change and its comparison units. Show individual paired effects or the effect distribution when available. |
| 7. Ranking background | For ranking-based scores, report member and nonmember changes on the same scale. Specify reference and hybrid vectors and distinguish interaction from scale effects. |
| 8. Cell composition and state | Report cell abundance, maturation and activation or inflammation context, with donor- or sample-level aggregation. Describe which effects can be separated in the available design. |
| 9. Functional evidence | Name the assay, condition, time, unit and target of measurement (formation, release, structure, degradation or accumulation). State whether RNA and function link by individual, condition or separate experiment. |

**Minimum supporting materials** · A machine-readable member list, reference and exposed sample IDs, preprocessing and scoring code, per-comparison output with sample counts, plus measured-member counts and uncertainty. A manuscript may use “NET-related transcriptional score” when its evidence is limited to expression.

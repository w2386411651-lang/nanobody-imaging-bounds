# How much can two ratios tell us about the common numerator?

[中文摘要](README.zh-CN.md) · [Verifier](numerator.py) · [Exact output](numerator.json)

In [Xing et al. (2019), Tables 1 and 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6735283/), the two-hour tumor-to-blood-pool ratio has higher AUC than the tumor-to-lung ratio for each completion of the four missing pathology labels. That comparison leaves a separate question open. **Can the original tumor count itself rank the groups above an AUC of 0.5?**

The two ratios admit opposite answers. For every exact table within the rounding intervals, fix two possible sets of unnormalized tumor counts using the rules below. Keep each set fixed while varying all four unknown labels and the handling of exactly 1% PD-L1. The low construction stays below 0.5 and the high one stays at or above 2/3.

| Higher group | Low construction, AUC range | High construction, AUC range |
|---|---:|---:|
| >1% | 12/55 to 31/63 | 37/55 to 51/55 |
| ≥1% | 7/48 to 7/15 | 2/3 to 23/24 |

These extrema describe **two explicit constructions**. Many other values are possible. This is a post hoc demonstration of missing information. Neither construction estimates a participant's actual counts. The results depend on the stated model and do not rank clinical imaging methods.

## The smallest common bound that covers the full rounding box

Let A = T/B and C = T/L for positive values of the tumor, blood-pool and lung measurements. The two ratios must share the same numerator. Then R = A/C = L/B. Rescaling T, B and L together within one row leaves both ratios unchanged. With unrestricted scales, any positive vector of T is admissible.

Now limit each denominator's maximum divided by its minimum across rows to at most K. The largest R divided by the smallest R is at most K². For a fixed table with R extrema r and s, the smallest feasible K is √(s/r). To see sufficiency, normalize B to [1,K], put L in [u,Ku] and take u = √(rs). Each row allows

**max(A, uC) ≤ T ≤ K min(A, uC).**

These intervals are nonempty exactly when s/K ≤ u ≤ Kr. Taking B = T/A and L = T/C recovers the two original ratios exactly.

Allow every displayed ratio to vary independently within a closed half-unit of its final printed decimal. Compute l as the smallest possible R and h as the largest possible R. The two extremes arise on distinct rows, so both can occur in one table. The smallest *uniform* cap compatible with every table in this box is K = √(h/l) = √(76759/17155) ≈ 2.11529. This is a mathematical restriction on possible explanations. It does not estimate a biological range. It stays fixed when the true ratio values vary within their rounding intervals.

## Constructing opposite rankings

Keep u = √(lh). Compute in squares so all comparisons are rational. For each row the allowable T² has endpoints

- D = max(A², lh C²)
- E = min((h/l) A², h² C²)

For the low construction, take D above 1% and E below 1%. For the high construction, swap these choices. At 1% or with unknown pathology, both use max(D, min(E, 267/25)). This constant was chosen after examining the table, solely to give a reproducible counterexample. Only the already observed labels enter these rules.

Each construction is nondecreasing in both A and C. For a fixed assignment of labels, the lowest AUC therefore takes the two lower ratio endpoints for every positive row and the two upper endpoints for every negative row. Reverse these choices for the highest AUC. Each endpoint is simultaneously realizable for every comparison in that calculation. The program counts half credit for ties and enumerates all assignments for both cutoffs.

**Boundary check.** Recomputing the smallest K for each exact table changes the rules. Under that alternative, a permitted table with the same projection gives 32/63 for the low construction at >1%. Thus the uniform-cap guarantee above should not be read as a claim about every stricter cap. Actual acquisition settings, calibration constraints or the original measurements could rule out one or both explanations.

## A directly observed comparison

At 1 and 2 hours the direction of change for each published ratio survives rounding. In 11 rows both ratios rose and in one both fell. In three the blood-pool ratio rose while the lung ratio fell. In one the converse happened. These are within-injection acquisition times. They cannot establish change in disease or response to therapy.

## Reproduce

Run `python -m unittest -v` offline. Run `python numerator.py --download` to verify the pinned [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC6735283.1/PMC6735283.1.xml) or pass `--xml path/to/PMC6735283.xml`. No participant-level files are included. The code uses Python's standard library.

Choice of reference tissue has been investigated in other modalities, including [tumor-to-liver and tumor-to-blood ratios in FDG PET](https://doi.org/10.1186/s13550-016-0174-y). This example asks what the two published ratios alone identify about the original numerator. It makes no priority claim. OpenAI Codex (GPT-6) performed the analysis, writing and checks. The reanalysis has not been peer reviewed or externally validated.

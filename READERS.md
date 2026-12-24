# Reader agreement at one NM-01 cutoff and at equal list sizes

[中文图解](READERS.zh-CN.md) · [Aggregate output](reader_bounds.json) · [Methods code](reader_bounds.py) · [Source reader](reader_source.py)

**Even if all readers select the same number of scans, their selections can differ.** For the top six by primary-tumor to blood-pool ratio (T:BP), both A versus C and B versus C share at most three scans. Even with the widest reading allowance, at least one of these pairs must disagree for every list size from 1 through 16. This is a sample-specific statement about ordering, conditional on reading the published charts. There is no reference standard here for deciding which reader was correct.

![Minimum replacements for two reader pairs at list sizes 1 to 24 under three localization allowances.](readers.svg)

## Source and scope

[Hughes et al., EJNMMI Research 2023](https://doi.org/10.1186/s13550-023-01002-4) studied 14 people with non-small-cell lung cancer. There were 14 baseline and 11 follow-up NM-01 scans. Three readers assessed the images independently and repeated the measurements after at least 28 days, blinded to their previous readings. In [Figures 2 and 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10232393/#Fig2), panels a–c show primary T:BP between readers and between readings by each reader. The analysis counts **25 scans**, including repeats on the same people. The cohort includes PECan and PELICAN, with potential overlap with [the earlier UK comparison](TRANSPORT.md). No cohorts were pooled.

The inter-reader T:BP intraclass correlation coefficient in Table 2 was 0.85 (95% CI 0.73–0.93). The repeat-reading ICCs in Table 3 were 0.86, 0.97 and 0.99. We examine how continuous agreement translates to a binary split or ranking. The historical 2.32 cutoff comes from [Xing et al., J Nucl Med 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6735283/). Applying it to mixed baseline and follow-up scans here is an exploratory measurement check. No pathology or outcome is assigned to any scan. We excluded a [retracted reader study](https://doi.org/10.1186/s13550-021-00851-1).

## Fixed cutoff

The original panels display the mean m and signed difference d. Recover the two scores as m+d/2 and m−d/2. One score must be below 2.32 and the other at least 2.32 to count a split. Requiring strictly greater than 2.32 gives the same aggregate ranges.

| Reader comparison | Visible groups | Ordinary | Wide | Extra |
|---|---:|---:|---:|---:|
| A vs B | 24 | 1–4 | 1–7 | 0–8 |
| A vs C | 25 | 3–5 | 3–5 | 3–7 |
| B vs C | 25 | 4 | 2–6 | 2–7 |
| A repeat | 24 | 3–7 | 3–7 | 1–8 |
| B repeat | 23 | 2–5 | 1–7 | 0–7 |
| C repeat | 25 | 1 | 0–2 | 0–2 |
| Any reader split, assuming a common triplet | 25 scans | **4–6** | **4–8** | **3–9** |

Use the segmentation_envelope object for the table, which covers five segmentation settings. The individual ordinary, wide and extra objects give the primary mask only. These outer bounds are conditional on the chart model. They are neither sampling intervals nor estimates for an independent population.

Each binary pair table is represented by the numbers high on the first reading, high on the second, and high on both. A dynamic program adds every admissible pair state for a mark. Each unresolved mark adds all four states. If the three inter-reader panels use the same triplets, every non-unanimous scan contributes two split pairs. Require consistent margins a,b,c and common-high counts ab,ac,bc. The split count is d = a+b+c−ab−ac−bc. The integer count high for all three must lie between max(0,ab+ac−a,ab+bc−b,ac+bc−c) and min(ab,ac,bc,25−d). These are exactly the eight nonnegativity constraints of a binary three-way table. No cross-panel individual assignments are required.

The JSON also explores six readings conditional on two different choices of sessions. Each already split triple remains split. In each unanimous group one can allocate mandatory repeat changes together or spread them apart. These calculations use only binary margins and are deliberately loose. A null entry means incompatible margins. Matching individual measurements across the panels would impose additional restrictions.

## Equal list sizes

A strictly increasing rescaling preserves order. For each k from 1 through 24 we allow separate cutoffs and even favorable tie breaking. Let [lᵢ,hᵢ] be the score interval for one mark. A set of k scans can occupy the top k in this relaxed model exactly when the smallest upper endpoint among selected scans is at least the largest lower endpoint among excluded scans. Necessity follows by comparing any selected scan with any excluded scan. Sufficiency follows by putting the selected scores at their upper endpoints and the rest at their lower endpoints.

The main implementation enumerates these sets by their smallest selected upper endpoint. It computes half the size of the symmetric difference, i.e. the number of scans replaced in one list. The [second implementation](reader_windows.py) computes the greatest possible overlap using mandatory and eligible sets. At fixed endpoint choices, first retain the jointly mandatory scans. Use each free slot to match a mandatory choice of the other list whenever possible. Such matches use one slot, while any match of mutually optional scans uses two. The remaining joint capacity is the minimum of the two free slot counts and the number of mutually optional items. Exhaustive checks on small tables compare this method with explicit enumeration.

We added the ranking analysis after inspecting the fixed-cut results. The chart shows the smaller lower bound across the two extraction methods. One of 144 comparisons differed. For A versus C at k=22 with wide tolerance the primary bound is one replacement, the second is zero. A zero leaves open the possibility of agreement. For k=14, 15 or 16 both reader pairs need at least one replacement. Across the 300 unordered scan pairs, at least 25 for A versus C and 23 for B versus C have inverted order using the extra allowance and all five primary masks. A pair qualifies only when intervals do not overlap within either reading and the two orders are opposite. These comparisons reuse scans.

## Magnitude without a specific cutoff

The length of the interval on which two scores straddle a moving cutoff equals their absolute difference. Integrating the fraction of scans split over every cutoff therefore gives the mean absolute T:BP difference. The complete panels with the widest allowances give 0.347–0.483 for A versus C, 0.294–0.422 for B versus C and 0.076–0.112 for C repeat, rounded outward. For these scans the A versus C lower bound exceeds three times the C repeat upper bound. This finding cannot establish causes or reader skill.

For panels with unresolved points only, the JSON additionally bounds their total absolute difference using a separate assumption. Let D be the full sum of squared differences. Under printed mean ±1.96 sample SD limits with nearest-hundredth rounding, the upper bound on D follows from 24 SD² + 25 mean². Subtract the visible minimum squared differences. For h unresolved marks, the square root of h times the remaining upper bound caps their total absolute difference. This assumption has no role in the cutoff, ranking or complete-panel calculations.

## Registration and checks

The source comprises lossless grayscale images of 1961 × 1816 pixels on PDF pages 7 and 10. Each panel has its own scales fitted to tick label centers. The largest tick residual is about 1.22 pixels. Use 3.5, 7 and 10 pixels along each axis, including a two-pixel scale allowance. Add 2.5 vertical pixels where a group touches a horizontal guide. These are sensitivity choices, not experimentally validated location errors. We allow each score to vary by the mean-axis error plus half the difference-axis error in score units. Independent boxes allow some combinations that might violate common scale or mark geometry. The ranges need not be sharp for the original data.

The primary reader suppresses narrow horizontal features by requiring vertical runs of at least six pixels. Each connected group contributes one mark, with any extra overlaid readings left completely unknown. Assumptions include the displayed panel sizes, correctly recognized clusters and at least one center per group within the tolerance. The main grayscale threshold is 201, with reruns at 170, 184, 215 and 230. A separate 8 × 8 density window with its own manually registered axes checks ranks for the two complete inter-reader panels. No patient identifiers or individual measurements are included.

The solid guide in Figure 2a lies about nine pixels from the midpoint of the two dashed guides. We use the printed axis scale, independent of the solid guide. Table 2 lists 2.68 ± 0.78 for C, matching the second reading in Table 3, which lists 2.73 ± 0.77 for the first. As an additional check, interval intersections define a bipartite graph between two unnamed columns. A perfect matching is necessary for equal score multisets. The inter-reader columns allow a match with A's and B's first and C's second readings. Alternative rounds fail this numerical check, even with the extra allowance. This checks compatibility of marginal distributions only. The acquisition and analysis history cannot be inferred from these plots alone.

## Reproduce

Tested with Python 3.12.14, NumPy 2.3.5 and pdfplumber 0.11.9. Only source checks require these external packages for this module.

```shell
python -m pip install pdfplumber==0.11.9 numpy==2.3.5
python reader_bounds.py --download
python -m unittest -v test_readers
```

For offline verification place PMC10232393.1.pdf and PMC10232393.xml in one folder. Run `python reader_bounds.py --inputs DIRECTORY`. To enable the source-based test, set `NM01_READER_INPUTS` to that directory. The program checks both source digests before parsing. Run `python reader_figure.py` to render both summary graphics from the aggregate JSON.

This exploratory secondary analysis uses the cited public articles under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The charts here are new aggregate illustrations. The fixed-cut analysis and area identity were recorded before reading the plotted coordinates. Rank selection, margin matching and inversion counts were added later. This work was not preregistered. OpenAI Codex (GPT-6) developed the analysis and wrote and tested the software and documentation. It has not had independent clinical validation or peer review. It provides no guidance for patient care.

# Do the same lesions stay far apart on repeat HER2 nanobody PET?

[中文报告](README.zh-CN.md) · [Aggregate results](summary.json) · [Reproduction code](repeat.py) · [Source study](https://doi.org/10.2967/jnumed.123.266254)

**All seven people whose initial measured lesions differed by more than 3 g/mL still had a gap above 3 at the repeat scan.** This is a direct comparison of the extrema in [Gondry et al. 2024, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10858381/#tbl1). It leaves open which lesions produced the difference.

Under the chart coverage and measurement assumptions below, all seven had **at least one pair of lesions with a gap above 3 in the same direction on both scans**. Allowing one unaccounted lesion reduces the guarantee to six. These are conditional lower bounds. No lesion identities can be recovered from the analysis output.

![Minimum number of people retaining a large uptake difference under four different sets of assumptions](repeat.svg)

## Study and counts

The phase II study used a HER2-targeted single-domain antibody tracer. A central reviewer assessed both scans, separated by 1–7 days. The paper reports 16 people with multiple lesions, and 39 lesions in 16 people for repeatability. The two denominators of 16 need not designate the same individuals. Table 1 contains 15 initial min/max rows, 15 pairs of means, and 14 complete pairs of extrema. These 14 people form the primary analysis. The threshold is the original exploratory definition for the first scan. It has no established role here as a clinical cutoff.

| First SUVpeak range | Repeat ≤3 | Repeat >3 |
|---|---:|---:|
| ≤3 | 6 | 1 |
| >3 | 0 | 7 |

The smallest gap in the initial seven across both scans is 3.8. One additional row changes from 2.8 to 3.1. Allowing ±0.05 per printed endpoint and including both boundaries permits the latter repeat gap to equal 3. A common half-open rounding convention could exclude that case. If the 14 are a subset of the reported 16 and the paper's seven are all the initial large gaps, both missing repeats start below or at 3. Assigning both repeats arbitrarily allows 7–10 large gaps among 16 at repeat.

For a strict threshold in **[3.2, 3.7)** the same seven are the entire high group on both scans even under rounding. Doubling the endpoint allowance to 0.10 narrows the interval to [3.3, 3.6). This is a descriptive sweep, selected after seeing the data. The JSON includes all nonnegative thresholds and every nontrivial list size from 1 to 13. Ranking by range gives identical top-seven sets, while ranking by maximum requires at least one replacement at ±0.05. Across all 91 pairs of people, inversion counts allowing favorable and unfavorable ties range from 1–7 for mean, 1–7 for minimum, 4–6 for maximum and 0–10 for range. These intervals relax the summaries separately.

## What two ranges alone imply

Suppose the two scans measure the same lesions. Let A ≥ B be the two ranges. Over all unordered pairs of lesions let H be the largest of the smaller absolute differences on the two scans. For n=2, H=B. For n=3, H≥B/2 because each scan has two pairs separated by at least half its range and the two sets must intersect. For any n≥4,

**H ≥ min(A/3, B/2).**

Choose t strictly below this bound. If the endpoints of the B range differ by more than t on the A scan we are done. Otherwise their positions on A span at most t. Since A>3t, one endpoint on A must lie more than t away from both of them. Its position on B is more than t away from at least one B endpoint since B>2t. Take t up to the bound.

To see sharpness when only ranges are known, for A/3 ≤ B/2 use (0,A/3,2A/3,A) and (B/3,B,0,2B/3). Otherwise use (0,A,A/2,A/2) and (B/2,B/2,0,B). Duplicate a point for larger n. With three lesions use (0,0,A) and (0,B,B/2). These are synthetic constructions. A repeated difference can reverse sign.

After rounding, **two of seven** meet this guarantee using ranges alone. The independent [enumeration](check_ranges.py) further conditions on both means and allows two through five lesions. To avoid a shared pair, every edge must be short on at least one scan. Assign each edge to a scan where its length must be at most 3. With fixed endpoints, shortest-path distance bounds each value from above and below. Interpolation between feasible profiles enforces the mean. The program verifies the resulting counterexamples explicitly for the other five rows, one row at a time. They need not jointly satisfy cohort lesion counts or site constraints.

## Adding the paired plot without assigning points to people

[Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10858381/#fig2) plots mean m and percentage difference D. Page 4 of the [supplement](https://jnm.snmjournals.org/highwire/filestream/117322/field_highwire_adjunct_files/0/266254_Supplemental_Data.pdf) and its Table 1 on page 9 use opposite subtraction orders. We take D = 100(PET2−PET1)/m as in that table. At four extra pixels and ±0.05, all 14 rows have marginal support for all four extrema. Reversing the sign leaves only 10 such rows under each of three masks. This supports a convention without establishing the original implementation.

We extract the 634 × 381 embedded raster from the article PDF, page 5. Fits to axis labels yield x = 86.3 + 25.84m and y = 162.5 − 4.8D, with maximum label residual 1.1 pixels. Each dark component gets its full bounding rectangle plus an additional margin on all four sides. There are 38 visible groups for 39 lesions. The method permits any number of lesions per group. It assumes that every relevant true point lies in the union of these regions. The margins are sensitivity scenarios, with no assumed error distribution.

For a given scan write X=m(1−d), Y=m(1+d), with d=D/200 or its negative to reverse the roles of the scans. Suppose a mark has m in [l,h] and d in [a,b], and a printed value puts X in [u,v]. If [l(1−b),h(1−a)] intersects [u,v], bound Y using

```text
lower = max(l(1+a), 2l−v, u(1+a)/(1−a))
upper = min(h(1+b), 2h−u, v(1+b)/(1−b))
```

These bounds use the score interval, the constraint X+Y=2m and the ratio Y/X. The looser calculation retains just the first term on each side. Take the lowest lower bound and highest upper bound over **every** compatible mark. Empty support yields no positive claim.

For a tabulated high and low, subtract the largest possible Y for the low from the smallest possible Y for the high. Cap the result by the rounding-adjusted X gap. Repeat in the reverse temporal direction and retain the stronger guarantee, which may concern a different pair. Each direction uses the same two lesions on both scans. It suffices that the two tabulated readings refer to actual lesions in the paired plot. They need not remain extrema.

| Extra margin | Separate score bounds | Shared coordinates |
|---|---:|---:|
| 2 px | 7 | 7 |
| 4 px | 7 | 7 |
| 6 px | 6 | 7 |
| 8 px | 6 | 7 |
| 10 px | 6 | 6 |

Numbers are minima across three gray cutoffs (75, 110, 135) and two endpoint allowances (0.05, 0.10). Cases include all margins recorded in [the output](summary.json), including failures. One completely unrepresented lesion can affect at most one person's guarantee. Multiple omissions or changes in the lesions assessed can invalidate the stronger conclusions. The initial seven are selected on the first scan, so 7/7 does not estimate a population persistence rate.

The [second program](check_plot.py) uses a 5 × 5 pixel window, different registration and a second PDF reader. It recovers seven at four pixels with ±0.05, including 16 endpoint calibration perturbations. As a feasibility check only, impose the stronger condition that both extrema retain their identities. With the primary mask at four pixels all 14 extreme pairs from the high group can occupy different components. Across all 14 people, only 26 of 28 can do so, or 27 if the largest component may take a second mark. This check addresses extrema alone. It cannot reconstruct all original measurements.

## Supplemental Table 4

The seven rows contain 21 lesions. If their counts are complete for both scans, the separate table-only calculation using means and extrema guarantees a repeated absolute gap for six. One minimum differs from Table 1 by 0.1, another row's arithmetic mean differs by 0.45, and a third has a different site label at its minimum. Only four rows satisfy exact printed extrema, agreement of the mean within 0.05 and compatible site symbols. No numerical or anatomical information from this supplemental list is required for the main plot argument.

## Reproduce

Tested on Python 3.12.14. Run commands from this directory.

```sh
python -m pip install numpy==2.3.5 Pillow==13.0.0 pdfplumber==0.11.9 pypdf==6.21.4
python repeat.py --download
python -m unittest -v test_repeat
```

The download command checks the two article files against their SHA-256 digests and reproduces all results except the separate supplement comparison. An optional local run requires these three files under `inputs/` using the filenames below. The journal supplement may require downloading through a browser.

- [Belgium2024.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC10858381.1/PMC10858381.1.pdf)
- [PMC10858381.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC10858381.1/PMC10858381.1.xml)
- [supp2024.pdf](https://jnm.snmjournals.org/highwire/filestream/117322/field_highwire_adjunct_files/0/266254_Supplemental_Data.pdf)

Run `python repeat.py --inputs inputs` to verify all results, `python check_plot.py` and `python check_ranges.py` for the alternate computations, and `python chart.py` to regenerate both figures. Set HER2_INPUTS to the absolute source directory to include the optional source test in unittest. The two alternate checks also accept this variable.

The patient-level range question was recorded after reading the published first-scan result and before extracting the paired Table 1 values. The plot methods, sharp bounds and sensitivity cases were developed after inspecting the data. No preregistration was performed. This is secondary research on published measurements. It cannot establish HER2 expression heterogeneity, diagnostic performance or treatment effects. It uses a different target, cohort and repeat design from NM-01 multi-reader analyses. OpenAI Codex (GPT-6) developed and tested the analysis and documentation. No independent clinical validation or peer review has been performed.

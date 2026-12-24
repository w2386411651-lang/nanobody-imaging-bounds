# Can one NM-01 threshold recover both observed rates in a second study?

**In these samples, the answer depends on how a pathology score of exactly 1% is classified.** For TPS >1%, no deterministic high-score cutoff on the UK biopsy-matched observations reaches both Shanghai sample rates. This holds even when the four missing Shanghai labels are assigned in the least favorable way. A counterexample exists for TPS ≥1%. This exploratory result comes from a chart and two small studies. It gives no patient-care guidance.

[中文解读](TRANSPORT.zh-CN.md) · [Aggregate output](transport.json) · [Threshold calculations](transport.py) · [Chart reader](read_pecan.py)

![The two Shanghai targets require 8 and 6 detections, compared with UK maxima of 2 and 4 under the ordinary reading model.](threshold.svg)

## What was measured

- [Xing et al., J Nucl Med 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6735283/) reported 2.32 as the ROC-derived split on 2 h primary-tumor to blood-pool ratio (T:BP). Tables 1 and 3 give 16 imaging results and 12 primary-tumor 22C3 pathology results. Their comparison places 1% on the low side. We count a score ≥2.32 as high and check >2.32 separately. None of the printed Shanghai precision intervals touches the cutoff.
- [Hughes et al., Br J Cancer 2025](https://doi.org/10.1038/s41416-025-02991-w) reported Pearson correlations for 15 participants in the UK PECan cohort. [Figure 2a](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081918/#Fig2) averages baseline ratios for the lesion(s) corresponding to the biopsy. This is our primary transfer comparison. Figure 2b uses the primary tumor for every participant. Only 5/15 had primary-tumor histology. These are two readings of the same cohort.
- Both studies used NM-01, imaging at about two hours and maximum counts with an aortic-arch blood-pool reference. Scanners, sampling sites, case mix and pathology assays differ. The UK study used SP263. [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12081918.1/41416_2025_2991_MOESM1_ESM.docx) also reports 14 results labelled 22C3. Neither UK assay has an observed TPS of exactly 1%.

## A fixed cutoff and the best possible ordering answer different questions

| Data, TPS >1% | TP / FP / TN / FN at 2.32 | Sensitivity | Specificity | Balanced accuracy | AUC |
|---|---|---|---|---|---|
| Shanghai, available labels | 6 / 0 / 4 / 2 | 6/8 | 4/4 | 0.875 | 0.875 |
| UK, matched, SP263 | 6 / 2 / 3 / 4 | 6/10 | 3/5 | 0.600 | 0.54–0.56 |
| UK, primary only, SP263 | 6 / 2–4 / 1–3 / 4 | 6/10 | 1/5–3/5 | 0.40–0.60 | 0.30–0.54 |

UK ranges are conditional on the ordinary reading model below. The endpoints in a row are dependent. For example, two false positives imply three true negatives. In 2a the fixed counts also hold for >2.32. With a wider vertical error of one marker radius, TP spans 6–7 and FP 2–3 in 2a, with AUC 0.46–0.60. Pearson correlation near 0.45 measures association with a continuous percentage. It need not imply accurate classification at this binary boundary.

In a simple independent-binomial sampling model the separate 95% Clopper–Pearson intervals for UK 2a sensitivity and specificity are 0.262–0.878 and 0.147–0.947. They are wide, marginal and conditional on the counts. For ambiguous counts the JSON gives the envelope of these intervals. No allowance for cutoff selection in Shanghai, sampling bias or measurement drift is implied. The reported gap in empirical rates does not establish a population difference.

## Why moving the cutoff alone cannot always work

For sensitivity at least s and specificity at least t with P positives and N negatives, we need k = ceil(sP) true positives and at most j = N − ceil(tN) false positives. Sort both classes in descending score order. The kth positive must strictly exceed the (j+1)th negative. If so, setting the cutoff at that positive works. Otherwise any cutoff admitting it admits too many negatives. A common nondecreasing transformation followed by a single deterministic threshold cannot split ties or reverse this order.

1. For the original 12 complete observations the target is 75% sensitivity and 100% specificity. The UK matched sample would need at least 8/10 with zero false positives. It can retain only 2/10 without false positives in the ordinary reading model, at most 3/10 under the wider error.
2. Of four unlabelled Shanghai cases one exceeds 2.32. Making that one negative and the other three positive simultaneously minimizes both rates, at **6/11 and 4/5**. All 16 assignments are checked. The matched UK SP263 sample now needs at least **6 of 10**, with at most **one** false positive.
3. Even with one false positive, at most **four** positives can be retained. On the matched plot the second-highest negative sits 52.5 pixels above the sixth-highest positive and 22 pixels above the fifth-highest. Moving both markers 9 pixels toward each other leaves gaps of 34.5 and 4 pixels. Even independent 10-pixel movements leave a positive gap in both comparisons.
4. Replacing UK SP263 labels by 22C3 changes one positive to negative and leaves one result missing. Within each SP263 percentage we enumerate every allocation of the reported 22C3 labels. Excluding the missing result or filling it either way leaves 8–9 positives and 6–7 negatives. The easier target still needs at least five positives at no more than one false positive. Removing positives or adding negatives cannot improve that fifth-versus-second separation.
5. **Counterexample.** With TPS ≥1%, the easiest Shanghai completion instead has 6/12 and 3/4. In UK 2a with 22C3, omitting the missing result or filling it negative gives eight positives. At the digitized centers, a cut of 3.31 yields 4/8 with 5/6 or 6/7 specificity. This is an after-the-fact mathematical witness, with no clinical recommendation. Only one of 16 Shanghai assignments allows this exception. It is possible but no longer guaranteed in the wider reading model.

The claim under the least favorable completion is confined to 2a. For 2b the widened model permits other outcomes. Results exclude decreasing rules, randomized decisions, subject-specific recalibration, multiple cutoffs and additional predictors.

## Image assumptions and reproducibility

The PDF contains raster panels Im8 (676 × 453) and Im9 (681 × 457) on page 5. Pixel coordinates start at zero. The reader uses the embedded JPEGs directly, checks all tick spacings, and finds colored vertical chords at the columns implied by the SP263 frequency table. It tests channel 1 minus channel 0 >72 in the inverted CMYK stream. At the zero column of 2a a left chord at x=12 separates five markers. The two 2% markers are read near x=31. This assumes correct horizontal group assignment and ordinary circular marks. No horizontal jitter is simulated. A second visual read and mask variations at x=11 and 12, with contrasts 60, 72 and 84, checked the main conclusion.

For 2b one high negative and two edges of a dense cluster are resolved. We allow two more negatives anywhere between the extreme negative centers, including empty spaces. These are deliberately conservative outer bounds. Figure 1e has overlapping primary markers and was not used for imputation. The 2a center estimate gives Pearson r ≈ 0.451. In 2b placing the two uncertain marks at the low cluster midpoint gives r ≈ 0.29495, close to the reported 0.30. Different compatible positions can round differently. The correlation was never used to choose the missing coordinates.

The ordinary localization allowance is ±1.5 vertical pixels, and the stress allowance is ±9 pixels. These are analysis choices. For comparisons to a fixed 2.32 we additionally allow ±1 pixel for axis ticks. Order statistics and AUC use a common increasing scale, so tick calibration cancels. AUC awards half credit for a tied pair. To maximize sensitivity, specificity and AUC, move every positive to its upper endpoint and every negative to its lower endpoint. Reverse these movements for the minima. For each pathology allocation these two corners suffice by monotonicity. The output reports ranges for each quantity separately. A positive signed gap means the target is attainable.

In the JSON, possible_shanghai_completions counts the Shanghai assignments for which some allowed UK configuration admits a cutoff. guaranteed_shanghai_completions counts assignments for which every configuration admits some cutoff, which can differ between configurations. This is an existence check on these observations.

## Reproduce the audit

Tested with Python 3.12.14, pdfplumber 0.11.9 and Pillow 13.0.0. These dependencies are needed only for the new chart audit. JPEG decoding may differ across platforms. A mismatch stops the check.

```shell
python -m pip install pdfplumber==0.11.9 Pillow==13.0.0
python transport.py --download
python -m unittest -v
```

For offline use, place the three files named in [read_pecan.py](read_pecan.py) in one directory. Run `python transport.py --inputs DIRECTORY`. To include the source-based threshold sweep in the tests, set the environment variable `NM01_INPUTS` to that directory. The program verifies SHA-256 before parsing. It writes no article files or per-participant readouts. The two open publications are credited above under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). All calculations, chart measurements and interpretations here are separate secondary analyses.

The fixed split, matched panel, primary-only comparison, zero-false-positive question, alternative assays and reading uncertainty were chosen before reading coordinates. The articles, pathology margins and reported correlations were already known. The all-completions comparison and error margins were added after inspecting the chart. This was not preregistered. OpenAI Codex (GPT-6) developed the analysis, wrote and tested the software and drafted the explanations. There has been no independent human clinical validation or peer review of this work.

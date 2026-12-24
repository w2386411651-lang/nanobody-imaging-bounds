# Nanobody imaging across repeat scans, readers and studies

[中文说明](README.zh-CN.md) · [Methods and assumptions](METHODS.md) · [Exact fractions](results.json)

## HER2 PET on repeat scans

**[Did the same lesions stay far apart?](her2/README.md)** In 14 people with both scans tabulated, seven had an initial uptake gap above 3 g/mL. All seven retained a gap above 3. The report separates this observation from the stronger claim about the same lesion pair. It gives a range-only guarantee, a conditional analysis of the published plot and a check for missing marks. This study uses a different tracer and population from the NM-01 reports below.

## NM-01 reader agreement and comparison across studies

**[How much could a misread chart change the result?](ROBUSTNESS.md)** In a follow-up to v1.3, each reader pair could agree on the top six only after allowing at least three marks per panel to have arbitrary values, in addition to the widest chart tolerance for the rest. For the top 15 or 16, one unrestricted mark was enough. This is a sensitivity calculation. The actual number of errors is unknown.

**[Version 1.3 compares the scans selected by three readers](READERS.md).** In a published study of 25 scans from 14 people, each reader's six highest primary tumor-to-blood-pool ratios would select at most three scans in common for A versus C and for B versus C. This holds under both chart-reading methods and all three position tolerances tested. The exploratory report shows every list size from 1 to 24 and checks a historical cutoff. The plots cannot tell us which reader was correct.

**[Version 1.2 checks a fixed cutoff in a second study](TRANSPORT.md).** On the UK biopsy-matched NM-01 plot, allowing one false positive permits detection of at most 4/10 positives. Matching even the least favorable Shanghai sample rates requires at least 6/10 under the original TPS >1% rule. The report includes a counterexample under ≥1%, small-sample uncertainty and the extra dependencies for reading the chart. The comparison concerns one ratio. It cannot validate the difference between two references discussed below.

**Can four missing pathology results reverse a comparison of two imaging scores?** In [Xing et al.'s NM-01 lung cancer study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6735283/), 16 participants had imaging scores and 12 had an available primary-tumor PD-L1 percentage. At two hours the tumor-to-blood-pool ratio ranked the two groups (above 1% vs at most 1%) better than the tumor-to-lung ratio for **all 16 possible assignments** of the four missing labels.

The paired difference in ROC area (AUC) ranged from **+0.118 to +0.286** after allowing for rounding. This is an exploratory reanalysis of one published table. The range describes attainable extremes in that table. Sampling uncertainty, measurement error beyond rounding and performance in a new population remain open.

![Paired AUC differences under missing labels and rounding. At two hours blood pool minus lung is positive. The change over time for blood pool crosses zero.](bounds.svg)

## Can the tumor count itself be recovered?

**[Version 1.1 adds two counterexamples](NUMERATOR.md).** Hold both ratios fixed. One possible set of unnormalized tumor counts yields AUC at most 31/63, another at least 2/3, across all missing labels and both threshold conventions. The constructions allow rounding and use a single bound on the spread of both reference measurements. The original counts remain unknown. Run `python numerator.py --download` to verify [the exact results](numerator.json).

## Why pairing matters

Compute the worst blood-pool AUC and the best lung AUC separately and the difference is **−4/33**. Those two extremes require different pathology labels for the same people. Keep each person's label fixed across both scores and the minimum difference becomes **+7/55** at printed precision. Allow each number to move by half its last printed unit and the minimum becomes **+13/110**.

| AUC difference | 12 measured | All 16, printed scores | All 16, including rounding |
|---|---:|---:|---:|
| Blood pool − lung at 2 h | +0.281 | +0.127 to +0.286 | +0.118 to +0.286 |
| Blood pool − lung at 1 h | +0.031 | −0.091 to +0.183 | −0.091 to +0.190 |
| Blood pool, 2 h − 1 h | +0.125 | −0.092 to +0.192 | −0.100 to +0.200 |
| Lung, 2 h − 1 h | −0.125 | −0.142 to −0.067 | −0.150 to −0.058 |

**What could change the conclusion?** Reversing one known binary label at a time removes the two-hour guarantee in 2 of 12 scenarios. The minimum falls to −0.100. This hypothetical check gives no evidence of mislabeling. Removing one row at a time preserves the sign in all 16 scenarios. The original question concerned change over time using the full pathology percentages. With printed blood-pool scores, the difference in concordance can range from −7.94 to +16.51 percentage points. The same-time comparison was added after inspecting the initial results.

## Run the original table audit

Python 3.10+ with the standard library. Tested with Python 3.12.14. The first two commands work offline with synthetic examples. The third retrieves the [pinned article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC6735283.1/PMC6735283.1.xml) into memory, verifies its SHA-256, joins Tables 1 and 3 by identifier and checks [the archived aggregates](results.json).

```sh
python -m unittest -v
python concordance.py
python audit.py --download
```

An existing copy works with `python audit.py --xml path/to/PMC6735283.xml`. Success prints `PASS` and four pairs of endpoints. Run `python figure.py` to regenerate the chart. No original article or participant-level table is bundled.

### Try a synthetic example

```python
from paired_auc import paired_bounds

first = [1, 3, 2, 4, 5]
second = [3, 1, 2, 4, 5]
labels = [0, 1, None, None, None]
print(paired_bounds(first, second, labels))
# (Fraction(1, 3), Fraction(1, 2))
```

Separate extremes in this example give −1/3. The actual paired difference is always positive. For closed score intervals, use `interval_bounds` with a (low, high) pair per cell. For a strict but incomplete reference order, [concordance.py](concordance.py) computes which concordance counts two columns can attain together.

## Scope and provenance

The source study was published by [Xing et al., *Journal of Nuclear Medicine*, 2019](https://pubmed.ncbi.nlm.nih.gov/30796165/). This repository provides a separate statistical reanalysis. OpenAI Codex (GPT-6) developed the analysis, wrote the code and documentation, and ran the checks. The reanalysis has not undergone peer review or independent clinical validation. It offers no guidance for patient care. [Methods](METHODS.md) describes related work and why these calculations do not establish clinical superiority.

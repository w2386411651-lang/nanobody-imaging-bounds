# What the bounds identify

## Source and estimands

[Xing et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6735283/#tbl1) gives primary-tumor PD-L1 percentages. [Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6735283/#tbl3) gives tumor-to-lung (T:L) and tumor-to-blood-pool (T:BP) ratios at 1 h and 2 h. The program joins the 16 rows by participant number and excludes lymph-node measurements. Twelve pathology values are observed. For >1%, eight rows are positive and four are negative among these twelve. In their 32 cross-group comparisons, T:BP at 2 h scores 28/32 and T:L scores 19/32. The difference is 9/32. Different pairs can contain the same person.

The first question concerned the change in T:BP over time against pathology percentages. The same-time reference contrasts were added after early analyses of the table. The analysis is exploratory. There was no public preregistration. No probability model for missingness was used.

The SHA-256 of the [archived XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC6735283.1/PMC6735283.1.xml) is
`d1446b996e710f3dee9f8d00ea1ea54e537bd68c713bc76d8f80f122b1b7a487`. The program rejects unrecognized bytes before parsing. Consult the article for the original authors' claims and reuse terms.

## One binary label per row

Give a positive-negative pair one point if the positive has the higher score, half for a tie and zero otherwise. AUC is mean credit. For two aligned score columns A and B, let $d_i$ be the difference of their ascending midranks on row $i$. If a completed binary vector $y$ has $p$ positives and $n-p$ negatives, the two rank-sum corrections $p(p+1)/2$ cancel, so

$$
\mathrm{AUC}(A)-\mathrm{AUC}(B)=\frac{\sum_i y_i d_i}{p(n-p)}.
$$

For exactly $h$ additional positives the minimum uses the $h$ smallest unknown rank differences. The maximum uses the largest. Scanning $h$ by prefix sums in both directions gives sharp endpoints in $O(n\log n)$ time with both classes present. A constant second column has AUC 1/2 and yields the marginal bounds after adding 1/2 back. Separately optimized endpoints can require incompatible label assignments.

Each printed cell $x$ with $k$ decimal places defines the closed interval $x\pm 0.5\times 10^{-k}$. For a fixed label assignment the minimum difference uses low positive and high negative endpoints for A, with the converse for B. All pairwise extrema for that assignment hold simultaneously by monotonicity. Reversing the endpoints maximizes the difference. Exhaustive enumeration costs $O(2^m n^2)$ for $m$ unknown labels. With point intervals this direct count cross-checks the midrank calculation.

Closed endpoints allow exact ties at a rounding boundary. This model permits all combinations of cell perturbations, even though ratios can share a numerator. A more restrictive measurement model could narrow the bounds. Other errors could widen them. All endpoints are attainable under the stated assumptions. Some intermediate values may be impossible.

## Percentage-scale time comparison

Compare only rows with unequal pathology. A pair concordant in the score earns one point and a score tie earns half. Divide by the number of pairs with unequal pathology, which can vary with the completion. Use the same completion at both times before subtracting.

Order the missing observations in blocks with equal percentages. Each block joins an observed percentage or lies in a gap. Each measured value can receive one block. An open gap can hold as many distinct blocks as there are missing rows for a continuous percentage. For whole percentages, cap this count at the number of unoccupied integers in the gap. Include 0 and 100 if available. Every allowed completion has such a placement and every permitted placement can be realized. Enumerating these placements suffices for the two marginal scores and their difference at printed precision.

There are 9,099 distinct triples of comparable pair count and two doubled scores with continuous completion and 7,022 with integer completion. Both give extrema of −17/214 and +35/212 for the change. The triples describe mathematical possibilities, without imputing actual measurements.

## Companion for strict orders

[concordance.py](concordance.py) uses a separate model with a strict reference order. For one column, each unmeasured row can be placed in any gap of the known order. Moving a score $x$ past a known score $a$ changes its credit by $\operatorname{sign}(x-a)$. The gain from crossing any consecutive block is nondecreasing in $x$. Leftmost maximizing gaps are therefore nondecreasing in $x$, and minimizing gaps are nonincreasing. Ordering the free rows accordingly within each gap gives simultaneous extrema. Equal scores receive half credit.

For two untied columns the program enumerates reachable pairs of counts by building a common reference order one row at a time. Each prefix set has a bit for each reachable count pair. Appending a row is legal only after its known predecessor, if any. The counts increase by the numbers of earlier rows with smaller scores in each column. Merging bitsets gives exactly the attainable pairs by induction. The worst-case number of subsets is exponential. Use small examples. This routine does not handle ties in the reference and is separate from the percentage analysis.

## Reading the output

The [JSON](results.json) keys gt1 and ge1 mean >1% and ≥1%. The keys ref2 and ref1 mean T:BP minus T:L at each time. The keys dTBP and dTL mean 2 h minus 1 h. Drop and flip summarize single-row deletion and single known-label reversal with rounding at 2 h. The latter is a stress test. The counts are scenarios, with no assigned probability. The measured field uses only observed pathology. The other endpoints use all rows except a specified deletion. Printed and rounding differ only in allowable score variation.

## Related work

[Glueck et al. (2009)](https://doi.org/10.1186/1471-2288-9-4) studied bias when comparing paired tests with incomplete verification. [Li (2026), preprint v1](https://arxiv.org/abs/2612.01729v1) discusses rank differences under selective verification. [Cutbill and Tabri (2022)](https://arxiv.org/abs/2202.11895) address missing data and population Kendall correlation. This release applies existing rank principles to one finite table and includes reproducible counterexamples. It makes no priority claim for the rank identity or the sorting rule.

The bounds address missing entries in this sample. They provide neither population confidence intervals nor evidence that choosing a different reference improves patient outcomes.

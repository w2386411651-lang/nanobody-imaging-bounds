# How many arbitrary errors could erase a difference between readers?

[中文图解](ROBUSTNESS.zh-CN.md) · [Reader analysis](READERS.md) · [Code](reader_contamination.py) · [Aggregate results](reader_contamination.json)

In [Hughes et al. 2023, Figures 2b and 2c](https://pmc.ncbi.nlm.nih.gov/articles/PMC10232393/#Fig2), readers A and C and readers B and C scored the same 25 NM-01 scans from 14 people. The [v1.3.0 analysis](https://github.com/w2386411651-lang/nanobody-imaging-bounds/releases/tag/v1.3.0) compared high primary tumor-to-blood-pool ratios at every list size. This post hoc check asks what would happen if a few plotted marks were entirely unreliable.

**For the top six, three unrestricted marks per panel are necessary and sufficient for identical lists to become possible.** Even if one mark has completely arbitrary scores for both readers, at least two replacements in one list are required. With two such marks at least one replacement is required. These bounds apply separately to each of the two comparisons. Selecting 15 or 16 scans is much less robust. With one unrestricted mark, identical lists become possible in each comparison.

| Number of unrestricted marks | Top 6 A/C | Top 6 B/C | Top 7 A/C | Top 7 B/C |
|---|---:|---:|---:|---:|
| 0 | 3 | 3 | 2 | 2 |
| 1 | 2 | 2 | 1 | 1 |
| 2 | 1 | 1 | 1 | 1 |
| 3 | 0 | 0 | 0 | 0 |

Each cell is a lower bound on replacements in one list. Relaxing a single mark can only change that scan's two measurements. Swapping entries directly in a list bypasses ordering constraints. These operations can give different counts, as at k=7.

## Minimum number of unrestricted marks permitting agreement

| List size | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A/C | 1 | 1 | 1 | 2 | 2 | 3 | 3 | 2 | 2 | 1 | 1 | 0 |
| B/C | 1 | 1 | 0 | 1 | 2 | 3 | 3 | 3 | 3 | 2 | 2 | 1 |

| List size | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A/C | 1 | 2 | 1 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| B/C | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

We take the minimum for each entry across five grayscale masks and a window-based extraction. A zero permits agreement. Each entry allows different errors. No single configuration need realize the entire table or both panels.

## Two ways to solve the problem

All 25 marks stay in the panel. For q of them the two scores can take any values. For the others use the widest [reading allowance](READERS.md#registration-and-checks), 10 pixels per axis with a 2.5 pixel vertical bonus near guides, initially relaxing scores into independent intervals.

At fixed candidate cutoffs let a and b be the mandatory sets for the two readers, with A and B their eligible sets. A mark is mandatory if its lower endpoint exceeds the cutoff and eligible if its upper endpoint reaches the cutoff. Favorable ties are allowed. It suffices to use the smallest selected upper endpoint in each column, or infinity if all selected entries are unrestricted.

1. **Enumerate the unrestricted marks.** For each choice remove them from both mandatory sets and insert them in both eligible sets. Skip cutoffs where either list cannot have size k. The minimum number of replacements is the maximum of |a ∖ B|, |b ∖ A|, |a ∪ b| − k and k − |A ∩ B|. To see sufficiency, match jointly mandatory choices first. Use spare slots to match the other side's mandatory choices when possible, then match mutually optional choices. Counting the remaining unmatched entries gives the four bounds above. Minimize over the cutoffs and choices of q marks.
2. **Count the necessary edits directly.** Before relaxing any mark set M = a ∪ b and I = A ∩ B. For a common list every mark in M ∖ I must be freed. Let c be this count. Once freed, any common size from |M| − c to |I| + c is possible. Each step beyond either end costs one more edit. The minimum number of unrestricted pairs is therefore max(c, |M| − k, k − |I|), minimized over cutoff pairs.

The two calculations agree on whether zero replacements are possible for q from 0 to 3. A separate enumeration of actual lists checks all cases with one arbitrary error. A synthetic check compares 15,504 combinations of four-mark tables and error budgets with explicit list enumeration.

## Can the readings share the same pixel displacement?

For the lower bounds we allowed the two scores to move independently. For a feasible upper bound we impose joint movement of each retained mark in the mean–difference plane. Use up to 10 pixels on each axis with no guide bonus. Let x and y be the central scores, p the allowed mean change, and z half the allowed difference change. The two changes are u+v and u−v with |u| ≤ p and |v| ≤ z. For strict cutoffs s and t, selecting both is feasible exactly when

```text
s < x+p+z,  t < y+p+z,  s+t < x+y+2p.
```

Excluding both uses the reversed inequalities with p and z negated. The program adds a small strict margin and checks a grid of gaps between interval endpoints. Charge one unit whenever the chosen action requires freeing the pair. Starting from excluding every mark, take the k smallest incremental costs of inclusion. This produces feasible upper bounds. A finite grid can miss a cheaper solution.

The combined upper and lower bounds agree in every one of the 48 entries in the two list-size tables. Without the guide bonus, 286 of 288 setting-specific checks match. For A/C at k=19 under masks 201 and 215 the lower bound is zero and the strict grid finds a solution with one edit. Restoring the original 2.5-pixel vertical allowance near guides yields a feasible solution with zero edits in both cases. Under the original allowances all 288 bounds are attained. If all retained points stay at their central positions, the strict grid gives three edits at k=6 and four at k=7 for both comparisons.

## Reproduce

Use the packages listed in [the reader report](READERS.md#reproduce). Run `python reader_contamination.py --download` or `python reader_contamination.py --inputs DIRECTORY`. Run `python -m unittest -v test_contamination` with NM01_READER_INPUTS set to the source directory to include the full paper check.

This exploratory analysis measures sensitivity to chart errors. It cannot count actual errors, assess diagnostic accuracy or justify a clinical list size. OpenAI Codex (GPT-6) developed and tested this analysis. It has not had peer review or independent clinical validation.

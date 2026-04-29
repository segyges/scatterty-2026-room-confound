# Room-confound test for Scatterty et al. (2026)

A pre-registered test of whether **room assignment** (rather than infrasound
exposure per se) accounts for the aversive-response effect reported in:

> Scatterty et al., "Infrasound exposure is linked to aversive responding,
> negative appraisal, and elevated salivary cortisol in humans,"
> *Frontiers in Behavioral Neuroscience* 20, 2026.
> [10.3389/fnbeh.2026.1729876](https://doi.org/10.3389/fnbeh.2026.1729876)

The paper exposed n=18 participants to ~18 Hz infrasound and n=18 controls to
no infrasound, in two adjacent rooms, and reported elevated salivary cortisol
and more negative affect in the exposure group. The conclusion that the effect
is sub-audible relies on the blinding holding in **both** rooms. The
supplementary FFT panels suggest the subwoofer produced an audible harmonic
in one room and not the other; if true, the published effect would be a
within-room blinding-failure effect rather than a sub-audible response to
infrasound itself.

The released datasheet does not record room. Three structural facts in the
data still allow a test:

1. Subject IDs are chronological (the paper's ELISA description fixes this).
2. Two participants who tested simultaneously must be in different rooms and
   would receive adjacent IDs.
3. So if one room carried the effect, "elevated" subjects should tend **not**
   to be adjacent in ID order.

## TL;DR

**Negative result.** None of the three pre-specified tests rejects its null
at the α=0.05 threshold. Point estimates lean in the H1\*-predicted direction
but are well within what permutations of an H0 dataset produce. The released
data is consistent with H0 *and* underpowered against H1\*; n=35 is small and
the fraction of adjacent-ID pairs that share a time slot is unknown.

## Pre-registration

The full plan — composite, residualization, three tests, permutation
procedure, formal rejection thresholds — is in
[`PLANNED-METHODOLOGY.md`](./PLANNED-METHODOLOGY.md).

It was committed and tagged **before** the analysis script existed or any
test was run on the data:

- Pre-registration commit: `3bbbb99`
- Pre-registration tag: `v0-preregistration`

The tag locks the methodology and the source data file together at one point
in history; readers should compare any later commits to the tagged tree.

## Results

`n = 35`, `n_on = 18`. 10,000 permutations, fixed seed 20260428.

### Composite *with* Δcortisol (primary)

| Test | Statistic | Observed | One-sided p | Rejects null? |
|---|---|---|---|---|
| Primary lag-1 ρ̂₁ (full sequence) | Pearson | −0.124 | 0.294 | no |
| Primary view: lag-1 ρ̂₁ (on cell only) | Pearson | +0.131 | 0.780 | no |
| Secondary adjacent-elevated count C | count | 1 | 0.200 | no |
| Tertiary detection-Y r (within on cell) | point-biserial | +0.216 | 0.194 | no |

Asymptotic-equivalent rejection threshold for the primary test at n=35 was
ρ̂₁ ≲ −0.282; observed −0.124 falls well short.

### Composite *without* Δcortisol (cortisol-robustness check)

| Test | Statistic | Observed | One-sided p | Rejects null? |
|---|---|---|---|---|
| Primary lag-1 ρ̂₁ (full sequence) | Pearson | −0.167 | 0.216 | no |
| Primary view: lag-1 ρ̂₁ (on cell only) | Pearson | −0.140 | 0.379 | no |
| Secondary adjacent-elevated count C | count | 2 | 0.577 | no |
| Tertiary detection-Y r (within on cell) | point-biserial | +0.299 | 0.120 | no |

Raw output and a JSON dump are in [`results/`](./results).

## Reading the result

Per §9 of the pre-registration, the outcome here matches the case "all three
tests null → the data we have is not informative enough to distinguish; we
will say so."

Specifically:

- We **do not** claim the published effect is a room-confound artifact. The
  data does not show that.
- We also **do not** claim the absence of a room confound. The signs of the
  three primary statistics are all in the H1\*-predicted direction (negative
  ρ̂₁, low C, positive r), and §8 acknowledges in advance that at n≈35 these
  tests have limited power; a non-significant result is not strong evidence
  against H1\*.
- The cleanest way to actually settle this is for the original authors to
  release per-subject room and timestamp data. With those, the same
  hypothesis becomes a one-line test instead of a triangulation through
  adjacency structure.

## A wrinkle in execution

§3 of the pre-registration specified two runs — n=36 (retain the paper's
excluded subject) as primary, n=35 (match the paper's exclusion) as
supplementary — and described a contingency: "If the released data does not
flag the excluded participant (e.g., the row is silently absent), the n=35
form cannot be reproduced; in that case we run only the n=36 form."

That contingency was written backwards from what the released data actually
contains. **Subject 12 is silently absent.** There is no row to retain, so
**n=36 is not constructible**, only n=35 is. The dual-run comparison
collapses; the rejection decision is taken on the only runnable form. The
analysis script flags this in its header.

## Reproducing

```bash
uv sync
uv run python scripts/run_tests.py
```

Requires [uv](https://docs.astral.sh/uv/). Pinned environment in
`pyproject.toml` / `uv.lock`. Permutation seed and iteration count are
hard-coded constants at the top of `scripts/run_tests.py`.

## Layout

```
PLANNED-METHODOLOGY.md   pre-registration (tagged v0-preregistration)
README.md                this file
data/
  data sheet 1.csv               Frontiers supplementary, unmodified
  supplementary file 1.docx      Frontiers supplementary, unmodified
scripts/
  run_tests.py                   composite, residualization, three tests
results/
  results.json                   machine-readable results
pyproject.toml, uv.lock          pinned Python environment
```

## License / status

Analysis code is offered as-is for examination and reproduction. The data
files in `data/` are the paper's published supplementary material, included
unmodified for reproducibility; their license is whatever Frontiers /
the original authors specify.

# Planned methodology: room-confound test for Scatterty et al. (2026)

This document pre-registers an analysis plan **before any tests are run on the
data**. It exists so that the resulting analysis is interpretable as a
pre-specified test rather than as an exploration. The primary and secondary
tests below, including the composite outcome and the permutation procedure, are
locked in by this document.

Target paper: Scatterty et al., "Infrasound exposure is linked to aversive
responding, negative appraisal, and elevated salivary cortisol in humans,"
*Frontiers in Behavioral Neuroscience* 20, 2026.
DOI: [10.3389/fnbeh.2026.1729876](https://doi.org/10.3389/fnbeh.2026.1729876).

## 1. Background and motivation

The paper reports that participants exposed to ~18 Hz infrasound (n=18) showed
elevated salivary cortisol and more negative self-reported affect (irritability
during exposure, lower interest, higher "sad" rating of the music) relative to
controls (n=18), and interprets this as evidence that infrasound is aversive to
humans below the conventional limit of audibility.

The conclusion that infrasound acts non-audibly relies on participants being
unable to detect their assigned condition — i.e., on the blinding holding in
both of the testing rooms used in the study. We test the hypothesis that
**room assignment predicts response**. A positive result would indicate a
failure of blinding in one of the two rooms: some room-localized cue made the
infrasound-on condition distinguishable from the infrasound-off condition in
that room, regardless of cue modality (audible, mechanical, vibrational, or
other). Under that hypothesis the published "infrasound" effect would be a
within-room blinding-failure effect rather than a sub-audible response to
infrasound itself.

> **H1\***: One of the two testing rooms — the "blind-failure room" — carried
> the reported aversive response in the infrasound-on condition. The
> on × other-room cell and the two off cells are interchangeable baselines.

> **H0**: Room is interchangeable. The reported effect is genuinely driven by
> sub-audible infrasound exposure and is independent of room.

## 2. What the published data lets us do

Room is not recorded in the released datasheet, and per-subject session
timestamps are not published either. Two pieces of structure remain that we
can exploit:

1. **Subject IDs are chronological.** The paper's ELISA description ("Plate 1
   consisted of … participants 1 to 19 and Plate 2 … participants 20 to 36")
   only makes sense if IDs were assigned in collection order. We treat ID as a
   chronological rank.
2. **The pairing constraint.** Two subjects who tested simultaneously must be
   in different rooms (one each). Such pairs receive adjacent IDs, because IDs
   were assigned at session time. Therefore, every adjacent ID pair in the
   datasheet that originated from a shared time slot is **structurally forced**
   to span both rooms.

Adjacent ID pairs that did *not* share a time slot (sequential sessions on the
same day, or across days) are uninformative for room — room is independently
re-randomized between sessions. We do not know which adjacent pairs are which.
This dilutes signal but does not bias it.

## 3. Pre-specified composite outcome

For each subject *i* we compute an **aversiveness composite** Y_i. The
component variables are four of the outcomes the paper reports as showing
significant infrasound effects, sign-aligned so larger values mean more
aversive response:

- `+ z(irritability during exposure)`
- `+ z(music rated as sad)`
- `− z(interest after exposure)`
- `+ z(Δcortisol)` where Δcortisol = post − pre, single-thawed concentration

Each component is z-scored across all 36 (or 35, after the paper's excluded
sample) subjects, then summed with equal weights. **No post-hoc reweighting,
no component selection based on results, no alternative composites.** The
composite is residualized on assigned condition (music type × infrasound
on/off) via OLS before testing, so that the tests target between-subject
deviation from condition-predicted response rather than the condition effect
itself.

We do not include the paper's "music rated as interesting" effect in the
composite. It is near-redundant with "interest after exposure," and including
near-duplicate components would inflate the composite's apparent signal
without adding information. We also do not run separate tests on each
component variable. With four to five candidate outcomes and n=36, repeating
the analysis per-component would expand the implicit comparison count and
push the procedure toward p-hacking. The composite collapses these into a
single pre-specified outcome with one test per hypothesis.

**Sensitivity to the published exclusion.** The original authors excluded one
participant from cortisol analyses on the grounds that the post-exposure
saliva sample showed anomalously low cortisol and low viscosity consistent
with water contamination. That exclusion is a researcher judgment based on a
single sample's plausibility. We treat the **n=36 form, retaining the
subject, as the primary and more robust analysis**: a finding that holds
without subjectively filtering one row out is not contingent on a
researcher's plausibility judgment about that row. The **n=35 form, matching
the paper's exclusion, is reported alongside for comparison only**, and is
not used as a gate on the conclusion. Both forms are run on every test
specified below where the underlying data permits.

This dual-run is contingent on the released datasheet identifying which
subject was excluded. If the released data does not flag the excluded
participant (e.g., the row is silently absent or the cortisol values are
unmarked-missing without an indicator), the n=35 form cannot be reproduced;
in that case we run only the n=36 form and note that the comparison is
unavailable.

We will additionally report all results with cortisol excluded from the
composite as a robustness check, because cortisol has a known diurnal trend
and the released data does not contain time-of-day. This is not a substitute
for the primary test; both versions will be reported.

## 4. Primary test: lag-1 anti-correlation in chronological order

**Statistic.** ρ̂₁ = Pearson correlation between (Y_1,…,Y_{n−1}) and
(Y_2,…,Y_n) over the chronological ID sequence.

**Null.** Random permutation of Y values across IDs (10,000 iterations).
ρ̂₁ is recomputed on each permutation to construct the null distribution.

**Decision.** One-sided: H1\* predicts negative ρ̂₁, because every
simultaneous adjacent pair is forced to cross rooms and therefore (under H1\*)
contains at most one elevated subject. We report the one-sided p-value as
P(ρ̂₁_perm ≤ ρ̂₁_observed).

**Justification.** This statistic uses exactly one fact about room — the
pairing constraint — without requiring us to recover room labels for any
individual subject. It does not depend on a parametric model of the effect.
A null result is uninformative (low power, dilution from sequential
non-simultaneous adjacent pairs); a clearly negative ρ̂₁ is hard to produce
under H0, because under H0 adjacency in ID has no relationship to any latent
variable that influences Y.

We also report ρ̂₁ computed on the on-condition subjects only (preserving ID
gaps), as the on cell is where H1\* concentrates the signal and where
signal-to-noise should be highest. This is a pre-specified secondary view of
the primary statistic, not an additional hypothesis.

## 5. Secondary test: adjacent-elevated count within the on cell

**Statistic.** Within the n_on infrasound-on subjects, label the half with the
higher Y values "elevated" (median split, ties broken by raw cortisol Δ). Count
the number of adjacent ID pairs in the **full** 36-subject sequence in which
both members are in the on condition and both are elevated.

**Null.** Permute the elevated/non-elevated labels among the on-condition
subjects (10,000 iterations); recount.

**Decision.** One-sided: H1\* predicts the observed count is *below* the null
mean, because under H1\* the elevated on-subjects are exactly the right-room
on-subjects, and right-room subjects cannot share a simultaneous-pair adjacency
with another right-room subject.

**Justification.** Same structural fact as the primary test, expressed as a
discrete count rather than a correlation. This is the form most directly
matching the informal phrasing "the subjects driving the effect are not
adjacent to each other beyond chance." It serves as a robustness check that
the primary result is not an artifact of the continuous composite or of
outliers in Y.

## 6. Tertiary test (mechanism): detection-yes correlation within the on cell

**Statistic.** Within infrasound-on subjects, point-biserial correlation
between the participant's post-exposure response to "do you think the
infrasound was on?" (yes / no) and Y.

**Null and decision.** Permutation of detection responses among on-subjects;
one-sided, predicting positive correlation under H1\*.

**Justification.** The primary and secondary tests establish whether **room**
carried the effect. They do not distinguish "the condition was perceptible in
one room" from "the rooms differed in some way orthogonal to the participant's
perception" (e.g., temperature, lighting, researcher behavior). Under H1\*,
on-condition subjects in the blind-failure room could detect their condition
by whatever room-localized cue, and would therefore both answer "yes
infrasound on" *and* show elevated Y. A positive within-on-cell correlation
between detection-yes and Y is a direct signature of perceptibility-mediated
response, and would not be predicted by non-perceptual room confounds. The
paper reports overall detection at chance (p=0.241), which is consistent with
H1\* if roughly half the on-subjects were in the non-perceptible room.

## 7. Multiple comparisons and reporting

Three tests are pre-specified above. We report all three p-values regardless
of the order in which significance is or is not reached, with no selective
emphasis. Conclusions will be drawn from the **joint** pattern across the three
tests, not from any one in isolation:

- Negative ρ̂₁ + low adjacent-elevated count + positive detection-Y correlation
  → consistent with H1\* (room mattered, mediated by a perceptible cue —
  blinding failure).
- Negative ρ̂₁ and low adjacent-elevated count, but no detection-Y correlation
  → room mattered, but the carrier is not (or not only) participant
  perceptibility.
- ρ̂₁ near zero and adjacent-elevated count near chance → data cannot
  distinguish; H1\* not supported but not refuted (low power).
- Positive ρ̂₁ → actively inconsistent with H1\* in the sense it claims.

We will not adjust the three p-values for multiplicity, because they target
distinct claims (room structure vs. perceptibility mechanism) rather than
re-tests of the same claim. We will report this choice transparently. Per
the exclusion-sensitivity rule in §3, the **formal rejection decision is
taken on the n=36 (subject-retained) run** of each test. The n=35
(subject-excluded) run is reported alongside as supplementary information
only, not as a gate on the conclusion. If the n=35 run cannot be performed
because the released data does not identify the excluded subject, we report
only n=36 and note that the supplementary comparison is unavailable.

**Formal rejection thresholds.** For each of the three tests, we reject the
test's null hypothesis at one-sided permutation p < 0.05, evaluated against
the empirical permutation null distribution constructed from 10,000 random
permutations with a fixed seed. The decision is taken on the n=36 run.

For each test we also state the equivalent asymptotic threshold so the
critical region is decidable on paper before any data is touched. The
permutation null distribution will set the exact critical value; the
asymptotic figure is provided for transparency only. We give the asymptotic
value for both n=36 and n=35 so the reader can locate the supplementary run
on the same scale.

- **Primary (ρ̂₁ lag-1 autocorrelation).** Reject if ρ̂₁ falls at or below the
  5th percentile of the permutation null. Under the standard asymptotic null
  for sample autocorrelation (mean 0, SE ≈ 1/√(n−1)), the one-sided 5% tail
  is at ρ̂₁ ≈ −1.645/√(n−1): ρ̂₁ ≲ −0.278 at n=36 (primary),
  ρ̂₁ ≲ −0.282 at n=35 (supplementary).
- **Secondary (adjacent-elevated count C).** Reject if C falls at or below
  the 5th percentile of the permutation null, where the permutation
  reshuffles the elevated/non-elevated labels among on-condition subjects
  while holding their ID positions fixed. Under a binomial approximation
  (each of the n−1 adjacent positions independently containing two elevated
  on-subjects with probability ≈ k(k−1)/[n(n−1)], where k is the number of
  elevated on-subjects), the expected count is small (≈ 2 at n=36, k=9), so
  the critical region for one-sided rejection at α=0.05 will typically be
  C = 0. The permutation null fixes the exact critical C for each run.
- **Tertiary (detection-Y point-biserial r).** Reject if r falls at or above
  the 95th percentile of the permutation null. Under the asymptotic null
  (t = r·√(n_on−2)/√(1−r²) with df = n_on − 2), the one-sided 5% critical r
  is approximately r ≳ +0.40 for n_on = 18 and r ≳ +0.41 for n_on = 17.

These are statistical-significance thresholds. We do not impose an
additional effect-size floor; observed magnitudes will be reported alongside
the permutation p-values, and readers may judge effect size for themselves.
The pre-specified decision rule for declaring H1\* supported is the joint
pattern described above, evaluated on the n=36 run against these thresholds,
with the n=35 run reported in parallel for transparency.

## 8. Limitations we acknowledge in advance

- **n = 36** is small. Even under a perfectly true H1\*, the binomial /
  permutation tests have limited power; a non-significant result is not strong
  evidence against H1\*.
- **The fraction of adjacent ID pairs that were genuinely simultaneous is
  unknown.** Sequential adjacency (different time slots) carries no room
  information and dilutes signal toward zero. Without published timestamps, we
  cannot stratify on this.
- **Diurnal cortisol** is a known confound for any analysis involving cortisol
  in a study without restricted testing windows. Sessions ran 9 AM–5 PM, a wide
  diurnal range. We mitigate this by reporting the composite both with and
  without cortisol; we do not claim to fully resolve it.
- **Composite weighting is a researcher choice.** We have pre-specified equal
  weights on four sign-aligned z-scored components selected purely on the basis
  that the paper itself reports them as significant infrasound effects (with
  one near-redundant component dropped, as noted in §3). We will not report
  alternative weightings unless requested as an explicit robustness check, in
  which case they will be clearly labelled exploratory.
- **Room-agnostic by design.** Our tests do not assume which of the two
  testing rooms is the candidate blind-failure room — they only test whether
  *one* room carried the effect.

## 9. What would change our minds

- **Significantly negative ρ̂₁ and below-chance adjacent-elevated count and
  positive detection-Y correlation** → we would publicly claim the published
  effect is plausibly a blinding-failure confound localized to one of the two
  testing rooms, and recommend the original authors release per-subject room
  and timestamp data so the question can be settled.
- **Clearly null adjacency tests with a positive detection-Y correlation** →
  perceptibility may matter without room being the carrier (e.g., individual
  hearing/sensitivity differences); H1\* in the room-specific form is not
  supported.
- **Positive ρ̂₁** → H1\* in this form is refuted; the data show same-room
  consecutive adjacency *concordant* on aversiveness, which is not what an
  artifact-bearing room would produce.
- **All three tests null** → the data we have is not informative enough to
  distinguish; we will say so.

## 10. Reproducibility

The analysis script will be committed alongside this document. The pre-registration
is locked in by the commit hash of this file at the time of first commit; any
subsequent changes will be made as additional commits with explicit annotation
that they post-date data inspection. We will publish the script, the composite
values, and the permutation seed with the results.

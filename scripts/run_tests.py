"""Run pre-registered room-confound tests on the Scatterty et al. (2026) datasheet.

The plan in ../PLANNED-METHODOLOGY.md specifies three tests:
  - Primary: lag-1 autocorrelation of an aversiveness composite Y in chronological
    (subject ID) order. One-sided, predicting negative.
  - Secondary: count of adjacent ID pairs in which both members are infrasound-on
    AND both are "elevated" (top half of Y within the on cell). One-sided,
    predicting low.
  - Tertiary: point-biserial correlation between detection-yes and Y within the
    on cell. One-sided, predicting positive.

The released datasheet contains 35 rows; participant 12 is silently absent.
Per §3, only the n=35 form is runnable (the row to retain for n=36 is gone).
We run all tests with cortisol included and as a robustness check with cortisol
removed from the composite (see §3, last paragraph).

Permutation seed: 20260428 (the run date), fixed in advance and reported here.
10,000 permutations.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


SEED = 20260428
N_PERM = 10_000

REPO = Path(__file__).resolve().parent.parent
DATA_PATH = REPO / "data" / "data sheet 1.csv"
RESULTS_DIR = REPO / "results"
RESULTS_DIR.mkdir(exist_ok=True)


# ---- 1. Load -------------------------------------------------------------- #

def load() -> pd.DataFrame:
    df = pd.read_csv(DATA_PATH, encoding="utf-8-sig")
    df = df.sort_values("Participant").reset_index(drop=True)
    return df


# ---- 2. Composite construction ------------------------------------------- #

COMPONENTS = {
    "irritability_during": ("PANAS_During_Irritable", +1),
    "music_sad": ("PANAS_Descript_Sad", +1),
    "interest_after": ("PANAS_Interest_After", -1),
    "delta_cortisol": ("Cortisol_Change", +1),
}


def zscore(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    return (x - np.nanmean(x)) / np.nanstd(x, ddof=0)


def build_composite(df: pd.DataFrame, include_cortisol: bool) -> np.ndarray:
    """Sign-aligned, equal-weighted z-score sum across components.

    All components are observed for every subject in the released datasheet
    (verified before computation). Equal weights, no post-hoc reweighting.
    """
    parts = []
    for name, (col, sign) in COMPONENTS.items():
        if name == "delta_cortisol" and not include_cortisol:
            continue
        if df[col].isna().any():
            raise ValueError(f"Component {name} ({col}) has missing values; "
                             "composite construction must be revisited.")
        parts.append(sign * zscore(df[col].to_numpy()))
    return np.sum(parts, axis=0)


def residualize_on_condition(y: np.ndarray, df: pd.DataFrame) -> np.ndarray:
    """Regress Y on (music type) x (infrasound on/off), return residuals.

    Per §3: "residualized on assigned condition (music type x infrasound
    on/off) via OLS before testing".
    """
    music = (df["Song"].to_numpy() == "Unsettling").astype(float)
    infra = (df["Infra_Present"].to_numpy() == "On").astype(float)
    X = np.column_stack([np.ones_like(music), music, infra, music * infra])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


# ---- 3. Tests ------------------------------------------------------------ #

def lag1_autocorr(y: np.ndarray) -> float:
    a = y[:-1]
    b = y[1:]
    return float(np.corrcoef(a, b)[0, 1])


def perm_lag1(y: np.ndarray, rng: np.random.Generator) -> tuple[float, float, np.ndarray]:
    obs = lag1_autocorr(y)
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        null[i] = lag1_autocorr(rng.permutation(y))
    # one-sided: H1* predicts negative
    p = float((null <= obs).mean())
    return obs, p, null


def adjacent_elevated_count(df: pd.DataFrame, y_full: np.ndarray) -> int:
    """Count adjacent ID pairs in the FULL sequence where both members are
    on-condition AND in the elevated half of Y within the on cell.

    Median split on Y within the on cell. Ties broken by raw cortisol delta.
    """
    on_mask = (df["Infra_Present"].to_numpy() == "On")
    on_idx = np.where(on_mask)[0]
    y_on = y_full[on_idx]
    # Tie-break: combine Y_on with a tiny perturbation proportional to raw
    # cortisol delta. The perturbation is small enough not to flip non-tied
    # comparisons but resolves exact-equal Y values.
    cort = df["Cortisol_Change"].to_numpy()[on_idx]
    eps = 1e-9
    score = y_on + eps * (cort - cort.mean())
    k = len(on_idx) // 2  # half of n_on, rounded down
    # "elevated half" = top k by score
    order = np.argsort(-score)
    elevated_in_on = np.zeros(len(on_idx), dtype=bool)
    elevated_in_on[order[:k]] = True
    # map back to full-length boolean
    elevated_full = np.zeros(len(df), dtype=bool)
    elevated_full[on_idx] = elevated_in_on
    on_full = on_mask
    pid = df["Participant"].to_numpy()
    count = 0
    for i in range(len(df) - 1):
        if pid[i + 1] - pid[i] != 1:
            continue  # adjacent in datasheet but not adjacent IDs (e.g., 11 -> 13)
        if on_full[i] and on_full[i + 1] and elevated_full[i] and elevated_full[i + 1]:
            count += 1
    return count


def perm_adjacent_count(df: pd.DataFrame, y_on_resid: np.ndarray,
                        rng: np.random.Generator) -> tuple[int, float, np.ndarray]:
    """Permute elevated/non-elevated labels among on-condition subjects."""
    on_mask = (df["Infra_Present"].to_numpy() == "On")
    on_idx = np.where(on_mask)[0]
    pid = df["Participant"].to_numpy()
    on_full = on_mask
    n_on = len(on_idx)
    k = n_on // 2

    # observed
    obs = adjacent_elevated_count(df, y_on_resid)

    # build adjacency list of on-on neighboring positions with ID gap == 1
    on_on_pairs = []
    for i in range(len(df) - 1):
        if pid[i + 1] - pid[i] != 1:
            continue
        if on_full[i] and on_full[i + 1]:
            # store positions within the on_idx index
            pos_a = int(np.where(on_idx == i)[0][0])
            pos_b = int(np.where(on_idx == i + 1)[0][0])
            on_on_pairs.append((pos_a, pos_b))
    on_on_pairs_arr = np.array(on_on_pairs) if on_on_pairs else np.empty((0, 2), dtype=int)

    null = np.empty(N_PERM, dtype=int)
    template = np.zeros(n_on, dtype=bool)
    template[:k] = True
    for i in range(N_PERM):
        labels = rng.permutation(template)
        if on_on_pairs_arr.size == 0:
            null[i] = 0
        else:
            null[i] = int(np.sum(labels[on_on_pairs_arr[:, 0]] &
                                 labels[on_on_pairs_arr[:, 1]]))
    p = float((null <= obs).mean())
    return obs, p, null


def perm_detection_pointbiserial(df: pd.DataFrame, y: np.ndarray,
                                 rng: np.random.Generator
                                 ) -> tuple[float, float, np.ndarray]:
    on_mask = (df["Infra_Present"].to_numpy() == "On")
    detect = (df["Thought_Infra_On"].to_numpy()[on_mask] == "Yes").astype(float)
    y_on = y[on_mask]
    if detect.std() == 0 or y_on.std() == 0:
        return float("nan"), float("nan"), np.array([])
    obs = float(np.corrcoef(detect, y_on)[0, 1])
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        null[i] = np.corrcoef(rng.permutation(detect), y_on)[0, 1]
    # one-sided: H1* predicts positive
    p = float((null >= obs).mean())
    return obs, p, null


# ---- 4. Reporting -------------------------------------------------------- #

def fmt(x: float) -> str:
    if isinstance(x, float) and not np.isfinite(x):
        return "nan"
    return f"{x:.4f}"


def run(include_cortisol: bool) -> dict:
    df = load()
    y_raw = build_composite(df, include_cortisol=include_cortisol)
    y = residualize_on_condition(y_raw, df)

    # primary: lag-1 on full sequence
    rng = np.random.default_rng(SEED)
    rho_full, p_full, _ = perm_lag1(y, rng)

    # primary, on-cell-only secondary view
    rng2 = np.random.default_rng(SEED + 1)
    on_mask = (df["Infra_Present"].to_numpy() == "On")
    y_on = y[on_mask]
    rho_on, p_on, _ = perm_lag1(y_on, rng2)

    # secondary: adjacent-elevated count
    rng3 = np.random.default_rng(SEED + 2)
    c_obs, p_c, null_c = perm_adjacent_count(df, y, rng3)

    # tertiary: detection point-biserial
    rng4 = np.random.default_rng(SEED + 3)
    r_det, p_det, _ = perm_detection_pointbiserial(df, y, rng4)

    return {
        "include_cortisol": include_cortisol,
        "n": int(len(df)),
        "n_on": int(on_mask.sum()),
        "primary_rho1_full": rho_full,
        "primary_p_full": p_full,
        "primary_rho1_oncell": rho_on,
        "primary_p_oncell": p_on,
        "secondary_count": int(c_obs),
        "secondary_p": p_c,
        "secondary_null_mean": float(null_c.mean()),
        "secondary_null_max": int(null_c.max()),
        "tertiary_r": r_det,
        "tertiary_p": p_det,
    }


def main() -> None:
    df = load()
    print(f"# Pre-registered room-confound tests on Scatterty et al. (2026)")
    print(f"# Data: {DATA_PATH.name}, n = {len(df)} rows")
    print(f"# Participant 12 is silently absent in released data; n=36 form "
          f"is not constructible.")
    print(f"# Permutation seed = {SEED}, N_PERM = {N_PERM}\n")

    results = {}
    for include_cortisol in (True, False):
        label = "with_cortisol" if include_cortisol else "without_cortisol"
        r = run(include_cortisol=include_cortisol)
        results[label] = r
        print(f"## Composite {label} (n={r['n']}, n_on={r['n_on']})")
        print(f"  Primary (full-sequence lag-1):")
        print(f"    rho_1   = {fmt(r['primary_rho1_full'])}")
        print(f"    p (1-sided, lower) = {fmt(r['primary_p_full'])}")
        print(f"    asymptotic 5% threshold at n={r['n']}: "
              f"rho_1 <= {-1.645/np.sqrt(r['n']-1):.4f}")
        print(f"  Primary view (on-cell-only lag-1):")
        print(f"    rho_1   = {fmt(r['primary_rho1_oncell'])}")
        print(f"    p (1-sided, lower) = {fmt(r['primary_p_oncell'])}")
        print(f"  Secondary (adjacent-elevated count C):")
        print(f"    C       = {r['secondary_count']}  "
              f"(null mean {fmt(r['secondary_null_mean'])}, max {r['secondary_null_max']})")
        print(f"    p (1-sided, lower) = {fmt(r['secondary_p'])}")
        print(f"  Tertiary (detection-Y point-biserial r):")
        print(f"    r       = {fmt(r['tertiary_r'])}")
        print(f"    p (1-sided, upper) = {fmt(r['tertiary_p'])}")
        print()

    out = RESULTS_DIR / "results.json"
    out.write_text(json.dumps(results, indent=2))
    print(f"# Results written to {out.relative_to(REPO)}")


if __name__ == "__main__":
    main()

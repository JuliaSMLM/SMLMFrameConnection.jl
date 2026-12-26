# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What This Package Does

SMLMFrameConnection performs frame-connection on 2D SMLM localization data: combining repeated localizations of a single blinking fluorophore across frames into a single higher-precision localization. Implements the spatiotemporal LAP algorithm from Schodt & Lidke (2021).

## Development Commands

```bash
# Run tests (lab layout: Core = test/*.jl; Long = test/long/, slow, lab machine)
julia --project=. -e 'using Pkg; Pkg.test()'
GROUP=Everything julia --project=. -e 'using Pkg; Pkg.test()'

# Run a single test file (each file loads its own packages and test_helpers.jl)
julia --project=test test/test_frameconnect.jl

# Build docs locally
julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --project=docs docs/make.jl

# Quick REPL usage
julia --project=.
```

`test/runtests.jl` is the lab's template runner (do not edit): each `test/*.jl` runs in its own module, so every test file starts with `using Test, SMLMFrameConnection, SMLMData` and `include("test_helpers.jl")`. Groups are declared in `test/test_groups.toml`.

## Architecture

### Algorithm Pipeline

`frameconnect()` in `frameconnect.jl` is the main entry point. It orchestrates a 5-stage pipeline:

`frameconnect` first sorts a copy of the input by `(dataset, frame, x, y)`, ties broken by every other field (`_order_key`), and runs every stage on it (calibration and combination included), so results do not depend on input order; only `info.connected` is permuted back to the caller's order. Input carrying `z` is refused (`_check_2d`). Failed fits, with an infinite σ_x or σ_y as GaussMLE writes them, are left out with a warning (`_without_failed_fits`, also in `combinelocalizations`) and come back in `info.connected` at their places with `track_id` 0; NaN uncertainties are refused. More than 2000 localizations that compete for links trigger a `@warn` (the assignment is O(N³) in their number).

1. **Precluster** (`precluster.jl`): Spatiotemporal clustering using KDTree nearest-neighbor search. Links each localization to its `max_neighbors` nearest neighbors within `max_sigma_dist * (mean σ_i + mean σ_j)` among the localizations of its frame and the `max_frame_gap` frames before; preclusters are the connected components of those links (union-find). Stores cluster assignments in emitter `track_id` fields.

2. **Link** (`linking.jl`; the derivation is at the head of the file): `linklocalizations` weighs every pair of a precluster up to `max_frame_gap` frames apart: worth = log(P(next localization g frames later) × normal density of the distance / (P(no next one) × blinks starting per area and frame)). The links with the largest total worth are chosen (Hungarian.jl, separately for each set of links that compete). Gap probabilities, blink density and one scale for the reported uncertainties (median chi² of the links to the next frame, or of all links if fewer than `_SCALE_MIN_NEAR` are, at least 1) are measured on the links, and the links made again, until they no longer change (2 to 9 passes were usual) or `_LINK_PASSES` times, as in crowded samples, where up to 1% of the links go on changing without an effect on the shares of split and merged blinks. Half steps after the third pass, because links can go back and forth. Blink density leaves out blinks within `_SAME_PLACE` (2) localization errors, which are mostly the emitter's own returns, and is spread over the recording by the starts seen around each time (`_log_start_share`): with one rate for all times, strong bleaching merged neighbors and the scale ran up. The scale counts as 1 from `_SCALE_PRIOR_LINKS` extra links, so short recordings can still find it; fewer where emitters that stay on are most of the links (with all 20, five beads reported 2 times too precise read 1.26 and gave no warning). No fitted rate enters: the model of Schodt and Lidke (2021) knows only missed localizations, so molecules that go dark for 2 to 5 frames were split, and its k_on is poorly determined. Links are never longer than `max_frame_gap`. Both sides of the comparison are per area, so links do not depend on the unit of length. `frameconnect` warns when the scale reaches `_SCALE_WARNING` (1.3): uncertainties too small, a shaking sample, or moving molecules; the text also goes into `info.calibration.warning`. Still molecules with right uncertainties gave at most 1.2 in simulations with 100 links or more, also in clusters where most blinks merge (with the median over all links it ran up to 1.4 there), but 1.4 in clusters where one localization stands for several molecules lit at once; slow diffusion (0.001 μm²/s at 50 frames per second) stays below the limit. One scale serves all datasets: a sparse one with other uncertainties is overruled by a dense one. An emitter that stays on alone at its place in at least half of the frames (`_scale_lone_places!`: a bead) gets its own scale first; without it a bead with 0.25 nm reported and 0.5 nm of shaking came out in 201 tracks. Its links are weighed with that scale only, and in the scale of all others it counts as one link: molecules lit for 50 frames, or three beads in a sparse recording, otherwise pulled that scale to 1 and up to 13% of the other blinks were split. `gap_probabilities` is counted on the returned links, without the half count that is added while links are decided. Beyond about 3 times its reported uncertainty the preclusters already break it. `_cut_bridges!`: a failed fit with a huge uncertainty may not join two places farther than 5 errors apart (pairs are weighed one by one, so each of its two links looked fine).

3. **No rates.** 0.4.0 reports neither `k_off` and `p_miss` nor the rates of turning on and bleaching or the number of emitters. `k_off` was tried as log(A₁/A₂), from how often a localization has another one in its track 1 and 2 frames later; that is right where misses are independent, but on simulated movies that were detected and fitted it was 1.04 to 1.26 times too high at 0.1 lit emitters per μm² and frame and 1.3 to 1.8 times at 0.3, also when counted on the true blinks. A second emitter lit within about 1 μm hides the first, or its fit is filtered out, for as long as both are lit, which the tracks cannot tell from the end of a blink (`p_miss` read 0.02 to 0.05 where 0.56 to 0.59 were missing). A correction by the area in which a neighbor is not seen, from the pairs of localizations missing in the same frame, left 0.85 to 1.3 times. A rate that comes back must pass on such movies, not on exact simulated localizations. Turning on, bleaching and the number of emitters need assumptions about the emitters that single blinks do not hold.

4. **Calibrate** (optional, `calibration.jl`): When `config.calibration` is set, analyzes frame-to-frame jitter within connected tracks to estimate motion variance (`σ_motion²`) and CRLB scale factor (`k²`). The WLS fit over the pairs is per axis `Var(Δx) = A + B·(σ_x1² + σ_x2²)`, so `A = 2σ_motion²` (stored as `CalibrationResult.A`) and `B = k²`. Pairs with chi² under the current fit (full pair covariance, σ_xy included; a trial A < 0 enters the cut as 0) above the chi²(2) 99.7% point are dropped as mismatches; observed variances are divided by the truncation factor, each pair is weighted by the variance the fit predicts for it, and the fit iterates to convergence (unbiased under the model away from its bounds; near a bound the estimate is pushed away from it: with no motion, σ_motion ≥ 0 makes k about 1.5–2% low at 1,000 pairs with the clamp off, and with the clamp and a true k of 1, k ≥ 1 makes it about 2–3% high at 1,000 pairs with a motion term; a fixed cut on the uncalibrated chi² biased k toward 1). Applies corrected uncertainties `Σ_corrected = σ_motion² I + k² Σ_CRLB` before combination. The fit (`_pair_wls`) takes the pairs one by one, not in bins: with 20 equal-width bins over the reported range, one failed fit put every other pair in one bin and turned the calibration off, and equal-count bins lost small groups of dim localizations. Pairs with a localization reporting σ_x or σ_y above `_CAL_MAX_SIGMA` (0.1 µm) are failed fits and never collected: the chi² cut keeps them (chi² near 0), and where a motion term dominates one of them pulls the slope like tens of ordinary pairs. Failed fits of 0.03-0.1 µm stay in and can still shift k. Standard errors are the larger of the scatter about the line and what the model says of the pairs (a few pairs that decide the slope have no scatter: the line goes through them), and count the correlation of consecutive pairs, which share a localization (`_pair_sum_var`, `_pair_sum_var_model`). Links reach only `max_sigma_dist` times the summed errors, so on a sample that shakes by more than the reported precision the longest distances are missing and k and the motion term are off: from `_CAL_MAX_BEYOND` (5% of the steps beyond the limit under the applied fit, weighted as in the fit, so that a few pairs of a bead count as much as they decide) `warning` asks for a larger limit. One more check: `_scale_without_precise` fits again without the pairs far more precise than the median track: beads on a shaking sample decide the slope, and the fit without them is right. A check of how far the bins lie from the fitted line was tried and dropped: false detections gave a warning on right calibrations, and datasets whose uncertainties are wrong by different factors mostly lie on the line. `frameconnect` logs one message after the calibration (`_scale_warning`, plus the calibration's own `warning`), because what to say of the output uncertainties depends on its outcome. Correcting the fit for the limit was tried and dropped: it is exact only for round covariances and two-frame tracks, and a larger limit mostly gives the right values. `_calibration_bins` (about equal numbers of pairs, at most 20 bins of at least 10) and `r_squared` serve diagnostic plots only. The free fit is solved centered at the weighted mean (the uncentered normal equations cancel when the reported precisions barely vary). It is applied only when determined (B > 0, B ≥ 3 standard errors); when it is undetermined or impossible (reported precisions whose range is at most `_CAL_EQUAL_REL`, 1e-12, of the largest) the calibration falls back (identity correction) with the reason in `warning`. A determined fit whose bound binds (A < 0, or B < 1 with the clamp) is refit with that parameter held. Every applied fit must use at least 100 pairs (`_CAL_MIN_PAIRS`, counted after its own cut); otherwise it falls back. Pair fields are promoted to Float64 before any arithmetic.

Covariance numerics (`structdefinitions.jl`): any positive-definite input stays positive definite through every step, however close |σ_xy| is to σ_xσ_y. `_cov_det` (Float64, exact sign via fma, factored) is the entry check and every single determinant; `_det_add`/`_pair_cov_det` give det of a sum as a sum of non-negative terms (pair distances in `linking.jl`, the calibration cut); `_precision_mean` (combine, density centers) carries the summed precision's determinant, takes x relative to the localization with the largest x precision and y relative to the one with the largest y precision, and gives identical covariances their exact closed form (x₁ + Σ(xᵢ - x₁)/n, Σ/n; a group of one comes out unchanged); `_round_cov` rounds a covariance to the emitter type keeping it positive definite (bounded steps). Chi² and Mahalanobis distances use the sum-of-squares form `dx²/sxx + sxx(dy - (sxy/sxx)dx)²/det`.

5. **Combine** (`combinelocalizations.jl`): MLE weighted mean using full 2x2 covariance (precision-weighted). Produces higher-precision output localizations. The `track_length` config (inclusive `(min, max)` range, `nothing`=disabled) drops tracks whose localization count falls outside the range here (offset-safe: `ncumulative` spans all localizations, a `keep` mask selects which clusters to emit) — `info.connected` retains all tracks, so filtering only affects the combined output. `info.n_filtered` reports the count dropped.

### Data Flow

- Input/output: `BasicSMLD` from SMLMData.jl containing `Emitter2DFit` emitters
- Return: tuple `(combined::BasicSMLD, info::FrameConnectInfo)`

### Key Types

- `FrameConnectConfig <: AbstractSMLMConfig`: User-facing config (keyword-constructible)
- `FrameConnectInfo{T} <: AbstractSMLMInfo`: Algorithm output metadata (track assignments, rates, timing)
- `CalibrationConfig`: Optional uncertainty calibration settings (nested in `FrameConnectConfig.calibration`)
- `CalibrationResult`: Calibration diagnostics (nested in `FrameConnectInfo.calibration`, `nothing` when disabled)

### Dual API Pattern

`frameconnect()` accepts both kwargs and a `FrameConnectConfig` struct. The kwargs form constructs the config internally. Both `FrameConnectConfig` and `FrameConnectInfo` inherit from SMLMData abstract types.

## Dependencies

- **SMLMData.jl** (v0.7): Provides `BasicSMLD`, `Emitter2DFit`, `IdealCamera`, abstract config/info types
- **Hungarian.jl**: LAP solver in `linking.jl`
- **NearestNeighbors.jl**: KDTree for preclustering and the density of blinks

## Conventions

- Positions and uncertainties in microns
- Frame numbers are 1-based integers
- `track_id=0` means unconnected; populated values are compressed to `1:n_tracks`
- Mutating functions use `!` suffix with non-mutating wrappers (e.g., `compress_connectID!`/`compress_connectID`)
- Emitter precision type `ET` is derived from emitter field values, not SMLD type parameter

# SMLMFrameConnection

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaSMLM.github.io/SMLMFrameConnection.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaSMLM.github.io/SMLMFrameConnection.jl/dev)
[![Build Status](https://github.com/JuliaSMLM/SMLMFrameConnection.jl/workflows/CI/badge.svg)](https://github.com/JuliaSMLM/SMLMFrameConnection.jl/actions)
[![Coverage](https://codecov.io/gh/JuliaSMLM/SMLMFrameConnection.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaSMLM/SMLMFrameConnection.jl)

Frame-connection for single-molecule localization microscopy: linking localizations from the same fluorophore blinking event across consecutive frames into single, higher-precision localizations. Uses spatiotemporal LAP assignment to optimally connect temporally adjacent detections based on spatial proximity and measured blinking.

**Molecules must stay in place.** Frame connection reads the localizations of one blink as repeated measurements of one position and combines them into that position. It does not track molecules that move: it splits the path of a diffusing molecule into many short tracks, or, if the molecule moves slowly, averages the path into one position with an uncertainty far smaller than the path. Use a single-particle tracking program for such data.

## Installation

```julia
using Pkg
Pkg.add(["SMLMFrameConnection", "SMLMData"])
```

## Quick Start

```julia
using SMLMFrameConnection

# Frame connection on localization data
(combined, info) = frameconnect(smld)

# Output: combined high-precision localizations
println("$(info.n_input) → $(info.n_combined) localizations")
```

For complete SMLM workflows (detection + fitting + frame-connection + rendering), see [SMLMAnalysis.jl](https://github.com/JuliaSMLM/SMLMAnalysis.jl).

## Configuration

`frameconnect()` accepts keyword arguments or a `FrameConnectConfig` struct:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `n_density_neighbors` | 2 | Neighbors, at least, from which the local density of blinks is estimated, over at least 10 localization errors |
| `max_sigma_dist` | 5.0 | Sigma multiplier for preclustering distance threshold |
| `max_frame_gap` | 5 | Maximum number of frames from one localization of a blink to the next |
| `max_neighbors` | 2 | Maximum nearest-neighbors for precluster membership |
| `track_length` | `nothing` | Inclusive `(min, max)` range on localizations per track; tracks outside it are dropped (`nothing` disables). `info.n_filtered` reports the count dropped |
| `calibration` | `nothing` | `CalibrationConfig()` fits the CRLB scale `k` and a motion term `σ_motion` from consecutive localizations in tracks and applies `Σ = σ_motion² I + k² Σ_CRLB` before combining; results in `info.calibration`. It warns when `max_sigma_dist` keeps the longest distances out of the tracks, as where the sample shakes by more than the uncertainties: raise it then. On a sample that shakes, remove beads first: it warns when a few very precise localizations decide the fit. Datasets whose uncertainties are wrong by different factors get one correction that is right for none of them, mostly without a warning: connect those in separate calls |

**Input:** `Emitter2DFit` localizations (2D only) with finite `x`, `y`; finite `σ_x`, `σ_y` > 0; a positive-definite covariance (`|σ_xy| < σ_x σ_y`); for `frameconnect`, `frame` ≥ 1 and `n_frames` ≥ the largest frame (or 0). Other input is refused with an `ArgumentError`, except failed fits: a localization with an infinite `σ_x` or `σ_y`, as [GaussMLE.jl](https://github.com/JuliaSMLM/GaussMLE.jl) reports for a fit that measured nothing, is left out, and a warning counts them. Input order does not matter.

```julia
# Keyword form (most common)
(combined, info) = frameconnect(smld; max_frame_gap=10, max_sigma_dist=3.0)

# Config struct form (reusable settings)
config = FrameConnectConfig(max_frame_gap=10, max_sigma_dist=3.0)
(combined, info) = frameconnect(smld, config)
```

**Parameter guidance:** Default values work well for standard dSTORM/PALM data. `max_sigma_dist` limits how far apart localizations can be and still be compared, in units of their summed uncertainties (two that both lie within it of a third are compared too); for dense samples there is no need to lower it. For long dark states (dSTORM), increase `max_frame_gap` to 10-20. To discard single-frame blinks set `track_length=(2.0, Inf)`; a finite upper bound like `(2.0, 50.0)` also removes over-long tracks such as fiducial beads or sticky docking strands in dense DNA-PAINT. A very bright bead, whose reported uncertainty is far smaller than the shaking of the sample (more than about 3 times), still comes out in many short tracks: remove it by its photon count before frame connection.

**How links are decided.** The links are decided by what the data show: how often a localization is followed after 1, 2, … `max_frame_gap` frames, whether the molecule was missed or went dark in between; how far linked localizations scatter compared with their `σ_x` and `σ_y`; and how many blinks start per area and frame. These are measured on the links and the links made again, a few times. The links therefore allow for uncertainties that are reported too small, up to 3 times, or a sample that shakes from frame to frame. `info.uncertainty_scale` says by how much, and `frameconnect` warns from 1.3 on. From about 2.3 on the limit `max_sigma_dist = 5` splits blinks: raise it to 10 if the molecules stay in place. It is one number, the scatter of the typical localization. An emitter that stays on alone at its place, such as a bead, has its own, and counts as one link in that of the others. Two kinds of data need more: where the sample shakes and few of the molecules are much brighter than the rest, add the shaking to all `σ_x` and `σ_y` first (`sqrt(σ^2 + shaking^2)`), or the bright ones are split; and connect datasets whose uncertainties are wrong by different factors in separate calls. The uncertainties of the combined localizations are corrected only with `calibration`.

## Output Format

`frameconnect()` returns `(combined::BasicSMLD, info::FrameConnectInfo)`.

| Output | Description |
|--------|-------------|
| `combined` | High-precision combined localizations (main output) |
| `info.connected` | Input with `track_id` assigned (per-frame data with labels); 0 for failed fits |
| `info.n_input` | Number of input localizations |
| `info.n_tracks` | Number of tracks formed |
| `info.n_combined` | Number of output localizations |
| `info.n_filtered` | Number of tracks that `track_length` dropped |
| `info.gap_probabilities` | Share of the localizations whose track goes on 1, 2, … `max_frame_gap` frames later |
| `info.uncertainty_scale` | How many times farther than their reported uncertainties allow linked localizations scatter (at least 1) |
| `info.calibration` | Result of the calibration: `k_scale`, `sigma_motion_nm`, `calibration_applied`, `warning` and the fit; `nothing` without `calibration` |
| `info.elapsed_s` | Wall time (seconds) |
| `info.algorithm` | Algorithm used (`:lap`) |
| `info.n_preclusters` | Number of preclusters formed |

**No rates.** The rates at which blinks end and dark emitters return, the share of missed localizations and the number of emitters are not reported, because the tracks do not say them. Where the images of two lit emitters overlap, one or both are not localized, and that looks the same as the end of a blink: in simulated movies with 0.3 lit emitters per μm² and frame, detected and fitted, tracks ended 1.3 to 1.8 times as often as blinks. So there, a blink can be several tracks.

### Combination Method

Connected localizations are combined using maximum likelihood estimation (MLE) weighted mean with the full 2×2 covariance (per axis, without correlation):
- Position: `x_combined = Σ(x/σ²) / Σ(1/σ²)` (inverse-variance weighted)
- Uncertainty: `σ_combined = √(1/Σ(1/σ²))` ≈ `σ_individual / √n`
- Photons: summed across connected localizations

## Algorithm Pipeline

1. **Precluster**: Spatiotemporal clustering using KDTree nearest-neighbor search within `max_sigma_dist * σ` distance and `max_frame_gap` frames
2. **Link**: Weigh each possible link (distance and frame gap) against the start of a new blink, choose the best set as a linear assignment problem with Hungarian.jl, measure gaps, scatter and blink density on the links, and repeat
3. **Combine**: MLE weighted mean using full 2×2 covariance (precision-weighted)

## Example

```julia
using SMLMFrameConnection, SMLMData   # SMLMData provides the camera, emitter and SMLD types

# Create camera (pixel_ranges, pixel_size in μm)
cam = IdealCamera(1:512, 1:512, 0.1)

# Create emitters representing the same molecule blinking across 3 frames
emitters = [
    Emitter2DFit{Float64}(
        5.00, 5.00,    # x, y position (μm)
        1000.0, 10.0,  # photons, background
        0.02, 0.02, 0.0,  # σ_x, σ_y, σ_xy
        50.0, 2.0,     # σ_photons, σ_bg
        1, 1, 0, 1     # frame, dataset, track_id, id
    ),
    Emitter2DFit{Float64}(5.01, 5.01, 1200.0, 12.0, 0.02, 0.02, 0.0, 60.0, 2.0, 2, 1, 0, 2),
    Emitter2DFit{Float64}(5.02, 4.99, 1100.0, 11.0, 0.02, 0.02, 0.0, 55.0, 2.0, 3, 1, 0, 3),
]

smld = BasicSMLD(emitters, cam, 3, 1)

# Run frame connection
(combined, info) = frameconnect(smld)

# Result: Combined uncertainty ≈ σ_individual / √n_connected
println("$(info.n_input) → $(info.n_combined) localizations in $(info.elapsed_s)s")
```

## Utility Functions

### combinelocalizations
```julia
smld_combined = combinelocalizations(smld)
```
Combines emitters with the same `track_id` within a dataset. `track_id` 0 (unlinked) localizations pass through on their own. Use when you have pre-labeled data.

### defineidealFC
```julia
smld_connected, smld_combined = defineidealFC(smld; max_frame_gap=5)
```
For simulated data where `track_id` contains ground-truth emitter IDs (0, unlinked, stays on its own). Validates frame-connection performance against known truth.

## Algorithm Reference

> Schodt, D.J. and Lidke, K.A. "Spatiotemporal Clustering of Repeated Super-Resolution Localizations via Linear Assignment Problem." *Frontiers in Bioinformatics*, 2021. [DOI: 10.3389/fbinf.2021.724325](https://doi.org/10.3389/fbinf.2021.724325)

## Related Packages

- **[SMLMAnalysis.jl](https://github.com/JuliaSMLM/SMLMAnalysis.jl)** - Complete SMLM workflow (detection + fitting + frame-connection + rendering)
- **[SMLMData.jl](https://github.com/JuliaSMLM/SMLMData.jl)** - Core data types for SMLM
- **[GaussMLE.jl](https://github.com/JuliaSMLM/GaussMLE.jl)** - GPU-accelerated Gaussian PSF fitting
- **[SMLMSim.jl](https://github.com/JuliaSMLM/SMLMSim.jl)** - SMLM data simulation

## License

MIT License - see [LICENSE](LICENSE) file for details.

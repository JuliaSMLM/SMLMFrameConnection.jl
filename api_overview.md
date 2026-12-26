# SMLMFrameConnection API Overview

Frame-connection for 2D SMLM data: linking localizations from the same fluorophore blinking event across consecutive frames into single, higher-precision localizations. Uses spatiotemporal LAP assignment to optimally connect temporally adjacent detections based on their distance and on how often, how far apart and how densely localizations follow each other in the data.

## Main Functions

### frameconnect
```julia
# Kwargs form (most common)
(combined, info) = frameconnect(smld::BasicSMLD; kwargs...)

# Config form (reusable settings)
(combined, info) = frameconnect(smld::BasicSMLD, config::FrameConnectConfig)
```
Main entry point. Connects repeated localizations and combines them.

**Returns tuple `(combined, info)`:**
- `combined::BasicSMLD`: **Main output** - combined high-precision localizations
- `info::FrameConnectInfo`: Track assignments and algorithm metadata

### combinelocalizations
```julia
combinelocalizations(smld::BasicSMLD) -> BasicSMLD
```
Combines emitters sharing the same `track_id` within a dataset using the MLE weighted mean (full 2×2 covariance). `track_id` 0 (unlinked) localizations and tracks of one pass through unchanged. Use when `track_id` is already populated.

### defineidealFC
```julia
(smld_connected, smld_combined) = defineidealFC(smld::BasicSMLD; max_frame_gap::Int=5)
```
For simulated data where `track_id` indicates ground-truth emitter ID (0, unlinked, stays on its own). Useful for validation/benchmarking.

## Types

### FrameConnectConfig
```julia
@kwdef struct FrameConnectConfig <: AbstractSMLMConfig
    n_density_neighbors::Int = 2   # Neighbors, at least, for the local density of blinks
    max_sigma_dist::Float64 = 5.0    # Sigma multiplier for preclustering distance threshold
    max_frame_gap::Int = 5        # Maximum frame gap for temporal adjacency
    max_neighbors::Int = 2             # Maximum nearest-neighbors for precluster membership
    track_length::Union{Tuple{Float64,Float64}, Nothing} = nothing  # Inclusive (min,max) locs-per-track filter; nothing disables
    calibration::Union{CalibrationConfig, Nothing} = nothing  # Optional uncertainty calibration
end
```
Configuration parameters for frame connection. Use with `frameconnect(smld, config)` or pass fields as kwargs to `frameconnect(smld; kwargs...)`.

**Example:**
```julia
# Create config with custom settings
config = FrameConnectConfig(max_frame_gap=10, max_sigma_dist=3.0)
(combined, info) = frameconnect(smld, config)

# Equivalent kwargs form
(combined, info) = frameconnect(smld; max_frame_gap=10, max_sigma_dist=3.0)
```

### FrameConnectInfo{T}
```julia
struct FrameConnectInfo{T} <: AbstractSMLMInfo
    connected::BasicSMLD{T}       # Input with track_id assigned (uncombined)
    n_input::Int                  # Number of input localizations
    n_tracks::Int                 # Number of tracks formed (pre length-filter)
    n_combined::Int               # Number of output localizations (post length-filter)
    n_filtered::Int               # Tracks dropped outside track_length range (0 if disabled)
    k_on::Float64                 # Rate: dark → visible (1/frame)
    k_off::Float64                # Rate: visible → dark (1/frame)
    k_bleach::Float64             # Rate: photobleaching (1/frame)
    p_miss::Float64               # Probability of missed detection
    initial_density::Vector{Float64}  # Emitter density per cluster (emitters/μm²)
    elapsed_s::Float64            # Wall time in seconds
    algorithm::Symbol             # Algorithm used (:lap)
    n_preclusters::Int            # Number of preclusters formed
    calibration::Union{CalibrationResult, Nothing}  # Calibration diagnostics (nothing if disabled)
    gap_probabilities::Vector{Float64}  # Share of localizations whose blink goes on 1, 2, … frames later
    uncertainty_scale::Float64    # Scatter of linked localizations over the reported one (≥ 1)
end
```

**Access track assignments:**
```julia
(combined, info) = frameconnect(smld)
track_ids = [e.track_id for e in info.connected.emitters]
```

### ParamStruct
```julia
mutable struct ParamStruct
    initial_density::Vector{Float64}  # Emitter density per cluster (emitters/μm²)
    n_density_neighbors::Int            # Clusters for density estimation
    k_on::Float64                    # Rate: dark → visible (1/frame)
    k_off::Float64                   # Rate: visible → dark (1/frame)
    k_bleach::Float64                # Rate: photobleaching (1/frame)
    p_miss::Float64                  # Probability of missing localization when on
    max_sigma_dist::Float64               # Preclustering threshold multiplier
    max_frame_gap::Int                 # Max frames to the next localization of a blink
    max_neighbors::Int                      # Max nearest-neighbors for preclustering
end
```

**Photophysics terms** (not reliable: in simulations `p_miss` up to 3 times too low, `k_on` 4 to 180
times too high, the density 3 to 20 times off; the links do not use them):
- `k_on`: Transition rate from dark (non-fluorescent) to visible state
- `k_off`: Transition rate from visible to dark state
- `k_bleach`: Irreversible photobleaching rate
- `p_miss`: Probability localization algorithm fails to detect an "on" fluorophore

## Input Requirements

Input `BasicSMLD` must contain emitters with position uncertainties.

**Required fields:**
- `x`, `y`: Position (microns), finite
- `σ_x`, `σ_y`: Position uncertainties (microns), finite and > 0
- `σ_xy`: Position covariance (μm²); positive definite covariance, `|σ_xy| < σ_x σ_y`
- `frame`: Frame number; for `frameconnect`, ≥ 1 and `smld.n_frames` ≥ largest frame, or 0 (unknown)

**Optional fields:**
- `photons`, `σ_photons`: Photon count (summed in output)
- `bg`, `σ_bg`: Background
- `dataset`: Dataset identifier (default: 1)
- `track_id`: Set to 0 for input (populated by algorithm)

`frameconnect` refuses input that breaks these with an `ArgumentError` naming the
localization and field; `combinelocalizations` checks the same except the frame rules.
2D only: emitters that carry `z` are refused. Input order does not matter:
`frameconnect` sorts a copy by every field, and `info.connected` keeps the caller's order.

## Warnings

`frameconnect` logs one message when linked localizations scatter 1.3 times or more what their
uncertainties allow (`info.uncertainty_scale`): too small uncertainties, a sample that shakes,
molecules that move, or neighbors linked to each other. It adds that a calibration was asked for
and not applied, or that `max_sigma_dist` splits blinks or puts the calibration off; if the
molecules stay in place, connect again with twice the limit.

## Calibration (optional)

`FrameConnectConfig(calibration = CalibrationConfig())` fits, per axis, the variance of
the difference of consecutive localizations in a track, `Var(Δx) = A + B·(σ_x1² + σ_x2²)`,
with `A = 2σ_motion²` and `B = k²`, and applies `Σ = σ_motion² I + k² Σ_CRLB` before the
combination. `info.calibration::CalibrationResult` holds the applied `k_scale` and
`sigma_motion_nm`, the free fit (`A`, `B`, errors, R², bins) for diagnostic plots, the
applied `A_applied`/`B_applied`, and `warning`. Pairs with a localization that reports
σ_x or σ_y above 0.1 µm (a failed fit) are left out.
On a sample that shakes, remove beads first: a few very precise localizations decide the fit.
`CalibrationConfig` fields: `clamp_k_to_one = true`; `filter_high_chi2` and
`chi2_filter_threshold` are deprecated and ignored.

## Output

Output `combined` contains emitters with:
- Combined position via MLE weighted mean with the full 2×2 covariance: `Σ = (Σᵢ Σᵢ⁻¹)⁻¹`, `μ = Σ Σᵢ Σᵢ⁻¹ xᵢ` (per axis, without correlation: `x = Σ(x/σ²) / Σ(1/σ²)`, `σ = √(1/Σ(1/σ²))`)
- Summed photons
- `track_id` indicating connection group; frame, dataset and id of the track's earliest localization
- A track of one localization, and each `track_id` 0 localization, unchanged

## Dependencies

- SMLMData.jl (v0.7): BasicSMLD, Emitter types, AbstractSMLMConfig, AbstractSMLMInfo
- Hungarian.jl: Linear assignment problem solver
- NearestNeighbors.jl: Spatial clustering
- Optim.jl: Parameter estimation

## Algorithm Reference

Schodt & Lidke (2021), "Spatiotemporal Clustering of Repeated Super-Resolution Localizations via Linear Assignment Problem", Front. Bioinform.
https://doi.org/10.3389/fbinf.2021.724325

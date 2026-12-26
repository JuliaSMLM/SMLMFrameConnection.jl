# FrameConnectInfo struct for tuple-pattern return

"""
    FrameConnectInfo{T}

Secondary output from `frameconnect()` containing track assignments and algorithm metadata.

# Fields
- `connected::BasicSMLD{T}`: Input SMLD with track_id assigned (localizations uncombined)
- `n_input::Int`: Number of input localizations
- `n_tracks::Int`: Number of tracks formed (connection-stage count, pre length-filter)
- `n_combined::Int`: Number of output localizations (post length-filter)
- `n_filtered::Int`: Number of tracks dropped for falling outside the `track_length`
                     range. When `track_length === nothing` (default) this is `0`. Note
                     `n_tracks - n_combined == n_filtered` while the length filter
                     is the only cause of dropped tracks.
- `k_off::Float64`, `k_off_sigma::Float64`: Rate at which a blink ends (1/frame), measured on
                     the tracks, and its standard error
- `p_miss::Float64`, `p_miss_sigma::Float64`: Share of the localizations of a blink that are
                     missed, measured on the tracks, and its standard error
- `elapsed_s::Float64`: Wall time in seconds
- `algorithm::Symbol`: Algorithm used (`:lap`)
- `n_preclusters::Int`: Number of preclusters formed
- `calibration::Union{CalibrationResult, Nothing}`: Calibration diagnostics (nothing if disabled)
- `gap_probabilities::Vector{Float64}`: Share of the localizations whose blink goes on 1, 2, …,
                     `max_frame_gap` frames later, counted on the tracks in `connected` (no
                     entries beyond the length of the recording)
- `uncertainty_scale::Float64`: How many times larger than reported the scatter of linked
                     localizations is, from 1 to 3, one number for the whole input. Links are
                     decided with it, except those of an emitter that stays on alone at its
                     place (a bead, a very long blink): it has its own scale and counts as one
                     link here. It is the scatter of the typical localization: a few bright
                     molecules on a shaking sample, or one of several datasets, can have
                     another. The uncertainties in the output change only with `calibration`

# What the rates mean

- `k_off`: Rate at which a blink ends, because the emitter goes dark or bleaches: one blink does
  not tell the two apart
- `p_miss`: Share of the localizations of a lit emitter that are missed. Where some emitters are
  dimmer than others it is a mean that leans to the bright ones, which are missed less. A frame
  in which the emitter was lit too briefly to be localized does not count

Both come from how often a localization has another one in its track one and two frames later. They
do not depend on `max_frame_gap` from 2 on, are `NaN` below 2 and where the tracks hold no answer,
and take misses as independent from frame to frame. An emitter that is dark for a single frame
counts as lit and missed, so `k_off` comes out low and `p_miss` high where dark times are short:
`k_off` by 2 to 7% in simulations of blinks of 2 to 5 frames with dark times of 50 frames, by 13 to
17% with 20 frames. The shorter the blinks, the longer the dark times must be. With nothing missed,
blinks of 1 frame gave 0.7 times the true `k_off` and a `p_miss` of 0.13 with dark times of 20
frames, and the true values from 300 frames on; blinks of 0.3 frames gave 0.3 times and 0.7 with 20
frames, and still 0.8 times and 0.4 with 1,000. The standard errors do not include this. In clusters
where the blinks of neighbors are linked to each other `k_off` is low too, by up to 40% in
simulations of 8 molecules on a ring of 30 nm.

All localizations count the same, so a bead weighs as much as the many blinks that fill the same
number of frames: remove beads first. `track_length` does not do that: the rates are measured on
all tracks, also on those it drops.

How often dark emitters return, how many bleach, and how many emitters there are is not reported.
Single blinks do not say it without assumptions about the emitters, such as that each one blinks
once, or how many are lit at the start.

# Example
```julia
(combined, info) = frameconnect(smld)
println("Connected \$(info.n_input) → \$(info.n_combined) localizations")
println("Formed \$(info.n_tracks) tracks in \$(info.elapsed_s)s")
# Access track assignments via info.connected
# Check calibration results if enabled
if info.calibration !== nothing
    println("k_scale = \$(info.calibration.k_scale)")
    println("σ_motion = \$(info.calibration.sigma_motion_nm) nm")
end
```
"""
struct FrameConnectInfo{T} <: AbstractSMLMInfo
    connected::BasicSMLD{T}
    n_input::Int
    n_tracks::Int
    n_combined::Int
    n_filtered::Int
    k_off::Float64
    k_off_sigma::Float64
    p_miss::Float64
    p_miss_sigma::Float64
    elapsed_s::Float64
    algorithm::Symbol
    n_preclusters::Int
    calibration::Union{CalibrationResult, Nothing}
    gap_probabilities::Vector{Float64}
    uncertainty_scale::Float64
end

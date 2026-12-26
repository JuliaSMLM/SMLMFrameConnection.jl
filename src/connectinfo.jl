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
- `k_on::Float64`: Estimated on rate (1/frame)
- `k_off::Float64`: Estimated off rate (1/frame)
- `k_bleach::Float64`: Estimated bleach rate (1/frame)
- `p_miss::Float64`: Probability of missed detection
- `initial_density::Vector{Float64}`: Initial density estimate per cluster (emitters/μm²)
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

# Rate Parameter Interpretation

The rates and the density are not reliable: in simulations `p_miss` was up to 3 times too low,
`k_on` 4 to 180 times too high, and `initial_density` 3 to 20 times too high or too low. The
links do not use them.

The rate parameters describe the photophysics of blinking fluorophores:
- `k_on`: Rate at which dark emitters convert to visible state
- `k_off`: Rate at which visible emitters convert to reversible dark state
- `k_bleach`: Rate at which visible emitters are irreversibly photobleached
- Duty cycle = k_on / (k_on + k_off)
- For typical dSTORM: k_on << k_off (low duty cycle, mostly dark with brief blinks)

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
    k_on::Float64
    k_off::Float64
    k_bleach::Float64
    p_miss::Float64
    initial_density::Vector{Float64}
    elapsed_s::Float64
    algorithm::Symbol
    n_preclusters::Int
    calibration::Union{CalibrationResult, Nothing}
    gap_probabilities::Vector{Float64}
    uncertainty_scale::Float64
end

# The fields before 0.3.6.
FrameConnectInfo(connected::BasicSMLD{T}, args::Vararg{Any,13}) where {T} =
    FrameConnectInfo{T}(connected, args...)
FrameConnectInfo{T}(connected, n_input, n_tracks, n_combined, n_filtered, k_on, k_off, k_bleach,
                    p_miss, initial_density, elapsed_s, algorithm, n_preclusters,
                    calibration) where {T} =
    FrameConnectInfo{T}(connected, n_input, n_tracks, n_combined, n_filtered, k_on, k_off,
                        k_bleach, p_miss, initial_density, elapsed_s, algorithm, n_preclusters,
                        calibration, Float64[], 1.0)

# FrameConnectInfo struct for tuple-pattern return

"""
    FrameConnectInfo{T}

Secondary output from `frameconnect()` containing track assignments and algorithm metadata.

# Fields
- `connected::BasicSMLD{T}`: Input SMLD with track_id assigned (localizations uncombined). Failed
                     fits, with an infinite σ_x or σ_y, are in no track and have track_id 0
- `n_input::Int`: Number of input localizations, failed fits included
- `n_tracks::Int`: Number of tracks formed (connection-stage count, pre length-filter)
- `n_combined::Int`: Number of output localizations (post length-filter)
- `n_filtered::Int`: Number of tracks dropped for falling outside the `track_length`
                     range. When `track_length === nothing` (default) this is `0`. Note
                     `n_tracks - n_combined == n_filtered` while the length filter
                     is the only cause of dropped tracks.
- `elapsed_s::Float64`: Wall time in seconds
- `algorithm::Symbol`: Algorithm used (`:lap`)
- `n_preclusters::Int`: Number of preclusters formed
- `calibration::Union{CalibrationResult, Nothing}`: Calibration diagnostics (nothing if disabled)
- `gap_probabilities::Vector{Float64}`: Share of the localizations whose track goes on 1, 2, …,
                     `max_frame_gap` frames later, counted on the tracks in `connected` (no
                     entries beyond the length of the recording). It describes the tracks, not
                     the emitters
- `uncertainty_scale::Float64`: How many times larger than reported the scatter of linked
                     localizations is, from 1 to 3, one number for the whole input. Links are
                     decided with it, except those of an emitter that stays on alone at its
                     place (a bead, a very long blink): it has its own scale and counts as one
                     link here. It is the scatter of the typical localization: a few bright
                     molecules on a shaking sample, or one of several datasets, can have
                     another. The uncertainties in the output change only with `calibration`

# No rates

The rates at which blinks end and dark emitters return, the share of missed localizations and the
number of emitters are not reported: the tracks do not say them. Where the images of two lit
emitters overlap, one of the two or both are not localized for as long as both are lit, and that
looks the same as the end of a blink. In simulated movies with 0.3 lit emitters per μm² and frame,
detected and fitted, tracks ended 1.3 to 1.8 times as often as blinks. For the same reason a blink
can be several tracks, and the length of a track is not the length of a blink.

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
    elapsed_s::Float64
    algorithm::Symbol
    n_preclusters::Int
    calibration::Union{CalibrationResult, Nothing}
    gap_probabilities::Vector{Float64}
    uncertainty_scale::Float64
end

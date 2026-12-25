using SMLMData

"""
    (combined, info) = frameconnect(smld::BasicSMLD, config::FrameConnectConfig)
    (combined, info) = frameconnect(smld::BasicSMLD; kwargs...)

Connect repeated localizations of the same emitter in `smld`.

# Description
Repeated localizations of the same emitter present in `smld` are connected and
combined into higher precision localizations of that emitter. This is done by
1) forming pre-clusters of localizations, 2) solving a linear assignment problem for
linking the localizations of each pre-cluster into blinks, and 3) combining the linked
localizations using their MLE position estimate assuming Gaussian noise.

A blink is the localizations of one emitter that follow each other within `max_frame_gap`
frames. How likely the next one is after 1, 2, … frames, how far linked localizations
scatter, and how many blinks start per area and frame are measured on the data, over a few
passes, and decide the links (`info.gap_probabilities`, `info.uncertainty_scale`). The
photophysics rates in `info` are fitted for information; the links do not use them.

Warns when linked localizations scatter 1.3 times or more what their uncertainties allow:
the uncertainties are too small, the sample shakes, the molecules move, or neighboring
molecules are linked to each other. No warning does not mean that the molecules stay in place.

# Arguments
- `smld::BasicSMLD`: 2D localizations to connect, in any order. Positions must be
                     finite, σ_x and σ_y finite and > 0 with a positive-definite
                     covariance, frames 1-based and at most `n_frames` (when it is
                     set); otherwise an `ArgumentError` names the localization. Localizations that
                     carry z (3D) are refused with an `ArgumentError`; output emitters are
                     `Emitter2DFit`, so fields beyond those (e.g. a fit p-value) are not
                     carried into `info.connected`.
- `config::FrameConnectConfig`: Configuration parameters (optional, can use kwargs instead)

# Keyword Arguments (equivalent to FrameConnectConfig fields)
- `n_density_neighbors::Int=2`: Number of neighbors, at least, from which the local density
                             of blinks is estimated, over at least 10 localization errors
- `max_sigma_dist::Float64=5.0`: Multiplier of localization errors that defines a
                            pre-clustering distance threshold (see `precluster`)
- `max_frame_gap::Int=5`: Maximum number of frames from one localization of a blink to the
                        next
- `max_neighbors::Int=2`: Maximum number of nearest-neighbors inspected for precluster
                   membership (see `precluster`)
- `track_length::Union{Tuple{Float64,Float64},Nothing}=nothing`: Inclusive `(min, max)`
                   range on localizations per track; tracks outside it are dropped. `nothing`
                   is a no-op. `(2.0, Inf)` removes single-frame blinks; `(2.0, 50.0)` also
                   drops over-long tracks (beads, sticky strands), but not a bead that shakes by
                   more than about 3 times its reported uncertainty: that is many short tracks.
                   Remove such beads by their photon count before. The number dropped is reported
                   as `info.n_filtered` (see [`combinelocalizations`](@ref)).

# Returns
A tuple `(combined, info)`:
- `combined::BasicSMLD`: Connected localizations combined into higher precision results
- `info::FrameConnectInfo`: Track assignments and algorithm metadata (see [`FrameConnectInfo`](@ref))

# Example
```julia
# Using kwargs (most common)
(combined, info) = frameconnect(smld)
(combined, info) = frameconnect(smld; max_frame_gap=10)

# Using config struct
config = FrameConnectConfig(max_frame_gap=10, max_sigma_dist=3.0)
(combined, info) = frameconnect(smld, config)

println("Connected \$(info.n_input) → \$(info.n_combined) localizations")
println("Formed \$(info.n_tracks) tracks from \$(info.n_preclusters) preclusters")

# Access track assignments for downstream analysis
track_ids = [e.track_id for e in info.connected.emitters]
```
"""
function frameconnect(smld::BasicSMLD{T,E}; kwargs...) where {T, E<:SMLMData.AbstractEmitter}
    # kwargs form forwards to config form
    config = FrameConnectConfig(; kwargs...)
    return frameconnect(smld, config)
end

function frameconnect(smld::BasicSMLD{T,E}, config::FrameConnectConfig) where {T, E<:SMLMData.AbstractEmitter}
    t_start = time()
    _check_2d(smld, "frameconnect")
    _check_inputs(smld, "frameconnect")

    # Degrade gracefully on empty input: there is nothing to connect, so return
    # the (empty) input unchanged with a zeroed info. This short-circuits before
    # the downstream pipeline (precluster, estimateparams, ...), which otherwise
    # reduces over empty collections and throws (e.g. `counts` on an empty frame
    # vector, or `zero(Type{Any})` for an untyped empty emitter vector).
    if isempty(smld.emitters)
        # Mirror the non-empty path's calibration contract: when calibration is
        # configured, still emit a (graceful fallback) CalibrationResult rather
        # than `nothing`, so downstream code that reads `info.calibration.*` sees
        # the same shape for 0 and 1-2 localizations. analyze_calibration is
        # empty-safe (0 pairs -> calibration_applied=false fallback).
        cal_result = config.calibration === nothing ? nothing :
                     analyze_calibration(smld, config.calibration)
        info = FrameConnectInfo{T}(
            smld,                 # connected: input passthrough (no tracks to assign)
            0, 0, 0, 0,           # n_input, n_tracks, n_combined, n_filtered
            0.0, 0.0, 0.0, 0.0,   # k_on, k_off, k_bleach, p_miss
            Float64[],            # initial_density
            time() - t_start,     # elapsed_s
            :lap,                 # algorithm
            0,                    # n_preclusters
            cal_result,           # calibration: nothing if disabled, else fallback
            Float64[],            # gap_probabilities
            1.0,                  # uncertainty_scale
        )
        return (smld, info)
    end

    # Run the pipeline on a copy sorted by (dataset, frame, x, y), ties broken by the
    # other fields, so the result does not depend on the order of the input; track IDs
    # are mapped back to input order.
    perm = sortperm(smld.emitters; by = _order_key)
    smld_sorted = BasicSMLD(smld.emitters[perm], smld.camera, smld.n_frames,
                            smld.n_datasets, smld.metadata)

    # Prepare a ParamStruct to keep track of parameters used.
    params = ParamStruct()
    params.n_density_neighbors = config.n_density_neighbors
    params.max_sigma_dist = config.max_sigma_dist
    params.max_frame_gap = config.max_frame_gap
    params.max_neighbors = config.max_neighbors

    # Generate pre-clusters of localizations in `smld`.
    smld_preclustered = precluster(smld_sorted, params)
    clusterdata = organizeclusters(smld_preclustered)
    n_preclusters = length(clusterdata)

    # Estimate rate parameters.
    params.k_on, params.k_off, params.k_bleach, params.p_miss =
        estimateparams(smld_preclustered, clusterdata)

    # Estimate the underlying density of emitters.
    params.initial_density =
        estimatedensities(smld_preclustered, clusterdata, params)

    # Get nframes
    nframes = smld.n_frames > 0 ? smld.n_frames : maximum(e.frame for e in smld.emitters)

    # Link the localizations into blinks.
    connectID_sorted, gap_probabilities, uncertainty_scale =
        linklocalizations(smld_preclustered, params, nframes)
    scale_warning = _scale_warning(uncertainty_scale)
    isempty(scale_warning) || @warn "frameconnect: $scale_warning."
    connectID_final = Vector{Int}(undef, length(connectID_sorted))
    connectID_final[perm] = connectID_sorted

    # Connected localizations, in the sorted order: calibration and combination run on
    # these, so every stage sees one order and `combined` does not depend on the input
    # order either. `info.connected` is the same localizations in the caller's order.
    # Use emitter's native precision, not SMLD's type parameter
    emitters_sorted = smld_sorted.emitters
    ET = typeof(first(emitters_sorted).x)  # Get precision from emitter fields
    connected_sorted = Vector{SMLMData.Emitter2DFit{ET}}(undef, length(emitters_sorted))
    for i in eachindex(emitters_sorted)
        e = emitters_sorted[i]
        connected_sorted[i] = SMLMData.Emitter2DFit{ET}(
            e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_xy, e.σ_photons, e.σ_bg,
            e.frame, e.dataset, connectID_sorted[i], e.id
        )
    end
    smld_connected_sorted = BasicSMLD(connected_sorted, smld.camera, smld.n_frames,
                                      smld.n_datasets, copy(smld.metadata))
    connected_caller = similar(connected_sorted)
    connected_caller[perm] = connected_sorted
    smld_connected = BasicSMLD(connected_caller, smld.camera, smld.n_frames,
                               smld.n_datasets, copy(smld.metadata))

    # Optional uncertainty calibration (between connection and combination)
    cal_result = nothing
    smld_to_combine = smld_connected_sorted
    if config.calibration !== nothing
        cal_result = analyze_calibration(smld_connected_sorted, config.calibration;
                                         max_sigma_dist = config.max_sigma_dist)
        if cal_result.calibration_applied
            smld_to_combine = apply_calibration(smld_connected_sorted, cal_result)
        end
        cal_result = _with_warning(cal_result, scale_warning)
    end

    # Combine the connected localizations into higher precision localizations.
    smld_combined = combinelocalizations(smld_to_combine;
        track_length=config.track_length)

    elapsed_s = time() - t_start

    # Build FrameConnectInfo
    n_tracks = length(unique(connectID_final))

    # Tracks dropped specifically by the length filter (cause-attributed count,
    # not n_tracks - n_combined, so it stays correct if combine ever drops
    # clusters for other reasons). connectID_final is compressed to 1:n_tracks.
    n_filtered = if config.track_length === nothing
        0
    else
        lo, hi = config.track_length
        count(n -> !(lo <= n <= hi), counts(connectID_final))
    end
    info = FrameConnectInfo{T}(
        smld_connected,
        length(smld.emitters),
        n_tracks,
        length(smld_combined.emitters),
        n_filtered,
        params.k_on,
        params.k_off,
        params.k_bleach,
        params.p_miss,
        params.initial_density,
        elapsed_s,
        :lap,
        n_preclusters,
        cal_result,
        gap_probabilities,
        uncertainty_scale
    )

    return (smld_combined, info)
end

# From this scale on frameconnect warns. Still emitters whose uncertainties are right gave at
# most 1.2 in simulations with 100 links or more. Clusters so crowded that a fit finds one
# localization for several molecules lit at once reach it: their links lead to neighbors.
const _SCALE_WARNING = 1.3

# The text of the warning, or "".
function _scale_warning(scale)
    scale >= _SCALE_WARNING || return ""
    times = scale >= _SCALE_MAX ? "at least 3" : string(round(scale, digits = 1))
    return "Linked localizations scatter $times times as far as their reported uncertainties " *
           "allow. The uncertainties are too small, the sample shakes, the molecules move, or " *
           "neighboring molecules are linked to each other. The links allow for scatter up to 3 " *
           "times, the uncertainties of the combined localizations only with a calibration. " *
           "Frame connection is for molecules that stay in place: it splits the path of a " *
           "moving molecule into tracks or averages it into one position"
end

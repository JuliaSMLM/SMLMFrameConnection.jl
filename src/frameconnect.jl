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
passes, and decide the links (`info.gap_probabilities`, `info.uncertainty_scale`). Rates of
blinking are not reported (see [`FrameConnectInfo`](@ref)).

Warns when linked localizations scatter 1.3 times or more what their uncertainties allow:
the uncertainties are too small, the sample shakes, the molecules move, or neighboring
molecules are linked to each other. No warning does not mean that the molecules stay in place.
The same message says when `max_sigma_dist` splits blinks and when a calibration that was asked
for was not applied. With a calibration it warns, at any scatter, when the applied fit can be off:
steps beyond `max_sigma_dist`, or a few very precise localizations that decide it. A calibration
that was not applied while linked localizations scatter less than 1.3 times is told only in
`info.calibration.warning`.

# Arguments
- `smld::BasicSMLD`: 2D localizations to connect, in any order. Positions must be
                     finite, σ_x and σ_y finite and > 0 with a positive-definite
                     covariance, frames 1-based and at most `n_frames` (when it is
                     set); otherwise an `ArgumentError` names the localization. Localizations
                     with an infinite σ_x or σ_y, as fitters mark a failed fit, are left out
                     with a warning that counts them. Localizations that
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
- `calibration::Union{CalibrationConfig,Nothing}=nothing`: Correct the reported uncertainties by
                   the scatter within the tracks before combining (see [`CalibrationConfig`](@ref))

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
    failed = findall(_failed_fit, smld.emitters)
    isempty(failed) || return _connect_without(smld, failed, config, t_start)
    _check_inputs(smld, "frameconnect")

    # Degrade gracefully on empty input: there is nothing to connect, so return
    # the (empty) input unchanged with a zeroed info. This short-circuits before
    # the downstream pipeline (precluster, linking, ...), which otherwise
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

    # Generate pre-clusters of localizations in `smld`.
    smld_preclustered = precluster(smld_sorted, config)
    n_preclusters = length(unique(e.track_id for e in smld_preclustered.emitters))

    # Get nframes
    nframes = smld.n_frames > 0 ? smld.n_frames : maximum(e.frame for e in smld.emitters)

    # Link the localizations into blinks.
    connectID_sorted, gap_probabilities, uncertainty_scale =
        linklocalizations(smld_preclustered, config, nframes)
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
    end

    # One message for the links and the calibration. A calibration that fell back beside
    # links that scatter as they should is told in its `warning` only.
    text = _scale_warning(uncertainty_scale, config.max_sigma_dist, cal_result)
    logged = [text]
    if cal_result !== nothing
        if !isempty(cal_result.warning) && (cal_result.calibration_applied || !isempty(text))
            push!(logged, "Calibration: " * cal_result.warning)
        end
        cal_result = _with_warning(cal_result, text)
    end
    filter!(!isempty, logged)
    isempty(logged) || @warn "frameconnect: $(join(logged, ". "))."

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
        elapsed_s,
        :lap,
        n_preclusters,
        cal_result,
        gap_probabilities,
        uncertainty_scale
    )

    return (smld_combined, info)
end

# Connect the localizations without the failed fits `failed`, which come back in `info.connected`
# at their places, in no track.
function _connect_without(smld, failed, config, t_start)
    combined, info = frameconnect(_without_failed_fits(smld, "frameconnect"), config)
    ET = typeof(first(smld.emitters).x)
    connected = Vector{SMLMData.Emitter2DFit{ET}}(undef, length(smld.emitters))
    connected[setdiff(eachindex(connected), failed)] = info.connected.emitters
    for i in failed
        e = smld.emitters[i]
        connected[i] = SMLMData.Emitter2DFit{ET}(
            e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_xy, e.σ_photons, e.σ_bg,
            e.frame, e.dataset, 0, e.id
        )
    end
    # All other fields as they are.
    values = Dict{Symbol,Any}(f => getfield(info, f) for f in fieldnames(FrameConnectInfo))
    values[:connected] = BasicSMLD(connected, smld.camera, smld.n_frames, smld.n_datasets,
                                   copy(smld.metadata))
    values[:n_input] = length(connected)
    values[:elapsed_s] = time() - t_start
    return combined, typeof(info)((values[f] for f in fieldnames(FrameConnectInfo))...)
end

# From this scale on frameconnect warns. Still emitters whose uncertainties are right gave at
# most 1.2 in simulations with 100 links or more. Clusters so crowded that a fit finds one
# localization for several molecules lit at once reach it: their links lead to neighbors.
const _SCALE_WARNING = 1.3

# The text of the warning, or "". `calibration` is its result, nothing when it is off.
function _scale_warning(scale, max_sigma_dist, calibration)
    scale >= _SCALE_WARNING || return ""
    most = scale >= _SCALE_MAX
    text = ["Linked localizations scatter $(most ? "at least 3" : round(scale, digits = 1)) times " *
            "as far as their reported uncertainties allow. The uncertainties are too small, the " *
            "sample shakes, the molecules move, or neighboring molecules are linked to each other",
            "The links allow for scatter up to 3 times" *
            (most ? "; beyond that, blinks can be split and a calibration can be off" : "")]
    if calibration === nothing
        push!(text, "The uncertainties of the combined localizations are corrected only with a " *
                    "calibration")
    elseif !calibration.calibration_applied
        push!(text, "The calibration was not applied, so the uncertainties of the combined " *
                    "localizations are not corrected")
    end
    push!(text, "Frame connection is for molecules that stay in place: it splits the path of a " *
                "moving molecule into tracks or averages it into one position")
    # Two equally precise localizations of one place are farther apart than the limit with
    # probability exp(-(limit / scale)²). The calibration may have said so already.
    said = calibration !== nothing && occursin("max_sigma_dist", calibration.warning)
    if exp(-(max_sigma_dist / scale)^2) >= _LIMIT_WARNING && !said
        push!(text, _limit_warning(max_sigma_dist, "blinks are split"))
    end
    return join(text, ". ")
end

# From this share of steps beyond the distance limit on the scale warning names the limit: at the
# default limit from a scale of 2.3. At 3 times, 4% of the blinks were split in simulations, and
# less than 0.5% with twice the limit.
const _LIMIT_WARNING = 0.01

_limit_warning(max_sigma_dist, effect) =
    "Some localizations farther apart than max_sigma_dist = $max_sigma_dist allows are not " *
    "linked, so $effect. If the molecules stay in place, connect again with a larger " *
    "max_sigma_dist, such as $(ceil(Int, 2 * max_sigma_dist))"

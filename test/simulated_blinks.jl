# Simulated blinking emitters, and what a linking did to their blinks.

using Random
using SMLMData
using SMLMFrameConnection
using SMLMSim
using Statistics

# Emitters at random positions, one per site, blinking at 1 frame per unit of time: on for
# `on` frames on average, back after `off` frames, `lit` of them on per μm² and frame. The
# precision is that of 500 photons per frame, about 6 nm, and is reported exactly.
function blinking(; lit, on, off, frames, pixels, seed = 1)
    Random.seed!(seed)
    params = StaticSMLMConfig(density = lit * (on + off) / on, σ_psf = 0.13,
                              minphotons = 50, ndatasets = 1, nframes = frames,
                              framerate = 1.0)
    smld, _ = simulate(params; pattern = Nmer2D(n = 1, d = 0.0),
                       molecule = GenericFluor(photons = 500.0, k_off = 1 / on, k_on = 1 / off),
                       camera = IdealCamera(1:pixels, 1:pixels, 0.1))
    return smld
end
# The same localizations with every length multiplied by `u`.
function inunit(smld, u)
    em = [Emitter2DFit{Float64}(u * e.x, u * e.y, e.photons, e.bg, u * e.σ_x, u * e.σ_y,
                                u^2 * e.σ_xy, 1.0, 1.0, e.frame, e.dataset, 0, 0)
          for e in smld.emitters]
    return BasicSMLD(em, smld.camera, smld.n_frames, smld.n_datasets, Dict{String,Any}())
end
# The same localizations with uncertainties reported `f` times too small.
toosmall(smld, f) = BasicSMLD([Emitter2DFit{Float64}(e.x, e.y, e.photons, e.bg, e.σ_x / f,
    e.σ_y / f, e.σ_xy / f^2, 1.0, 1.0, e.frame, e.dataset, e.track_id, 0) for e in smld.emitters],
    smld.camera, smld.n_frames, smld.n_datasets, Dict{String,Any}())
tracks(info) = [e.track_id for e in info.connected.emitters]
# Shares of blinks that were split over several tracks, and that share a track with
# another emitter. A blink is the localizations of one emitter at most `gap` frames apart.
function split_and_merged(smld, info; gap = 5)
    em = smld.emitters; track = tracks(info)
    order = sortperm(em; by = e -> (e.track_id, e.frame))
    blinks = Vector{Int}[]
    for (k, i) in enumerate(order)
        j = k == 1 ? 0 : order[k-1]
        same = j != 0 && em[j].track_id == em[i].track_id && em[i].frame <= em[j].frame + gap
        same ? push!(blinks[end], i) : push!(blinks, [i])
    end
    emitters = [Set{Int}() for _ in 1:info.n_tracks]
    for i in eachindex(em); push!(emitters[track[i]], em[i].track_id); end
    split = mean(length(unique(track[b])) > 1 for b in blinks)
    merged = mean(any(length(emitters[track[i]]) > 1 for i in b) for b in blinks)
    return split, merged
end

# Together, so that a few blinks do not decide.
function shares(smlds; gap = 5)
    results = [split_and_merged(s, frameconnect(s; max_frame_gap = gap)[2]; gap) for s in smlds]
    return mean(first, results), mean(last, results)
end

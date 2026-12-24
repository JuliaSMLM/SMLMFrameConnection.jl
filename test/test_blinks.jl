using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

using Random
using SMLMSim
using Statistics

# Whether localizations are linked as one blink or start a new one is decided by the cost of
# a link against the cost of a birth. Until 0.3.6 the birth cost carried the area of the
# localization error and the link cost did not, so the choice depended on the unit of length
# and favored links; and an emitter that blinked several times was read as a density thousands
# of times too high, which hid the first fault on such data.
@testset "Same blink or new blink" begin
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
    tracks(info) = [e.track_id for e in info.connected.emitters]
    # Shares of blinks that were split over several tracks, and that share a track with
    # another emitter. A blink is a run of consecutive frames of one emitter.
    function split_and_merged(smld, info)
        em = smld.emitters; track = tracks(info)
        order = sortperm(em; by = e -> (e.track_id, e.frame))
        blinks = Vector{Int}[]
        for (k, i) in enumerate(order)
            j = k == 1 ? 0 : order[k-1]
            same = j != 0 && em[j].track_id == em[i].track_id && em[i].frame == em[j].frame + 1
            same ? push!(blinks[end], i) : push!(blinks, [i])
        end
        emitters = [Set{Int}() for _ in 1:info.n_tracks]
        for i in eachindex(em); push!(emitters[track[i]], em[i].track_id); end
        split = mean(length(unique(track[b])) > 1 for b in blinks)
        merged = mean(any(length(emitters[track[i]]) > 1 for i in b) for b in blinks)
        return split, merged
    end

    dense = blinking(lit = 3.0, on = 5.0, off = 1000.0, frames = 500, pixels = 50)
    returning = blinking(lit = 0.3, on = 10.0, off = 100.0, frames = 1000, pixels = 50)

    @testset "links do not depend on the unit of length" begin
        for smld in (dense, returning)
            _, micrometers = frameconnect(inunit(smld, 1.0))
            _, nanometers = frameconnect(inunit(smld, 1000.0))
            @test tracks(micrometers) == tracks(nanometers)
            @test nanometers.initial_density ≈ micrometers.initial_density ./ 1000^2
        end
    end

    @testset "few blinks are split or merged" begin
        # Emitters that blink once, close to each other: 2.2% merged; 4.6% with the area in the
        # birth cost.
        _, info = frameconnect(dense)
        split, merged = split_and_merged(dense, info)
        @test split < 0.01
        @test merged < 0.035
        # Emitters that return about nine times: 0.8% split; 13% without the area in the birth
        # cost and with the density out to the second neighbor.
        _, info = frameconnect(returning)
        split, merged = split_and_merged(returning, info)
        @test split < 0.01
        @test merged < 0.025
    end

    @testset "the density of emitters that return" begin
        # Simulated: 0.3 lit emitters per μm², 10 of 110 frames on, so 3.3 emitters per μm². A
        # cluster counts at least itself in a radius of about 60 nm, which gives up to 100.
        # Out to the second neighbor the median was above 80,000.
        _, info = frameconnect(returning)
        @test median(info.initial_density) < 1000
    end
end

using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

using Random
using SMLMSim
using Statistics

# Whether two localizations are the same blink is decided by what the data show of gaps, scatter
# and new blinks. Until 0.3.6 fitted rates decided, with a factor of the localization error that
# made the choice depend on the unit of length and merged neighbors.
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

    dense = blinking(lit = 3.0, on = 5.0, off = 1000.0, frames = 500, pixels = 50)
    returning = blinking(lit = 0.3, on = 10.0, off = 100.0, frames = 1000, pixels = 50)

    # Localizations with an error of 10 nm (or `σ`) at the given frames and x, all at y = 0.
    row(frames, x; σ = fill(0.01, length(x)), n_frames) = make_test_smld(
        [make_emitter(x[i], 0.0, frames[i]; σ_pos = σ[i]) for i in eachindex(x)]; n_frames)

    @testset "links do not depend on the unit of length" begin
        # Five frames, too few for a fit of rates.
        short = blinking(lit = 4.0, on = 1.0, off = 1000.0, frames = 5, pixels = 60)
        # Nine localizations at one place, 10 errors from a pair: at exactly the distance
        # the density is counted over, which rounding puts inside in one unit only.
        edge = row([2; 3; 10:7:66], [0.185; 0.215; fill(0.3, 9)]; n_frames = 66)
        for smld in (dense, returning, short, edge)
            _, micrometers = frameconnect(inunit(smld, 1.0))
            _, nanometers = frameconnect(inunit(smld, 1000.0))
            @test tracks(micrometers) == tracks(nanometers)
            @test nanometers.initial_density ≈ micrometers.initial_density ./ 1000^2
        end
    end

    @testset "one failed fit does not decide the density of its group" begin
        # Three localizations in a row, the last of them with a reported error of 10 nm or
        # 1 μm; a mean of the errors put the density a factor of 1,000 apart.
        density(σ) = frameconnect(row([10, 11, 12, 30, 60], [0.0, 0.055, 0.055, 0.025, 0.025];
            σ = [0.01, 0.01, σ, 0.01, 0.01], n_frames = 100))[2].initial_density[1]
        @test 1 / 3 < density(1.0) / density(0.01) < 3
    end

    # Limits: 1.5 to 4 times the shares found. Version 0.3.5 is beyond one of them in every case.
    @testset "few blinks are split or merged: $name" for (name, smld, gap, maxsplit, maxmerged) in (
            ("close emitters that blink once", dense, 5, 0.02, 0.035),
            ("emitters that return", returning, 5, 0.02, 0.025),
            ("dark for 6 frames on average",
             blinking(lit = 0.1, on = 2.0, off = 6.0, frames = 600, pixels = 60), 5, 0.04, 0.01),
            ("dark for 20 frames, linked up to 20",
             blinking(lit = 0.3, on = 5.0, off = 20.0, frames = 500, pixels = 50), 20, 0.08, 0.07),
            ("20 frames", blinking(lit = 1.0, on = 5.0, off = 1000.0, frames = 20, pixels = 100), 5, 0.02, 0.03),
            ("uncertainties 2 times too small", toosmall(returning, 2), 5, 0.02, 0.025))
        _, info = frameconnect(smld; max_frame_gap = gap)
        split, merged = split_and_merged(smld, info; gap)
        @test split < maxsplit
        @test merged < maxmerged
    end

    @testset "what is measured on the links" begin
        # One emitter per site, on for 10 frames on average: the next localization comes in the
        # next frame with probability exp(-1/10), a little less for frames lit too briefly.
        _, info = frameconnect(returning)
        @test length(info.gap_probabilities) == 5
        @test 0.8 < info.gap_probabilities[1] < 0.92
        @test sum(info.gap_probabilities) < 1
        @test info.uncertainty_scale < 1.05
        _, info = @test_logs (:warn, r"scatter 2.0 times as far") match_mode = :any frameconnect(toosmall(returning, 2))
        @test 1.9 < info.uncertainty_scale < 2.1
        # No link is longer than max_frame_gap, also where other localizations bridge the gap.
        gaps = Int[]
        last_ = Dict{Int,Int}()
        for (t, f) in sort([(e.track_id, e.frame) for e in info.connected.emitters])
            haskey(last_, t) && push!(gaps, f - last_[t])
            last_[t] = f
        end
        @test extrema(gaps) == (1, 5)
    end
end

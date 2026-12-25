using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")
include("simulated_blinks.jl")

# Whether two localizations are the same blink is decided by what the data show of gaps, scatter
# and new blinks. Until 0.3.6 fitted rates decided, with a factor of the localization error that
# made the choice depend on the unit of length and merged neighbors.
@testset "Same blink or new blink" begin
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
        _, info = @test_logs (:warn, r"scatter (1.9|2.0|2.1) times as far") match_mode = :any frameconnect(toosmall(returning, 2))
        @test 1.9 < info.uncertainty_scale < 2.1
        # The shares are those of the tracks returned, also where links go back and forth
        # between passes (localizations 1 and 2 here), and 0 where nothing is linked.
        function shares_of_tracks(info, nframes, maxgap)
            frame = [e.frame for e in info.connected.emitters]
            track = tracks(info)
            next(i) = minimum((frame[j] - frame[i] for j in eachindex(frame)
                               if track[j] == track[i] && frame[j] > frame[i]); init = nframes)
            gap = next.(eachindex(frame))
            left = 1.0
            return map(1:maxgap) do g
                waiting = count(i -> gap[i] >= g && frame[i] + g <= nframes, eachindex(gap))
                share = left * count(==(g), gap) / waiting
                left -= share
                share
            end
        end
        backforth = row([1; 2; 8:6:92], [0.0; 0.0415; fill(0.055, 15)]; n_frames = 100)
        for smld in (backforth, row([1, 2, 3, 5], [0.0, 0.0, 0.01, 0.0]; n_frames = 100),
                     row([1], [0.0]; n_frames = 100))
            _, info = frameconnect(smld)
            @test info.gap_probabilities ≈ shares_of_tracks(info, 100, 5)
        end
        _, info = frameconnect(toosmall(returning, 2))
        # No link is longer than max_frame_gap, also where other localizations bridge the gap.
        gaps = Int[]
        last_ = Dict{Int,Int}()
        for (t, f) in sort([(e.track_id, e.frame) for e in info.connected.emitters])
            haskey(last_, t) && push!(gaps, f - last_[t])
            last_[t] = f
        end
        @test maximum(gaps) <= 5
    end

    @testset "short recordings with uncertainties 2 times too small" begin
        # About 40 links in each. 28% were split while the scale needed 100 links.
        split, merged = shares([toosmall(blinking(lit = 0.3, on = 5.0, off = 100.0, frames = 20,
                                                  pixels = 30, seed = s), 2) for s in 1:20])
        @test split < 0.03
        @test merged < 0.03
    end

    @testset "sparse emitters that return at once" begin
        # Their own returns were counted as other emitters nearby.
        split, merged = shares([blinking(lit = 0.1, on = 1.0, off = 2.0, frames = 300, pixels = 60,
                                         seed = s) for s in 1:4]; gap = 2)
        @test split < 0.004
        @test merged < 0.004
    end

    @testset "strong bleaching" begin
        # Every emitter blinks once, and nearly all in the first 100 of 1,000 frames. With one
        # rate of new blinks for the whole recording 28% were merged and the scale was 3.
        Random.seed!(1)
        params = StaticSMLMConfig(density = 100.0, σ_psf = 0.13, minphotons = 50, ndatasets = 1,
                                  nframes = 1000, framerate = 1.0)
        rates = [-20.0 0.0 20.0; 0.05 -0.05 0.0; 0.0 0.0 0.0]    # lit, dark, bleached
        smld, _ = simulate(params; pattern = Nmer2D(n = 1, d = 0.0), state1 = 2,
                           molecule = GenericFluor(1e4, rates), camera = IdealCamera(1:50, 1:50, 0.1))
        _, info = frameconnect(smld)
        _, merged = split_and_merged(smld, info)
        @test merged < 0.025
        @test info.uncertainty_scale < 1.2
    end

    @testset "a bead that shakes more than its uncertainty says" begin
        # Among molecules whose uncertainties are right.
        smld = blinking(lit = 0.3, on = 5.0, off = 200.0, frames = 500, pixels = 30)
        em = filter(e -> hypot(e.x - 1.5, e.y - 1.5) > 0.3, smld.emitters)
        for f in 1:500
            push!(em, Emitter2DFit{Float64}(1.5 + 0.0015 * randn(), 1.5 + 0.0015 * randn(), 7e4, 10.0,
                                            0.0005, 0.0005, 0.0, 260.0, 3.0, f, 1, -1, 0))
        end
        _, info = frameconnect(BasicSMLD(em, smld.camera, 500, 1, Dict{String,Any}()))
        @test length(unique(tracks(info)[end-499:end])) <= 3
        # Fits dropped by a filter: seen in 70% of the frames.
        seen = [1:length(em)-500; [i for i in length(em)-499:length(em) if rand() < 0.7]]
        _, info = frameconnect(BasicSMLD(em[seen], smld.camera, 500, 1, Dict{String,Any}()))
        track = tracks(info)[length(em)-499:end]
        @test maximum(count(==(k), track) for k in unique(track)) > 0.8 * length(track)
        # Imaged in every second frame: no two localizations in successive frames.
        _, info = frameconnect(BasicSMLD(em[end-499:2:end], smld.camera, 500, 1, Dict{String,Any}()))
        @test info.n_tracks <= 15
    end

    @testset "emitters that stay on do not set the scale of the others" begin
        # Uncertainties 2 times too small. Molecules lit for 50 frames got their own scale, their
        # many links then looked right, and 8% of all blinks were split, linked at a scale near 1.
        smld = toosmall(blinking(lit = 1.0, on = 50.0, off = 1000.0, frames = 1000, pixels = 40), 2)
        _, info = frameconnect(smld)
        split, merged = split_and_merged(smld, info)
        @test split < 0.01
        @test merged < 0.015
        @test 1.8 < info.uncertainty_scale < 2.2
        # Three beads with right uncertainties in a sparse recording: 7% of its blinks were split.
        smld = toosmall(blinking(lit = 0.1, on = 5.0, off = 500.0, frames = 2000, pixels = 40), 2)
        em = filter(e -> !(1.0 < e.x < 2.4 && 1.8 < e.y < 2.2), smld.emitters)
        n = length(em)
        for x in (1.2, 1.7, 2.2), f in 1:2000
            push!(em, Emitter2DFit{Float64}(x + 0.001 * randn(), 2.0 + 0.001 * randn(), 2e4, 10.0,
                                            0.001, 0.001, 0.0, 150.0, 3.0, f, 1, -round(Int, 10x), 0))
        end
        smld = BasicSMLD(em, smld.camera, 2000, 1, Dict{String,Any}())
        _, info = frameconnect(smld)
        track = tracks(info)
        @test length(unique(track[n+1:end])) == 3
        @test 1.8 < info.uncertainty_scale < 2.2
        @test split_and_merged(smld, info)[1] < 0.01
    end

    @testset "only emitters that stay on" begin
        # Their links are right with their own scale, and the user is told what it is. Counted as
        # one link each against 20 at a scale of 1, three beads gave 1.2 and no warning.
        Random.seed!(1)
        beads(f) = BasicSMLD([Emitter2DFit{Float64}(k + 0.002 * randn(), 2 + 0.002 * randn(), 2e4,
            10.0, 0.002 / f, 0.002 / f, 0.0, 150.0, 3.0, t, 1, k, 0) for k in 1:3 for t in 1:500],
            IdealCamera(1:50, 1:50, 0.1), 500, 1, Dict{String,Any}())
        _, info = @test_logs (:warn, r"scatter (1.9|2.0|2.1) times as far") match_mode = :any frameconnect(beads(2))
        @test info.n_tracks == 3
        _, info = @test_logs frameconnect(beads(1))      # no warning
        @test info.uncertainty_scale < 1.15
    end

    @testset "a failed fit does not join two places" begin
        # Its uncertainty of 1 μm fits to both places, which are 800 nm apart.
        em = [Emitter2DFit{Float64}(5.0 + x, 5.0, 1000.0, 10.0, σ, σ, 0.0, 30.0, 3.0, f, 1, 1, f)
              for (f, x, σ) in ((1, 0.0, 0.01), (2, 0.001, 0.01), (3, 0.4, 1.0), (4, 0.8, 0.01), (5, 0.801, 0.01))]
        _, info = frameconnect(BasicSMLD(em, IdealCamera(1:128, 1:128, 0.1), 100, 1, Dict{String,Any}()))
        track = tracks(info)
        @test track[1] == track[2] != track[4] == track[5]
        # 2% failed fits among blinking emitters: no track holds good localizations of two places.
        smld = blinking(lit = 1.0, on = 5.0, off = 200.0, frames = 500, pixels = 30)
        Random.seed!(2)
        failed = rand(length(smld.emitters)) .< 0.02
        em = map(smld.emitters, failed) do e, bad
            f = bad ? 10^(1.3 + rand()) : 1.0      # 20 to 200 times as uncertain, and as far off
            Emitter2DFit{Float64}(e.x + (bad ? f * e.σ_x * randn() : 0.0),
                                  e.y + (bad ? f * e.σ_y * randn() : 0.0), e.photons, e.bg,
                                  f * e.σ_x, f * e.σ_y, 0.0, 1.0, 1.0, e.frame, 1, e.track_id, 0)
        end
        _, info = frameconnect(BasicSMLD(em, smld.camera, 500, 1, Dict{String,Any}()))
        track = tracks(info)
        for (k, x) in ((k, [e.x for (e, t, bad) in zip(em, track, failed) if t == k && !bad])
                       for k in unique(track[failed]))
            isempty(x) || (@test maximum(x) - minimum(x) < 0.1)
        end
    end

    @testset "still molecules in crowded clusters give no warning" begin
        # 8 molecules on a ring of 60 nm that are on for less than a frame. Most of their blinks
        # merge, and links between neighbors raised the scale to 1.4.
        Random.seed!(1)
        params = StaticSMLMConfig(density = 1.0, σ_psf = 0.13, minphotons = 50, ndatasets = 1,
                                  nframes = 1000, framerate = 1.0)
        smld, _ = simulate(params; pattern = Nmer2D(n = 8, d = 0.06),
                           molecule = GenericFluor(photons = 500.0, k_off = 1 / 0.3, k_on = 1 / 20),
                           camera = IdealCamera(1:50, 1:50, 0.1))
        @test frameconnect(smld)[2].uncertainty_scale < SMLMFrameConnection._SCALE_WARNING
    end
end

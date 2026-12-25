using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")
include("simulated_blinks.jl")

# info.k_off and info.p_miss are measured on the finished tracks, from how often a localization has
# another one in its track one and two frames later. Up to version 0.3.5 both came from the
# pre-clusters, and 20% missed localizations read as 5 to 9%.
@testset "Rates from the tracks" begin
    rates(frames, tracks, nframes, gap = 5) =
        SMLMFrameConnection.blinkrates(frames, tracks, nframes, gap)

    @testset "counted by hand" begin
        # 50 tracks in frames 1 to 10 and 50 in the same without frame 5. All but the first
        # localization of each count, 9 and 8. Of these 8 and 6 have one in the next frame, 7 and
        # 5 one two frames later.
        frames = [repeat(1:10, 50); repeat([1:4; 6:10], 50)]
        tracks = [repeat(1:50; inner = 10); repeat(51:100; inner = 9)]
        n, n1, n2 = 50 .* (17, 14, 12)
        r = rates(frames, tracks, 100)
        @test r.k_off ≈ log(n1 / n2)
        @test r.p_miss ≈ 1 - n1^2 / (n * n2)
        # The scatter between the tracks, and one localization more or less.
        between = 50 * ((8 / n1 - 7 / n2)^2 + (6 / n1 - 5 / n2)^2) * 100 / 99
        @test r.k_off_sigma ≈ sqrt(between + 1 / n1^2)
        # The order of the localizations and the numbers of the tracks do not matter.
        turned = rates(reverse(frames), 101 .- reverse(tracks), 100)
        @test all(isapprox.(values(turned), values(r)))
        # Near the end of the recording nobody knows what follows: frames 9 and 10 do not count.
        r = rates(frames, tracks, 10)
        @test r.k_off == 0 && r.p_miss ≈ 1 - 12^2 / (13 * 12)
        # A localization three frames after the one before may be the first of a new blink.
        @test rates([1; 4:9], ones(Int, 7), 100) == rates(4:9, ones(Int, 6), 100)
        @test rates([1; 3:8], ones(Int, 7), 100) != rates(3:8, ones(Int, 6), 100)
    end

    @testset "little data does not read as certain" begin
        # One track of ten frames to the end of the recording: no end was seen, in 7 places.
        r = rates(1:10, ones(Int, 10), 10)
        @test r.k_off == 0 && r.p_miss == 0
        @test r.k_off_sigma ≈ 1 / 7 && r.p_miss_sigma ≈ 1 / 7
    end

    @testset "no answer" begin
        unknown(r) = all(isnan, values(r))
        @test unknown(rates(Int[], Int[], 10))
        @test unknown(rates([1, 5, 6], [1, 2, 2], 10))
        @test unknown(rates(repeat(1:4, 90), repeat(1:90; inner = 4), 100, 1))
        # Seen in every second frame: not missed at random.
        @test unknown(rates(repeat(1:2:21, 50), repeat(1:50; inner = 11), 100))
        # Mostly two frames later: 50 tracks in frames 1, 3, 5, …, one in frames 1 to 3.
        @test unknown(rates([repeat(1:2:21, 50); 1:3; 1:3], [repeat(1:50; inner = 11); 51; 51; 51; 52; 52; 52], 100))
        _, info = frameconnect(make_test_smld([make_emitter(5.0, 5.0, 1)]; n_frames = 1))
        @test isnan(info.k_off) && isnan(info.p_miss) && isnan(info.k_off_sigma) && isnan(info.p_miss_sigma)
        empty = BasicSMLD(Emitter2DFit{Float64}[], make_test_camera(), 0, 1, Dict{String,Any}())
        _, info = frameconnect(empty)
        @test isnan(info.k_off) && isnan(info.p_miss)
    end

    # Means over 6 recordings, a share of the localizations taken out at random: right within
    # 10%, and the reported errors within a factor of 3 of the spread.
    @testset "simulated blinks: $name" for (name, on, off, frames, gap, miss, expected) in (
            ("long, 20% missed, gap 2", 50.0, 5000.0, 4000, 2, e -> 0.2, 0.2),
            ("short dark times, gap 20", 5.0, 50.0, 2000, 20, e -> 0.0, 0.0),
            ("20% missed", 5.0, 2000.0, 2000, 5, e -> 0.2, 0.2),
            # The case that read 1.9 times too high while misses counted as the same for all.
            ("half of the emitters missed 40%", 20.0, 1000.0, 1500, 5,
             e -> isodd(e.track_id) ? 0.0 : 0.4, 0.14))
        results = map(1:6) do seed
            smld = blinking(; lit = 0.1, on, off, frames, pixels = 64, seed)
            Random.seed!(100 + seed)
            kept = filter(e -> rand() >= miss(e), smld.emitters)
            frameconnect(BasicSMLD(kept, smld.camera, frames, 1, Dict{String,Any}()); max_frame_gap = gap)[2]
        end
        # Four standard errors of the mean of 6, and 6% for emitters dark for a single frame.
        error = mean(r.k_off_sigma for r in results)
        @test mean(r.k_off for r in results) ≈ 1 / on atol = 4 * error / sqrt(6) + 0.06 / on
        @test 1 / 3 < std([r.k_off for r in results]) / error < 3
        @test mean(r.p_miss for r in results) ≈ expected atol = 0.03
    end
end

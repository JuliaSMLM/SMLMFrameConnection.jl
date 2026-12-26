using Test, SMLMFrameConnection, SMLMData
include("../simulated_blinks.jl")

# Blinks split over several tracks and blinks that share a track with another emitter, in
# percent, over samples and recordings of many kinds, 4 to 12 simulated recordings of each
# (about half a minute). Limits: about 1.5 times the shares found, 0.3 at least.
@testset "few blinks are split or merged" begin
    recordings(seeds; kw...) = [blinking(; kw..., seed) for seed in 1:seeds]
    cases = [
        # name, recordings, max_frame_gap, split and merged at most
        ("sparse, 1 frame on, 2 off, gap 2", recordings(12; lit = 0.1, on = 1.0, off = 2.0, frames = 300, pixels = 60), 2, 0.3, 0.3),
        ("sparse, 1 frame on, 2 off", recordings(12; lit = 0.1, on = 1.0, off = 2.0, frames = 300, pixels = 60), 5, 0.4, 0.3),
        ("sparse, 1 frame on, 5 off, gap 1", recordings(12; lit = 0.1, on = 1.0, off = 5.0, frames = 300, pixels = 60), 1, 0.3, 0.3),
        ("2 frames on, 6 off", recordings(4; lit = 0.1, on = 2.0, off = 6.0, frames = 600, pixels = 90), 5, 0.6, 0.3),
        ("5 frames on, 20 off, gap 20", recordings(4; lit = 0.3, on = 5.0, off = 20.0, frames = 1000, pixels = 50), 20, 2.0, 2.5),
        ("5 frames on, 100 off", recordings(4; lit = 1.0, on = 5.0, off = 100.0, frames = 1000, pixels = 40), 5, 0.8, 2.2),
        ("dense, 2 frames on", recordings(4; lit = 3.0, on = 2.0, off = 1000.0, frames = 1000, pixels = 25), 5, 1.8, 4.6),
        ("very dense", recordings(4; lit = 10.0, on = 5.0, off = 1000.0, frames = 200, pixels = 30), 5, 2.8, 8.0),
        ("30 frames on", recordings(4; lit = 1.0, on = 30.0, off = 1000.0, frames = 1000, pixels = 40), 5, 0.8, 1.6),
        ("20 frames", recordings(8; lit = 1.0, on = 5.0, off = 1000.0, frames = 20, pixels = 100), 5, 0.6, 1.8),
        ("5 frames", recordings(8; lit = 1.0, on = 5.0, off = 1000.0, frames = 5, pixels = 100), 5, 0.4, 0.6),
        ("uncertainties 1.4 times too small", toosmall.(recordings(4; lit = 0.3, on = 10.0, off = 100.0, frames = 1000, pixels = 50), 1.4), 5, 0.5, 0.8),
        ("uncertainties 2 times too small", toosmall.(recordings(4; lit = 1.0, on = 5.0, off = 1000.0, frames = 1000, pixels = 40), 2), 5, 0.8, 1.6),
        ("uncertainties 1.4 times too large", toosmall.(recordings(4; lit = 1.0, on = 5.0, off = 1000.0, frames = 1000, pixels = 40), 1 / 1.4), 5, 0.6, 2.2),
    ]
    @testset "$name" for (name, smlds, gap, maxsplit, maxmerged) in cases
        split, merged = 100 .* shares(smlds; gap)
        @test split < maxsplit
        @test merged < maxmerged
    end
end

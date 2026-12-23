using Test, SMLMFrameConnection, SMLMData, SMLMSim, Random
include("test_helpers.jl")

@testset "No track bridges more than max_frame_gap frames" begin
    longest(info) = begin
        frames = Dict{Int,Vector{Int}}()
        for e in info.connected.emitters
            push!(get!(frames, e.track_id, Int[]), e.frame)
        end
        maximum(maximum(diff(sort(v)); init = 0) for v in values(frames))
    end
    # SMLMSim emitters with 30% of the detections removed.
    Random.seed!(1)
    params = StaticSMLMConfig(density = 20.0, σ_psf = 0.13, minphotons = 50, ndatasets = 1,
                              nframes = 300, framerate = 50.0)
    smld, _ = simulate(params; pattern = Nmer2D(n = 1, d = 0.0),
                       molecule = GenericFluor(photons = 3000.0, k_off = 3.0, k_on = 0.5),
                       camera = IdealCamera(1:32, 1:32, 0.1))
    em = [e for e in smld.emitters if rand() > 0.3]
    missed = BasicSMLD(em, smld.camera, smld.n_frames, 1)
    for gap in (2, 3)
        _, info = frameconnect(missed; max_frame_gap = gap)
        @test longest(info) == gap
    end

    # The cost matrix: links across the gap are allowed, links beyond it are not.
    FC = SMLMFrameConnection
    cluster = FC.organizeclusters(make_test_smld(
        [make_emitter(5.0, 5.0, f; track_id = 1) for f in (1, 4, 7)]; n_frames = 10))
    p = FC.ParamStruct([1.0], 2, 0.01, 0.1, 0.001, 0.3, 5.0, 3, 2)
    C = FC.create_costmatrix(cluster, p, 1, 10, fill(0.1, 10))
    @test isfinite(C[1, 2]) && isfinite(C[2, 3])
    @test C[1, 3] == Inf32
end

@testset "Tracks that already respect max_frame_gap do not change" begin
    # The best assignment has no link over the gap, but frames 2 and 5 share the
    # precluster: forbidding that pair must leave the other links as they were.
    em = [make_emitter(x, 5.0, f) for (x, f) in ((5.0, 1), (5.1, 2), (5.01, 3), (5.19, 5))]
    _, info = frameconnect(make_test_smld(em; n_frames = 5); max_frame_gap = 2)
    @test [e.track_id for e in info.connected.emitters] == [1, 1, 1, 2]
end

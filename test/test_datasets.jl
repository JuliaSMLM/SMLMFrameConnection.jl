using Test, SMLMFrameConnection, SMLMData, SMLMSim, Random, Statistics
include("test_helpers.jl")

# Localizations of the same emitters imaged in several datasets (frames restart at 1 in
# each). Linking never crosses datasets, so nothing in one dataset adds emitters to another.
@testset "Datasets are kept apart in the density estimate" begin
    Random.seed!(3)
    params = StaticSMLMConfig(density = 2.0, σ_psf = 0.13, minphotons = 50, ndatasets = 8,
                              nframes = 300, framerate = 50.0)
    smld, _ = simulate(params; pattern = Nmer2D(n = 1, d = 0.0),
                       molecule = GenericFluor(photons = 3000.0, k_off = 3.0, k_on = 0.3),
                       camera = IdealCamera(1:40, 1:40, 0.1))
    ideal, _ = defineidealFC(smld)
    n_ideal = length(unique(e.track_id for e in ideal.emitters))
    _, info = frameconnect(smld)

    # One call per dataset: the density each dataset has on its own.
    separate = Float64[]
    n_separate = 0
    for d in 1:8
        em = filter(e -> e.dataset == d, smld.emitters)
        _, i = frameconnect(BasicSMLD(em, smld.camera, smld.n_frames, 8))
        append!(separate, i.initial_density)
        n_separate += i.n_tracks
    end
    # Mixing the datasets counted each emitter once per dataset, a few nm apart: a
    # density hundreds of times too high.
    @test median(info.initial_density) < 5 * median(separate)
    # ... which made new tracks cheap and split blinks.
    @test abs(info.n_tracks - n_separate) <= 2
    @test abs(info.n_tracks - n_ideal) <= 0.01 * n_ideal

    # The estimate itself: the same clusters give the same densities with or without a
    # second dataset at the same positions.
    FC = SMLMFrameConnection
    p = FC.ParamStruct()
    p.k_on, p.k_off, p.k_bleach, p.p_miss = 0.01, 0.1, 0.001, 0.0
    pos = [(5.0, 5.0), (6.0, 5.2), (5.4, 7.0), (8.0, 8.0)]
    one = [make_emitter(x, y, f; dataset = 1) for (x, y) in pos for f in 1:2]
    two = [make_emitter(x + 0.003, y, f; dataset = 2) for (x, y) in pos for f in 1:2]
    function densities(em, nd)
        s = FC.precluster(make_test_smld(em; n_frames = 100, n_datasets = nd), p)
        return FC.estimatedensities(s, FC.organizeclusters(s), p)
    end
    @test densities(vcat(one, two), 2)[1:4] ≈ densities(one, 1)
end

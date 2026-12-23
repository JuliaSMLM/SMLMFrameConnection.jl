using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

# Linking never crosses datasets, so the same emitters imaged again in a second dataset
# (here 3 nm away) are not additional emitters.
@testset "A second dataset does not change the density of the first" begin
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

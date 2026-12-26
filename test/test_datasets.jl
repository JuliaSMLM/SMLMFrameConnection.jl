using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

# Linking never crosses datasets, so the same emitters imaged again in a second dataset
# (here 3 nm away) do not make new blinks in the first one more likely.
@testset "A second dataset does not change the blink rate of the first" begin
    FC = SMLMFrameConnection
    pos = [(5.0, 5.0), (6.0, 5.2), (5.4, 7.0), (8.0, 8.0)]
    one = [make_emitter(x, y, f; dataset = 1) for (x, y) in pos for f in 1:2]
    two = [make_emitter(x + 0.003, y, f; dataset = 2) for (x, y) in pos for f in 1:2]
    function rates(em, nd)
        s = FC.precluster(make_test_smld(em; n_frames = 100, n_datasets = nd))
        return FC._log_blink_rate(FC._LinkInput(s, 100), [e.track_id for e in s.emitters], 1.0, 2)
    end
    @test rates(vcat(one, two), 2)[1:8] ≈ rates(one, 1)
end

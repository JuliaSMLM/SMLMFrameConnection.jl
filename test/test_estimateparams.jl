using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

using Random
using SMLMSim

# The rate fit is a bounded simplex search. Optim can end it at a corner of the starting
# simplex and report success: when a corner lies outside the bounds, and, with Optim 1,
# when a corner looks better than it is. Run these with Optim 1 and 2; CI resolves Optim 2.
@testset "Rate fit" begin
    @testset "the starting simplex stays inside the bounds" begin
        corners(x, upper) = SMLMFrameConnection.Optim.simplexer(
            SMLMFrameConnection._BoxSimplexer(upper), x)
        # Room for Optim's own corners at 1.5x + 0.025: they are used as they are.
        @test corners([100.0, 0.001], [400.0, 2.0]) ≈
              [[100.0, 0.001], [150.025, 0.001], [100.0, 0.0265]]
        # No room along the first parameter, along the second, and along both.
        @test corners([300.0, 0.001], [400.0, 2.0]) ≈
              [[300.0, 0.001], [350.0, 0.001], [300.0, 0.0265]]
        @test corners([100.0, 0.001], [400.0, 0.02]) ≈
              [[100.0, 0.001], [150.025, 0.001], [100.0, 0.0105]]
        for x in ([399.9, 0.0199], [1.5, 0.01], [400 - 1e-9, 0.02 - 1e-14])
            upper = [400.0, 0.02]
            @test all(c -> all(0 .< c .< upper), corners(x, upper))
        end
    end

    @testset "the rates are fitted when every molecule starts bright and then bleaches" begin
        # The fit never took a step here: k_on came back as its starting guess, one over
        # the number of frames (0.001), and the density three times too high. The simulated
        # rate is 0.2 per second at 50 frames per second, 0.004 per frame. Over 60 seeds
        # the fit gives 0.0050 to 0.0079, median 0.0061, standard deviation 0.0006.
        Random.seed!(1)
        params = StaticSMLMConfig(density = 1.0, σ_psf = 0.13, minphotons = 50,
                                  ndatasets = 1, nframes = 1000, framerate = 50.0)
        # States: on, off, bleached (rates per second).
        molecule = GenericFluor(3e4, [-5.0 4.0 1.0; 0.2 -0.2 0.0; 0.0 0.0 0.0])
        smld, _ = simulate(params; molecule = molecule, state1 = 1,
                           camera = IdealCamera(64, 64, 0.1))
        _, info = frameconnect(smld)
        @test 0.003 < info.k_on < 0.010
    end

    @testset "a starting corner that only looks best does not end the fit" begin
        # Four molecules in five frames. With Optim 1 the fit returned a corner of its
        # starting simplex, k_on 0.325, at 22 times the cost of the fit with Optim 2,
        # which ends at the upper bound: nine localizations over five frames, 1.8.
        em = [make_emitter(5.0 * m, 5.0, f)
              for (m, frames) in enumerate((1:3, 2:2, 3:5, 4:5)) for f in frames]
        _, info = frameconnect(make_test_smld(em; n_frames = 5))
        @test info.n_tracks == 4
        @test info.k_on ≈ 1.8 rtol = 1e-3
    end
end

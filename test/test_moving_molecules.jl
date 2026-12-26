using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

using Random
using SMLMSim
using Statistics

# Frame connection is for molecules that stay in place. Before 0.4.0 molecules that move
# came out as thousands of one-frame tracks, without a warning. Linked localizations of such
# molecules scatter farther than their uncertainties allow.
@testset "Warning for molecules that move" begin
    # 40 molecules, each seen in every one of `nframes` frames at 50 frames per second, that
    # diffuse with D (μm²/s). SMLMSim's apply_noise gives a precision of 4 to 10 nm, which is
    # reported exactly, so the right scale is k = 1.
    function diffusing(D; nframes = 100)
        Random.seed!(1)
        cam = IdealCamera(1:128, 1:128, 0.1)
        params = DiffusionSMLMConfig(density = 0.25, box_size = 12.8, diff_monomer = D,
            diff_dimer = D, diff_dimer_rot = 0.0, k_off = 1000.0, r_react = 0.002,
            d_dimer = 0.003, dt = 0.02, t_max = nframes / 50, boundary = "reflecting",
            camera_framerate = 50.0, camera_exposure = 0.02)
        paths, _ = simulate(params; γ = 5e4, camera = cam, override_count = 40)
        em = [Emitter2DFit{Float64}(e.x, e.y, (0.13 / (0.004 + 0.006 * rand()))^2, 10.0,
                                    0.0, 0.0, 0.0, 1.0, 1.0, e.frame, 1, 0, 0)
              for e in paths.emitters]
        return SMLMSim.apply_noise(BasicSMLD(em, cam, nframes, 1, Dict{String,Any}()), 0.13)
    end
    # Immobile molecules in SMLMSim's default clusters of eight, on for `on` frames on
    # average, so most tracks hold one localization. The reported precision is the true one
    # divided by k.
    function blinking(k; on = 0.5, k_on = 0.05, photons = 3e4, pixels = 128)
        Random.seed!(1)
        params = StaticSMLMConfig(density = 2.0, σ_psf = 0.13, minphotons = 50,
                                  ndatasets = 1, nframes = 1000, framerate = 50.0)
        smld, _ = simulate(params; camera = IdealCamera(1:pixels, 1:pixels, 0.1),
            molecule = GenericFluor(photons = photons, k_off = 50 / on, k_on = k_on))
        em = [Emitter2DFit{Float64}(e.x, e.y, e.photons, e.bg, e.σ_x / k, e.σ_y / k, 0.0,
                                    1.0, 1.0, e.frame, 1, 0, 0) for e in smld.emitters]
        return BasicSMLD(em, smld.camera, 1000, 1, Dict{String,Any}())
    end
    single(info) = mean(==(1), [count(==(t), [e.track_id for e in info.connected.emitters])
                                for t in 1:info.n_tracks])
    config = FrameConnectConfig(calibration = CalibrationConfig())
    still(smld, config...) = @test_logs min_level = Base.CoreLogging.Warn frameconnect(smld, config...)[2]

    @testset "diffusing molecules, D = $D μm²/s" for D in (0.005, 0.15)
        # The slow ones stay in one track each, the fast ones come out as many tracks.
        smld = diffusing(D)
        _, info = @test_logs (:warn, r"the molecules move") match_mode = :any frameconnect(smld)
        @test info.uncertainty_scale > 1.5
        @test D < 0.01 ? info.n_tracks < 60 : info.n_tracks > 1000     # 40 molecules
        # Also in the calibration's own warning, which other programs print.
        _, info = @test_logs (:warn,) match_mode = :any frameconnect(smld, config)
        @test occursin("the molecules move", info.calibration.warning)
    end

    # No warning is logged in any of these.
    @testset "the same molecules held still" begin
        info = still(diffusing(0.0), config)
        @test info.n_tracks == 40
        @test info.uncertainty_scale < 1.05
        @test info.calibration.warning == ""
    end
    @testset "immobile molecules with one-frame blinks" begin
        info = still(blinking(1.0), config)
        @test single(info) > 0.5
        @test info.uncertainty_scale < 1.05
        @test info.calibration.calibration_applied
        @test abs(info.calibration.k_scale - 1) < 0.1
    end
    @testset "clusters with blinks much shorter than a frame" begin
        # Links between neighbors of a cluster gave a calibration of k near 1.3 although the
        # reported precision is right.
        info = still(blinking(1.0; on = 0.05, k_on = 2.0, photons = 6e5, pixels = 64), config)
        @test info.uncertainty_scale < 1.05
        @test info.calibration.calibration_applied
        @test abs(info.calibration.k_scale - 1) < 0.05
    end
end

using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

using Random
using SMLMSim
using Statistics

# Frame connection is for molecules that stay in place. Before 0.3.6 molecules that move
# came out as thousands of one-frame tracks and a calibration with k of about 2.5, both
# without a warning.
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

    @testset "diffusing molecules" begin
        smld = diffusing(0.15)
        _, info = @test_logs (:warn, r"molecules may be moving") match_mode = :any begin
            frameconnect(smld, config)
        end
        @test info.n_tracks > 1000          # for 40 molecules
        @test single(info) > 0.5
        @test info.calibration.calibration_applied
        @test info.calibration.k_scale > 1.55
        @test occursin("molecules may be moving", info.calibration.warning)
    end

    @testset "diffusing molecules, linked over longer distances" begin
        # Fewer and longer tracks, but the steps are still larger than the uncertainties: k
        # is above 3, where the number of one-frame tracks does not matter.
        wide = FrameConnectConfig(max_sigma_dist = 30.0, calibration = CalibrationConfig())
        _, info = @test_logs (:warn, r"molecules may be moving") match_mode = :any begin
            frameconnect(diffusing(0.3; nframes = 60), wide)
        end
        @test info.calibration.k_scale > 3
        @test occursin("molecules may be moving", info.calibration.warning)
    end

    # No warning is logged in any of these.
    @testset "the same molecules held still" begin
        smld = diffusing(0.0)
        _, info = @test_logs min_level = Base.CoreLogging.Warn frameconnect(smld, config)
        @test info.n_tracks == 40
        @test !occursin("moving", info.calibration.warning)
    end
    @testset "immobile molecules with one-frame blinks, reported precision true / $k" for k in (1.0, 1.4)
        smld = blinking(k)
        _, info = @test_logs min_level = Base.CoreLogging.Warn frameconnect(smld, config)
        @test single(info) > 0.5
        @test info.calibration.calibration_applied
        @test abs(info.calibration.k_scale - k) < 0.2
        @test !occursin("moving", info.calibration.warning)
    end

    @testset "clusters with blinks much shorter than a frame" begin
        # Many links join two neighbors of a cluster, and k comes out near 1.3 although the
        # reported precision is right.
        smld = blinking(1.0; on = 0.05, k_on = 2.0, photons = 6e5, pixels = 64)
        _, info = @test_logs min_level = Base.CoreLogging.Warn frameconnect(smld, config)
        @test single(info) > 0.5
        @test 1.1 < info.calibration.k_scale < 1.4
        @test !occursin("moving", info.calibration.warning)
    end

    @testset "the limits" begin
        f = SMLMFrameConnection._moving_warning
        @test occursin("scales the reported uncertainties by 2.5, and 67% of the tracks",
                       f(2.5, [1, 1, 3]))
        @test f(2.5, [1, 1, 3, 3]) == ""    # half, not more
        @test f(1.5, [1, 1, 3]) == ""
        @test f(1.55, [1, 1, 3]) != ""
        @test f(2.9, [1, 3, 3]) == ""
        @test f(3.0, [1, 3, 3]) != ""
    end
end

# What frameconnect says when linked localizations scatter more than their uncertainties allow. It
# is one message, written after the calibration, so that it can say what became of it.

using Test
using SMLMFrameConnection
using SMLMData
include("test_helpers.jl")
include("simulated_blinks.jl")

@testset "One warning for links and calibration" begin
    # The sample shakes: one displacement per frame for all, `s` μm per axis. With a bead of
    # precision `bead` that is seen in every frame, if it is not 0.
    function shaking(smld, s; bead = 0.0)
        Random.seed!(7)
        em = filter(e -> bead == 0 || hypot(e.x - 1, e.y - 1) > 0.3, smld.emitters)
        bead > 0 && append!(em, [Emitter2DFit{Float64}(1 + bead * randn(), 1 + bead * randn(), 2e4,
            10.0, bead, bead, 0.0, 150.0, 3.0, f, 1, -1, 0) for f in 1:smld.n_frames])
        step = s .* randn(2, smld.n_frames)
        return BasicSMLD([Emitter2DFit{Float64}(e.x + step[1, e.frame], e.y + step[2, e.frame], e.photons,
            e.bg, e.σ_x, e.σ_y, e.σ_xy, 1.0, 1.0, e.frame, 1, e.track_id, 0) for e in em],
            smld.camera, smld.n_frames, 1, Dict{String,Any}())
    end
    # The one message logged, and the info.
    function message(smld; kw...)
        logs, (_, info) = Test.collect_test_logs(min_level = Base.CoreLogging.Warn) do
            frameconnect(smld; kw...)
        end
        @test length(logs) == 1
        return logs[1].message, info
    end
    on(; kw...) = (; calibration = CalibrationConfig(), kw...)
    short = blinking(lit = 0.3, on = 5.0, off = 1000.0, frames = 1000, pixels = 60)
    long = blinking(lit = 1.0, on = 50.0, off = 1000.0, frames = 500, pixels = 40)

    @testset "says whether the uncertainties of the output are corrected" begin
        text, info = message(toosmall(short, 2))
        @test occursin("corrected only with a calibration", text)
        text, info = message(toosmall(short, 2); on()...)
        @test info.calibration.calibration_applied
        @test !occursin("corrected", text)
        @test !occursin("max_sigma_dist", text)
        # Asked for and fallen back: 15 nm of shaking hide the reported precisions.
        text, info = message(shaking(long, 0.015); on()...)
        @test !info.calibration.calibration_applied
        @test occursin("The calibration was not applied, so the uncertainties", text)
        @test occursin("Calibration: Motion and CRLB scale not separable", text)
        @test startswith(info.calibration.warning, "Motion and CRLB scale not separable")
        @test occursin("not applied", info.calibration.warning)
    end

    @testset "says when the distance limit splits blinks" begin
        smld = toosmall(long, 4)
        text, info = message(smld)
        @test occursin("so blinks are split. If the molecules stay in place", text)
        @test occursin("such as 10", text)
        @test split_and_merged(smld, info)[1] > 0.1
        text, info = message(smld; max_sigma_dist = 10.0)
        @test !occursin("max_sigma_dist", text)
        @test !occursin("blinks are split", text)
        @test split_and_merged(smld, info)[1] < 0.01
    end

    @testset "a bead that decides the calibration" begin
        # Its pairs are few and weigh most: k was 1.7 for 1 and nothing said why.
        text, info = message(shaking(short, 0.01; bead = 0.001); on()...)
        @test info.calibration.k_scale > 1.3
        @test occursin("max_sigma_dist = 5.0 allows are not linked, so k_scale", text)
        text, info = message(shaking(short, 0.01; bead = 0.001); on(max_sigma_dist = 20.0)...)
        @test info.calibration.k_scale < 1.1
        @test !occursin("can be off", text)
        text, info = message(shaking(short, 0.01); on()...)
        @test !occursin("can be off", text)
        # A bead so precise that its few linked steps fit a line without motion: the distance limit
        # can look harmless, and the localizations of the blinks lie off the line.
        for limit in (5.0, 10.0)
            text, info = message(shaking(short, 0.0075; bead = limit == 5 ? 0.0005 : 0.0003); on(max_sigma_dist = limit)...)
            @test info.calibration.k_scale > 1.3
            @test occursin(r"without the most precise localizations the fitted scale is \S+, not.*remove them before", text)
        end
        # Long blinks of one precision: the line goes through them and the bead, so no bin is off it.
        text, info = message(shaking(long, 0.0075; bead = 0.0003); on(max_sigma_dist = 10.0)...)
        @test info.calibration.k_scale > 1.3
        @test occursin("without the most precise localizations", text)
    end

    @testset "uncertainties right to a few percent, as from real fits" begin
        # Fits report variances that are up to 10% off, more at the ends of their range. The scale is
        # right all the same, so nothing is said.
        Random.seed!(5)
        em = Emitter2DFit{Float64}[]
        for t in 1:8000
            x, y, σ = 6 * rand(), 6 * rand(), 0.006 * exp(1.0 * rand())
            r = σ / sqrt(1 + 0.24 * (2 * log(σ / 0.006) - 1)^2 - 0.08)   # reported
            append!(em, [Emitter2DFit{Float64}(x + σ * randn(), y + σ * randn(), 500.0, 10.0, r, r, 0.0,
                                               1.0, 1.0, f, 1, t, 0) for f in 1:5])
        end
        smld = BasicSMLD(em, short.camera, 5, 1, Dict{String,Any}())
        result = SMLMFrameConnection.analyze_calibration(smld, CalibrationConfig(clamp_k_to_one = false))
        bins = result.bin_observed ./ (result.A .+ result.B .* result.bin_centers) .- 1
        @test 0.06 < sqrt(sum(abs2, bins) / length(bins)) < 0.09      # the case under test
        @test 0.9 < result.k_scale < 1.1
        @test isempty(result.warning)
    end

    @testset "datasets whose uncertainties are wrong by different factors" begin
        # No bead and no shaking; the second dataset reports its uncertainties 2 times too small.
        second = toosmall(blinking(lit = 0.3, on = 5.0, off = 1000.0, frames = 1000, pixels = 60, seed = 2), 2)
        both = [Emitter2DFit{Float64}(e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_xy, 1.0, 1.0,
                                      e.frame, d, e.track_id, 0)
                for (d, smld) in ((1, short), (2, second)) for e in smld.emitters]
        text, info = message(BasicSMLD(both, short.camera, short.n_frames, 2, Dict{String,Any}()); on()...)
        @test info.calibration.sigma_motion_nm > 3
        @test occursin(r"bins \d+% off the line.*datasets.*separate calls", text)
    end

    @testset "every recording with too many competing localizations is named, once" begin
        # One place lit in 2,100 frames: with two gaps allowed all of them compete.
        Random.seed!(3)
        place = BasicSMLD([Emitter2DFit{Float64}(2 + 0.01 * randn(), 2 + 0.01 * randn(), 500.0, 10.0,
            0.01, 0.01, 0.0, 1.0, 1.0, f, 1, 0, 0) for f in 1:2100], short.camera, 2100, 1, Dict{String,Any}())
        # One logger for both calls: a limit per session silenced the second recording.
        logger = Test.TestLogger(min_level = Base.CoreLogging.Warn, respect_maxlog = true)
        Base.CoreLogging.with_logger(logger) do
            frameconnect(place; max_frame_gap = 2)
            frameconnect(place; max_frame_gap = 2)
        end
        @test count(l -> occursin("compete for links", l.message), logger.logs) == 2
    end
end

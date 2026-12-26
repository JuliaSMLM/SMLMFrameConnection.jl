using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

using Random
using SMLMSim
using Statistics

@testset "Calibration" begin
    # Tracks of `nframes` consecutive localizations at fixed positions; photon counts
    # vary across tracks so the CRLB spans a range. Noise comes from SMLMSim's
    # apply_noise: the CRLB part with σ_psf (σ = σ_psf/√N), then, if σ_motion > 0, a
    # motion jitter of σ_motion per localization (drawn with photons = 1 so the draw
    # has exactly that σ). The σ_x, σ_y written to the data are the true CRLB divided
    # by k, so the data's CRLB is k times too small. With ρ ≠ 0 the data are read in a
    # sheared coordinate frame, x' = x, y' = ρx + √(1-ρ²)y, applied to SMLMSim's
    # localizations before the motion jitter: the CRLB covariance then has correlation
    # ρ (σ_x' = σ_y' = σ, σ_xy' = ρσ²) and the motion stays isotropic.
    function calibration_fixture(; k, σ_motion, ntracks = 2000, nframes = 6, seed = 1,
                                 photons = (20.0, 400.0), ρ = 0.0)
        Random.seed!(seed)
        cam = make_test_camera()
        model = Emitter2DFit{Float64}[]
        for t in 1:ntracks
            x, y = 2.0 + 46.0 * rand(), 2.0 + 46.0 * rand()
            # Default: CRLB 29 nm down to 6.5 nm at σ_psf 0.13.
            N = photons[1] + (photons[2] - photons[1]) * rand()
            for f in 1:nframes
                push!(model, Emitter2DFit{Float64}(x, y, N, 10.0, 0.0, 0.0, 0.0, 1.0, 1.0,
                                                   f, 1, t, 0))
            end
        end
        smld = SMLMSim.apply_noise(BasicSMLD(model, cam, nframes, 1, Dict{String,Any}()), 0.13)
        c = sqrt(1 - ρ^2)
        em = [Emitter2DFit{Float64}(e.x, ρ * e.x + c * e.y, e.photons, e.bg, e.σ_x, e.σ_y,
                                    ρ * e.σ_x * e.σ_y, 1.0, 1.0, e.frame, e.dataset,
                                    e.track_id, e.id) for e in smld.emitters]
        if σ_motion > 0
            unit = [Emitter2DFit{Float64}(e.x, e.y, 1.0, e.bg, e.σ_x, e.σ_y, 0.0, 1.0, 1.0,
                                          e.frame, e.dataset, e.track_id, e.id) for e in em]
            jittered = SMLMSim.apply_noise(BasicSMLD(unit, cam, nframes, 1, Dict{String,Any}()),
                                           σ_motion).emitters
        else
            jittered = em
        end
        out = [Emitter2DFit{Float64}(j.x, j.y, e.photons, e.bg, e.σ_x / k, e.σ_y / k,
                                     e.σ_xy / k^2, 1.0, 1.0, e.frame, e.dataset, e.track_id, e.id)
               for (e, j) in zip(em, jittered)]
        return BasicSMLD(out, cam, nframes, 1, Dict{String,Any}())
    end

    @testset "CalibrationConfig construction" begin
        cc = CalibrationConfig()
        @test cc.clamp_k_to_one == true
        @test cc.filter_high_chi2 == false
        @test cc.chi2_filter_threshold == 6.0

        cc2 = CalibrationConfig(clamp_k_to_one=false, filter_high_chi2=true, chi2_filter_threshold=4.0)
        @test cc2.clamp_k_to_one == false
        @test cc2.filter_high_chi2 == true
        @test cc2.chi2_filter_threshold == 4.0
    end

    @testset "CalibrationConfig in FrameConnectConfig" begin
        config = FrameConnectConfig()
        @test config.calibration === nothing

        config2 = FrameConnectConfig(calibration=CalibrationConfig())
        @test config2.calibration isa CalibrationConfig
        @test config2.n_density_neighbors == 2
    end

    @testset "analyze_calibration with synthetic tracks" begin
        true_sigma_motion = 0.005  # 5 nm in μm
        true_k = 1.5
        smld = calibration_fixture(k = true_k, σ_motion = true_sigma_motion,
                                   ntracks = 200, nframes = 5)
        config = CalibrationConfig(clamp_k_to_one=false)
        result = SMLMFrameConnection.analyze_calibration(smld, config)

        @test result isa CalibrationResult
        @test result.calibration_applied == true
        @test result.warning == ""
        @test result.n_pairs > 0
        @test result.n_tracks_used > 0
        @test result.r_squared > 0.3

        @test abs(result.k_scale - true_k) < 0.25   # 800 pairs: sd of k is about 0.1
        @test result.sigma_motion_nm >= 0.0
        @test result.sigma_motion_nm < 20.0

        @test length(result.bin_centers) > 0
        @test length(result.bin_observed) == length(result.bin_centers)
        @test length(result.bin_counts) == length(result.bin_centers)
        @test all(result.bin_counts .>= 5)
        @test haskey(result.frame_shifts, 1)
    end

    @testset "analyze_calibration recovers k and σ_motion" begin
        # Before 2026-11 a fixed cut at chi² 6 on the uncalibrated CRLB gave k = 1.14
        # for a true 2.0, and the pair intercept 2σ_motion² was read as σ_motion²
        # (√2 too large once the cut is gone: 13.8 nm for a true 10).
        cfg = CalibrationConfig(clamp_k_to_one = false)
        for (k, σm_nm) in ((1.0, 0.0), (1.0, 10.0), (1.5, 5.0), (2.0, 0.0), (2.0, 5.0))
            r = SMLMFrameConnection.analyze_calibration(
                calibration_fixture(k = k, σ_motion = σm_nm / 1000), cfg)
            @testset "k = $k, σ_motion = $σm_nm nm" begin
                @test r.calibration_applied
                @test abs(r.k_scale - k) < 0.05 * k
                @test abs(r.sigma_motion_nm - σm_nm) < 2.5
                # The fit line goes through the stored (corrected) bins, within each
                # bin's noise: a bin mean of n pair values (dx²+dy²)/2 has relative
                # standard error about 1/√n.
                @test all(abs.(r.A .+ r.B .* r.bin_centers .- r.bin_observed) .<
                          5 .* r.bin_observed ./ sqrt.(r.bin_counts))
            end
        end
    end

    @testset "analyze_calibration does not apply an undetermined slope" begin
        # Precisions in a narrow range (CRLB 18.2-18.4 nm): intercept and slope are not
        # separable, and an unchecked fit landed on B < 0 with a 26 nm motion term.
        smld = calibration_fixture(k = 1.0, σ_motion = 0.0, photons = (50.0, 51.0))
        for clamp in (true, false)
            r = SMLMFrameConnection.analyze_calibration(smld,
                    CalibrationConfig(clamp_k_to_one = clamp))
            @test !r.calibration_applied
            @test startswith(r.warning, "Motion and CRLB scale not separable")
            @test r.k_scale == 1 && r.sigma_motion_nm == 0
        end
    end

    # Two-frame tracks from rows (reported variance, observed variance in nm², count):
    # equal isotropic precisions, displacement along x.
    function rows_smld(rows)
        g = SMLMFrameConnection._CAL_TRUNC_FACTOR
        em = Emitter2DFit{Float64}[]
        t = 0
        for (rep, obs, n) in rows, _ in 1:n
            t += 1
            σ = sqrt(rep / 2) * 1e-3
            x0, y0 = 2.0 + 0.3 * mod(t - 1, 12), 2.0 + 0.3 * div(t - 1, 12)
            push!(em, make_emitter(x0, y0, 1; σ_pos = σ, track_id = t))
            push!(em, make_emitter(x0 + sqrt(2g * obs) * 1e-3, y0, 2; σ_pos = σ, track_id = t))
        end
        return make_test_smld(em; n_frames = 2)
    end

    @testset "rounding of the intercept does not decide the calibration" begin
        # Exact lines 4x with no motion: A is 0 up to rounding, of either sign. A test that
        # refused a significantly negative intercept fell back on these: 100-300 nm², first
        # localizations at x = 0 (A = -1.1e-13 nm²), and 20-24 nm² with every track at
        # x = 50 µm, here also in Float32. A negative intercept is refit with A = 0, which
        # gives the same k.
        g = SMLMFrameConnection._CAL_TRUNC_FACTOR
        function line(T, reps, n, x1)
            em = Emitter2DFit{T}[]
            for (t, rep) in enumerate(repeat(collect(reps); inner = n)), f in 1:2
                σ = sqrt(rep / 2) * 1e-3
                x = x1 + (f - 1) * sqrt(2g * 4 * rep) * 1e-3
                push!(em, Emitter2DFit{T}(x, 0.05 * t, 1000, 10, σ, σ, 0, 30, 3, f, 1, t, 0))
            end
            return SMLMFrameConnection.analyze_calibration(make_test_smld(em; n_frames = 2),
                                                           CalibrationConfig(clamp_k_to_one = false))
        end
        for (r, tol) in ((line(Float64, (100.0, 200.0, 300.0), 100, 0.0), 1e-6),
                         (line(Float64, (20.0, 22.0, 24.0), 2000, 50.0), 1e-6),
                         (line(Float32, (200.0, 300.0, 400.0), 200, 10.0), 1e-3))
            @test r.calibration_applied
            @test r.k_scale ≈ 2 rtol = tol
        end
        # A 0.2% range of precisions does not determine a slope, also if the points lie on a line.
        @test !line(Float64, (20.0, 20.02, 20.04), 200, 0.0).calibration_applied
    end

    @testset "pairs that max_sigma_dist keeps apart" begin
        # Precise localizations (1 to 4 nm) on a sample that shakes by 5 nm: with links up to 5
        # times the errors the longest steps are missing, and k comes out at 1.5 for 1.
        smld = calibration_fixture(k = 1.0, σ_motion = 0.005, photons = (1000.0, 20000.0))
        cfg = CalibrationConfig(clamp_k_to_one = false)
        _, info = @test_logs (:warn, r"k_scale and sigma_motion_nm can be off. If the molecules stay in place.*such as 10") match_mode = :any frameconnect(smld; calibration = cfg)
        @test info.calibration.calibration_applied
        @test occursin("larger max_sigma_dist, such as 10", info.calibration.warning)
        # What the warning says helps, and there is no warning then, nor for the usual precision.
        _, info = frameconnect(smld; calibration = cfg, max_sigma_dist = 10.0)
        @test !occursin("max_sigma_dist", info.calibration.warning)
        @test info.calibration.k_scale ≈ 1 atol = 0.3
        @test info.calibration.sigma_motion_nm ≈ 5 atol = 0.3
        smld = calibration_fixture(k = 1.3, σ_motion = 0.005)
        _, info = frameconnect(smld; calibration = cfg)
        @test info.calibration.calibration_applied && !occursin("max_sigma_dist", info.calibration.warning)
    end

    @testset "a few pairs do not make a slope significant" begin
        # 100 pairs at one reported precision and 1 or 5 at another: the line goes through the
        # few whatever they are, and the scatter about it said 1.5 ± 0.05.
        for n in (1, 5)
            rows = [(100.0, 100.0, 60), (100.0, 400.0, 40), (400.0, 670.0, n)]
            r = SMLMFrameConnection.analyze_calibration(rows_smld(rows), CalibrationConfig())
            @test !r.calibration_applied
            @test startswith(r.warning, "Motion and CRLB scale not separable")
        end
        # Precise tracks of three frames, eight of them with one dim localization in the middle:
        # its two pairs say the same thing twice. Weights 1 and 1, variances of the pairs 634, of
        # the localization they share 625 nm².
        psv = SMLMFrameConnection._pair_sum_var_model
        @test psv([1.0, 1.0], [634.0, 634.0], [0.0, 625.0], [false, true]) ≈ 2 * 634^2 + 2 * 625^2
        @test psv([1.0, 1.0], [2.0, 2.0], [0.0, 1.0], [false, false]) == 8
    end

    @testset "a pair at the edge of the cut is no failure to converge" begin
        # In up to 1% of recordings of 200 to 1,000 pairs, pairs went in and out of the cut in
        # turn, and the calibration, which was right, said that it did not converge.
        cfg = CalibrationConfig(clamp_k_to_one = false)
        for seed in 1:200
            r = SMLMFrameConnection.analyze_calibration(
                calibration_fixture(k = 1.3, σ_motion = 0.0, ntracks = 100, seed = seed), cfg)
            @test !occursin("converge", r.warning)
        end
    end

    @testset "track IDs that repeat in each dataset" begin
        # The same tracks as two datasets with IDs of their own and with the same IDs. Sorted
        # by frame alone, two datasets' tracks were mixed, and no pair was found.
        one = calibration_fixture(k = 1.5, σ_motion = 0.0, ntracks = 400, nframes = 2)
        em(shift) = [Emitter2DFit{Float64}(e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_xy, 1.0,
                     1.0, e.frame, 1 + iseven(e.track_id), e.track_id + shift * isodd(e.track_id), 0)
                     for e in one.emitters]
        cfg = CalibrationConfig(clamp_k_to_one = false)
        same, own = (SMLMFrameConnection.analyze_calibration(
            make_test_smld(em(shift); n_frames = 2, n_datasets = 2), cfg) for shift in (1, 1000))
        @test own.n_pairs > 380
        @test same.k_scale ≈ own.k_scale && same.n_pairs == own.n_pairs
    end

    @testset "a few extreme reported precisions do not decide the calibration" begin
        analyze = SMLMFrameConnection.analyze_calibration
        cfg = CalibrationConfig(clamp_k_to_one = false)
        # Localizations turned into failed fits: a reported σ (µm) unrelated to the error,
        # and a position anywhere in the fit box.
        function with_failed_fits(smld, σs)
            Random.seed!(3)
            em = copy(smld.emitters)
            for (i, σ) in zip(randperm(length(em)), σs)
                e = em[i]
                em[i] = Emitter2DFit{Float64}(e.x + 0.6 * (rand() - 0.5), e.y + 0.6 * (rand() - 0.5),
                                              e.photons, e.bg, σ, σ, 0.0, 1.0, 1.0, e.frame,
                                              e.dataset, e.track_id, e.id)
            end
            return BasicSMLD(em, smld.camera, smld.n_frames, 1, Dict{String,Any}())
        end
        # The fit grouped pairs into 20 bins of equal width over the reported range. One
        # failed fit of 357 µm among 10,000 pairs put every other pair in one bin, and the
        # calibration fell back ("Too few valid bins"); 5% of failed fits filled 3 or more
        # bins, and k = 0.001 was applied with no warning. The second data set has a motion
        # term above most of its CRLBs: there one such pair pulls the slope like tens of
        # ordinary pairs, and weighting alone does not hold it. 600 failed fits take 12% of
        # the pairs with them, which alone scatters k by 0.007 and 0.02 in these data sets
        # (100 seeds, no mean change); the tolerances are about 5 times that.
        spread(n) = exp.(range(log(0.11), log(400.0); length = n))
        for (k, σm, photons, tol) in ((1.5, 0.005, (20.0, 400.0), 0.04),
                                      (1.3, 0.008, (300.0, 3000.0), 0.1))
            smld = calibration_fixture(k = k, σ_motion = σm, photons = photons)
            clean = analyze(smld, cfg)
            for n in (1, 5, 120, 600)
                r = analyze(with_failed_fits(smld, n == 1 ? [357.0] : spread(n)), cfg)
                @test r.calibration_applied
                @test r.warning == ""
                @test abs(r.k_scale - clean.k_scale) < tol
                @test abs(r.sigma_motion_nm - clean.sigma_motion_nm) < 0.4
            end
        end
        # One axis is enough, and the pairs left out are named when too few remain.
        em = [Emitter2DFit{Float64}(e.x, e.y, e.photons, e.bg, e.σ_x, e.frame == 2 ? 0.2 : e.σ_y,
                                    0.0, 1.0, 1.0, e.frame, e.dataset, e.track_id, e.id)
              for e in calibration_fixture(k = 1.0, σ_motion = 0.0, ntracks = 90, nframes = 4).emitters]
        r = analyze(make_test_smld(em; n_frames = 4), cfg)
        @test !r.calibration_applied
        @test r.n_pairs == 90
        @test r.warning == "Too few frame-to-frame pairs (90 < 100); 180 left out for an " *
                           "uncertainty above 0.1 μm"
    end

    @testset "standard errors count pairs that share a localization" begin
        # Two pairs in a row share a localization, so their displacements are correlated.
        psv = SMLMFrameConnection._pair_sum_var
        @test psv([1.0, 1.0, 1.0], [false, true, false]) == 5
        @test psv([1.0, -1.0], [false, true]) == 2
        # The same pairs as 6-frame tracks and each as a track of its own: one line, but
        # the chains hold less information. (Taken as independent, the slope scattered 1.2
        # to 1.3 times its reported error over simulated data sets of 6-frame tracks.)
        chains = calibration_fixture(k = 1.5, σ_motion = 0.0, photons = (100.0, 1100.0))
        pairs = Emitter2DFit{Float64}[]
        for i in 1:length(chains.emitters)-1
            e = chains.emitters[i]
            chains.emitters[i+1].track_id == e.track_id || continue
            for e in chains.emitters[i:i+1]
                push!(pairs, Emitter2DFit{Float64}(e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_xy,
                                                   1.0, 1.0, e.frame, e.dataset, i, 0))
            end
        end
        cfg = CalibrationConfig(clamp_k_to_one = false)
        a = SMLMFrameConnection.analyze_calibration(chains, cfg)
        b = SMLMFrameConnection.analyze_calibration(make_test_smld(pairs; n_frames = 6), cfg)
        @test a.B ≈ b.B && a.A ≈ b.A && a.n_pairs == b.n_pairs
        @test 1.1 < a.B_sigma / b.B_sigma < 1.3
    end

    @testset "small groups of dim localizations count" begin
        # Most pairs bright (σ 4 nm), a few dim (30 and 42 nm), on the line of k = 1.5 and
        # 16 nm of motion. All of them are in the fit. (A limit on the reported variance
        # taken from the bright pairs, or bins filled by them, would lose the dim groups and
        # with them the calibration.)
        for counts in ((800, 100, 100), (980, 10, 10))
            rows = [(r, 512 + 2.25r, n) for (r, n) in zip((32.0, 1800.0, 3600.0), counts)]
            r = SMLMFrameConnection.analyze_calibration(rows_smld(rows), CalibrationConfig())
            @test r.calibration_applied
            @test r.k_scale ≈ 1.5 rtol = 1e-6
            @test r.sigma_motion_nm ≈ 16 rtol = 1e-6
            @test r.n_pairs == 1000
        end
    end

    @testset "a mismatched pair with a large reported variance does not decide the fit" begin
        # 100 pairs each at reported 100, 200 and 300 nm² (half at 1.2x, half at 1.8x:
        # k² = 1.5) and one pair at 18000 nm² far beyond the cut.
        rows = vcat([(r, f * r, 50) for r in (100.0, 200.0, 300.0) for f in (1.2, 1.8)],
                    [(18000.0, 1e6, 1)])
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows),
                CalibrationConfig(clamp_k_to_one = false))
        @test r.calibration_applied
        @test r.k_scale ≈ sqrt(1.5) rtol = 1e-3
        # A pair the first cut rejects and a later iteration keeps joined the last bin,
        # whose weight assumed one variance for its members: 100 pairs each at four values
        # from 100 to 300 nm² (75 at 0.8x, 25 at 4x: k² = 1.6) and one at 18000 nm². The
        # added pair moved k from 1.265 to 1.456. With its own weight it moves k to 1.270.
        rows = vcat([(r, f * r, n) for r in range(100.0, 300.0; length = 4)
                     for (f, n) in ((0.8, 75), (4.0, 25))],
                    [(18000.0, 121890.0, 1)])
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows), CalibrationConfig())
        @test r.calibration_applied
        @test r.k_scale ≈ sqrt(1.6) rtol = 5e-3
    end

    @testset "a refit needs more than one reported precision after its own cut" begin
        # A determined free fit with A < 0 (the line 41.2x - 3720 nm²), refit with A = 0.
        # The refit's smaller slope cuts all 12 pairs above 100 nm²; from the 180 left at
        # one reported value, k = 2 was applied with no warning.
        rows = ((100.0, 520.0, 108), (100.0, 220.0, 72), (200.0, 7500.0, 4), (300.0, 12500.0, 8))
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows),
                CalibrationConfig(clamp_k_to_one = false))
        @test !r.calibration_applied
        @test r.warning == "Refit with σ_motion = 0: Reported uncertainties do not vary"
        @test r.n_pairs == 180
    end

    @testset "applied variance matches the truth when a bound binds" begin
        # Per-localization variance the calibration applies at the median reported σ,
        # against the truth σ_motion² + k²·σ². A bound that binds (σ_motion² ≥ 0, or
        # k ≥ 1 with the clamp) refits the other parameter; keeping the jointly fitted
        # value instead gave 1.0-2.0 times the truth on these fixtures. On the narrow
        # ranges the free fit is often undetermined, and the calibration falls back.
        cases = ((k = 1.0, σm = 0.0, photons = (50.0, 55.0)),
                 (k = 1.5, σm = 0.005, photons = (50.0, 55.0)),
                 (k = 1.5, σm = 0.005, photons = (20.0, 400.0)))
        for (i, c) in enumerate(cases), seed in 1:10, clamp in (true, false)
            smld = calibration_fixture(k = c.k, σ_motion = c.σm, photons = c.photons, seed = seed)
            r = SMLMFrameConnection.analyze_calibration(smld,
                    CalibrationConfig(clamp_k_to_one = clamp))
            if !r.calibration_applied
                @test i < 3   # the wide range always applies
                @test startswith(r.warning, "Motion and CRLB scale not separable")
                continue
            end
            σ = median(e.σ_x for e in smld.emitters)
            applied = (r.sigma_motion_nm / 1000)^2 + r.k_scale^2 * σ^2
            truth = c.σm^2 + c.k^2 * σ^2
            @test abs(applied / truth - 1) < 0.10
        end
    end

    @testset "motion-dominated data: an applied calibration matches the truth" begin
        # Wide CRLB range (6.5-29 nm) with a dominant motion term: the observed variance
        # barely changes with the CRLB, so the free fit's slope is often lost in the noise
        # and the calibration falls back. When it is applied, check the applied variance
        # at the 2nd and 98th percentile σ; the 800-pair case gets a looser bound.
        for (σm, ntracks, tol) in ((0.100, 2000, 0.15), (0.050, 200, 0.25)), seed in 1:10
            smld = calibration_fixture(k = 1.0, σ_motion = σm, ntracks = ntracks, seed = seed)
            r = SMLMFrameConnection.analyze_calibration(smld, CalibrationConfig())
            r.calibration_applied || continue
            σs = sort([e.σ_x for e in smld.emitters])
            for σ in (σs[ceil(Int, 0.02 * length(σs))], σs[floor(Int, 0.98 * length(σs))])
                applied = (r.sigma_motion_nm / 1000)^2 + r.k_scale^2 * σ^2
                @test abs(applied / (σm^2 + σ^2) - 1) < tol
            end
        end
    end

    @testset "correlated CRLB covariances (σ_xy ≠ 0)" begin
        # The cut ignored σ_xy: its statistic was not chi²(2), more pairs fell past it
        # than the truncation factor assumes, and k came out low (1.85 for a true 2 at
        # ρ = 0.99; the uncorrelated control gives 1.99).
        cfg = CalibrationConfig(clamp_k_to_one = false)
        for (σm, tol) in ((0.0, 0.06), (0.004, 0.08))
            r = SMLMFrameConnection.analyze_calibration(
                    calibration_fixture(k = 2.0, σ_motion = σm, ρ = 0.99), cfg)
            @test r.calibration_applied
            @test abs(r.k_scale - 2.0) < tol
            # A trial fit with σ_motion² < 0 must not make the cut covariance
            # indefinite (that cut every pair, and the calibration fell back).
        end
    end

    @testset "one reported precision: no free fit, the calibration falls back" begin
        # Every localization has the same CRLB, so the motion term and the CRLB scale
        # cannot be separated.
        for (k, σm) in ((2.0, 0.0), (1.0, 0.010))
            smld = calibration_fixture(k = k, σ_motion = σm, photons = (100.0, 100.0))
            σ = smld.emitters[1].σ_x
            @test all(e -> e.σ_x == σ, smld.emitters)   # the case under test
            r = SMLMFrameConnection.analyze_calibration(smld,
                    CalibrationConfig(clamp_k_to_one = false))
            @test !r.calibration_applied
            @test r.warning == "Reported uncertainties do not vary"
        end
    end

    @testset "nearly constant reported precisions: no throw, the calibration falls back" begin
        # Photon counts spread by 2e-8 (σ by 1e-8): the reported variances differ by about
        # 1e-8 of their value, and the uncentered normal equations rounded to a nonzero
        # determinant of a singular matrix: SingularException in 2 of these 20 seeds. The
        # free fit is undetermined on so narrow a range, and the calibration falls back.
        cfg = CalibrationConfig(clamp_k_to_one = false)
        for seed in 1:20
            smld = calibration_fixture(k = 1.5, σ_motion = 0.0, ntracks = 200, nframes = 2,
                                       seed = seed, photons = (100.0, 100.0 * (1 + 2e-8)))
            r = SMLMFrameConnection.analyze_calibration(smld, cfg)
            @test !r.calibration_applied
            @test startswith(r.warning, "Motion and CRLB scale not separable")
        end
    end

    @testset "precisions equal to within rounding are one value" begin
        # SMLMSim fixture, photon counts spread by 2e-15 (ρ = 0.5): reported values a few
        # ulps apart, whose differences are rounding. No free fit.
        cfg = CalibrationConfig(clamp_k_to_one = false)
        for seed in 1:10
            r = SMLMFrameConnection.analyze_calibration(
                    calibration_fixture(k = 1.5, σ_motion = 0.0, ρ = 0.5, ntracks = 300,
                                        nframes = 2, seed = seed,
                                        photons = (100.0, 100.0 * (1 + 2e-15))), cfg)
            @test !r.calibration_applied
            @test r.warning == "Reported uncertainties do not vary"
        end
    end

    @testset "mean_chi2 uses the full pair covariance" begin
        # Displacements along the minor axis of a ρ = 0.99 covariance, sized so every
        # pair's chi² under its full covariance is 2; the diagonal form
        # dx²/σx² + dy²/σy² gives 2(1 - ρ) = 0.02.
        σ, ρ = 0.015, 0.99
        a = σ * sqrt(2 * (1 - ρ))
        em = Emitter2DFit{Float64}[]
        for t in 1:100
            x0, y0 = 5.0 + 2 * mod(t - 1, 10), 5.0 + 2 * div(t - 1, 10)
            push!(em, Emitter2DFit{Float64}(x0, y0, 1000.0, 10.0, σ, σ, ρ * σ^2, 30.0, 3.0,
                                            1, 1, t, 0))
            push!(em, Emitter2DFit{Float64}(x0 + a, y0 - a, 1000.0, 10.0, σ, σ, ρ * σ^2,
                                            30.0, 3.0, 2, 1, t, 0))
        end
        r = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            SMLMFrameConnection.analyze_calibration(make_test_smld(em; n_frames = 2),
                                                    CalibrationConfig())
        end
        @test r.mean_chi2 ≈ 2 rtol = 1e-6
    end

    @testset "bins hold about equal numbers of pairs, equal values together" begin
        function counts(reported, keep = trues(length(reported)))
            return SMLMFrameConnection._calibration_bins(reported, 2 .* reported, keep, 0.0, 2.0).counts
        end
        @test counts(collect(1.0:30.0)) == fill(10, 3)
        @test counts(collect(400.0:-1:1.0)) == fill(20, 20)
        @test counts(vcat(fill(2.0, 12), fill(1.0, 11), fill(3.0, 10))) == [11, 12, 10]
        # No bin of fewer than 10 pairs: 8 at the lowest value join the next.
        @test counts(vcat(fill(1.0, 8), fill(2.0, 12), fill(3.0, 10))) == [20, 10]
        # Only the pairs of the fit.
        @test counts(collect(1.0:30.0), 1:30 .<= 20) == [10, 10]
        b = SMLMFrameConnection._calibration_bins(collect(1.0:30.0), 2 .* (1.0:30.0), trues(30), 0.0, 2.0)
        @test b.centers == [5.5, 15.5, 25.5] && b.observed == 2 .* b.centers && b.r_squared == 1
    end

    @testset "an applied calibration keeps at least 100 pairs" begin
        # Just over 100 pairs: the free fit used 100 or more, then a bound refit ran its
        # own cut and applied the calibration from 99 or fewer.
        cfg = CalibrationConfig(clamp_k_to_one = false)
        napplied = 0
        for seed in 1:30
            r = SMLMFrameConnection.analyze_calibration(
                    calibration_fixture(k = 1.5, σ_motion = 0.0, ntracks = 100 + seed,
                                        nframes = 2, seed = seed), cfg)
            r.calibration_applied || continue
            napplied += 1
            @test r.n_pairs >= 100
        end
        @test napplied > 0
    end

    @testset "each pair is weighted by its predicted variance; R² is about the weighted mean" begin
        # Reported 10, 20, 30; observed 1000, 1000, 1100; 100 pairs each. From a current fit
        # of A = 15, B = 1. The R² of the bin means used their unweighted mean.
        reported = repeat([10.0, 20.0, 30.0]; inner = 100)
        observed = repeat([1000.0, 1000.0, 1100.0]; inner = 100)
        fit = SMLMFrameConnection._pair_wls(reported, observed, trues(300), falses(300), reported,
                                            15.0, 1.0)
        c, o = [10.0, 20.0, 30.0], [1000.0, 1000.0, 1100.0]
        w = 1 ./ (15 .+ c) .^ 2
        X = hcat(ones(3), c)
        β = (X' * (w .* X)) \ (X' * (w .* o))
        @test [fit.A, fit.B] ≈ β
        bins = SMLMFrameConnection._calibration_bins(reported, observed, trues(300), fit.A, fit.B)
        w = 1 ./ (X * β) .^ 2                # the bins are weighted by the fitted line
        r2 = 1 - sum(w .* (o .- X * β) .^ 2) / sum(w .* (o .- sum(w .* o) / sum(w)) .^ 2)
        @test bins.r_squared ≈ r2
    end

    @testset "A and B report the free fit; the applied values are separate" begin
        # A clamped fit (true k 0.8 < 1): B is the fitted slope below 1, as before, so
        # consumers can label the clamp; B_applied is 1.
        smld = calibration_fixture(k = 0.8, σ_motion = 0.0)
        r = SMLMFrameConnection.analyze_calibration(smld, CalibrationConfig())
        @test r.calibration_applied
        @test r.B < 1
        @test abs(sqrt(r.B) - 0.8) < 0.05
        @test r.B_applied == 1.0 && r.k_scale == 1.0
        @test r.A_applied >= 0
        # Old 17-field constructor still works.
        r17 = CalibrationResult(2.0, 1.2, 1e-5, 1.44, 0.0, 0.0, 0.9, 2.0, 100, 10, 0,
                                Float64[], Float64[], Int[],
                                Dict{Int,Vector{NTuple{2,Float64}}}(), true, "")
        @test r17.B_applied ≈ 1.44 && r17.A_applied ≈ 2 * (0.002)^2
    end

    @testset "analyze_calibration ignores mismatched pairs" begin
        # 1% of the pairs are wrong links far beyond the localization error.
        smld = calibration_fixture(k = 1.5, σ_motion = 0.0)
        em = copy(smld.emitters)
        Random.seed!(7)
        for i in 6:6:length(em)
            rand() < 0.06 || continue
            e = em[i]
            em[i] = Emitter2DFit{Float64}(e.x + 0.3, e.y, e.photons, e.bg, e.σ_x, e.σ_y,
                                          0.0, 1.0, 1.0, e.frame, e.dataset, e.track_id, e.id)
        end
        smld_bad = BasicSMLD(em, smld.camera, smld.n_frames, 1, Dict{String,Any}())
        r = SMLMFrameConnection.analyze_calibration(smld_bad,
                CalibrationConfig(clamp_k_to_one = false))
        @test r.calibration_applied
        @test abs(r.k_scale - 1.5) < 0.075
    end

    @testset "apply_calibration adds σ_motion² per localization" begin
        smld = calibration_fixture(k = 1.0, σ_motion = 0.010)
        r = SMLMFrameConnection.analyze_calibration(smld, CalibrationConfig(clamp_k_to_one = false))
        cal = SMLMFrameConnection.apply_calibration(smld, r)
        e0, e1 = smld.emitters[1], cal.emitters[1]
        @test e1.σ_x^2 ≈ (r.sigma_motion_nm / 1000)^2 + r.k_scale^2 * e0.σ_x^2
        @test r.A_applied ≈ 2 * (r.sigma_motion_nm / 1000)^2 rtol = 1e-8
        @test r.B_applied ≈ r.k_scale^2 rtol = 1e-12
    end

    @testset "analyze_calibration fallback on insufficient data" begin
        emitters = [
            make_emitter(5.0, 5.0, 1; track_id=1),
            make_emitter(5.01, 5.01, 2; track_id=1),
        ]
        smld = make_test_smld(emitters; n_frames=2)
        config = CalibrationConfig()
        result = SMLMFrameConnection.analyze_calibration(smld, config)

        @test result.calibration_applied == false
        @test !isempty(result.warning)
        @test result.k_scale == 1.0
    end

    @testset "apply_calibration modifies uncertainties" begin
        emitters = [
            make_emitter(5.0, 5.0, 1; σ_pos=0.02, track_id=1),
            make_emitter(5.01, 5.01, 2; σ_pos=0.03, track_id=1),
        ]
        smld = make_test_smld(emitters; n_frames=2)

        result = CalibrationResult(
            10.0, 1.5,
            2e-4, 2.25, 0.0, 0.0,
            0.95, 2.0,
            2, 1, 0,
            Float64[], Float64[], Int[],
            Dict{Int, Vector{NTuple{2,Float64}}}(),
            true, ""
        )

        smld_cal = SMLMFrameConnection.apply_calibration(smld, result)

        @test smld_cal.emitters[1].σ_x > smld.emitters[1].σ_x
        @test smld_cal.emitters[1].σ_y > smld.emitters[1].σ_y
        @test smld_cal.emitters[2].σ_x > smld.emitters[2].σ_x

        σ_motion = 10.0 / 1000
        k = 1.5
        expected_σx_1 = sqrt(σ_motion^2 + k^2 * 0.02^2)
        @test smld_cal.emitters[1].σ_x ≈ expected_σx_1 atol=1e-10

        @test smld_cal.emitters[1].x == smld.emitters[1].x
        @test smld_cal.emitters[1].y == smld.emitters[1].y
    end

    @testset "apply_calibration with sigma_xy" begin
        e = Emitter2DFit{Float64}(
            5.0, 5.0, 1000.0, 10.0,
            0.02, 0.03, 0.0003,           # covariance, < σ_x σ_y = 0.0006
            31.6, 3.16,
            1, 1, 1, 0
        )
        smld = make_test_smld([e]; n_frames=1)

        result = CalibrationResult(
            5.0, 2.0,
            5e-5, 4.0, 0.0, 0.0,
            0.95, 2.0,
            100, 50, 0,
            Float64[], Float64[], Int[],
            Dict{Int, Vector{NTuple{2,Float64}}}(),
            true, ""
        )

        smld_cal = SMLMFrameConnection.apply_calibration(smld, result)

        expected_σxy = 2.0^2 * 0.0003
        @test smld_cal.emitters[1].σ_xy ≈ expected_σxy atol=1e-10
        # apply_calibration returns on any input (a stepping loop never finished on
        # this non-positive-definite covariance, σ_xy 0.001 > σ_x σ_y 0.0006).
        bad = Emitter2DFit{Float64}(5.0, 5.0, 1000.0, 10.0, 0.02, 0.03, 0.001,
                                    31.6, 3.16, 1, 1, 1, 0)
        out = SMLMFrameConnection.apply_calibration(make_test_smld([bad]; n_frames=1), result)
        @test out.emitters[1].σ_xy ≈ 2.0^2 * 0.001 atol=1e-10
    end

    @testset "apply_calibration skips when not applied" begin
        emitters = [make_emitter(5.0, 5.0, 1; track_id=1)]
        smld = make_test_smld(emitters; n_frames=1)

        result = CalibrationResult(
            0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, NaN,
            0, 0, 0,
            Float64[], Float64[], Int[],
            Dict{Int, Vector{NTuple{2,Float64}}}(),
            false, "fallback"
        )

        smld_cal = SMLMFrameConnection.apply_calibration(smld, result)
        @test smld_cal === smld
    end

    @testset "frameconnect without calibration (regression)" begin
        smld = make_two_molecules_smld()
        (combined, info) = frameconnect(smld)

        @test info.calibration === nothing
        @test info.n_combined <= info.n_input
        @test length(combined.emitters) == info.n_combined
    end

    @testset "frameconnect with calibration" begin
        # 100 SMLMSim emitters seen in 4 consecutive frames, input track ids cleared.
        fx = calibration_fixture(k = 1.0, σ_motion = 0.0, ntracks = 100, nframes = 4)
        emitters = [Emitter2DFit{Float64}(e.x, e.y, e.photons, e.bg, e.σ_x, e.σ_y, e.σ_xy,
                                          e.σ_photons, e.σ_bg, e.frame, e.dataset, 0, 0)
                    for e in fx.emitters]
        smld = make_test_smld(emitters; n_frames = 4)

        (combined_no_cal, info_no_cal) = frameconnect(smld)
        @test info_no_cal.calibration === nothing

        config = FrameConnectConfig(calibration=CalibrationConfig(clamp_k_to_one=false))
        (combined_cal, info_cal) = frameconnect(smld, config)

        @test info_cal.calibration isa CalibrationResult
        @test length(combined_no_cal.emitters) > 0
        @test length(combined_cal.emitters) > 0
    end

    @testset "nearly singular Float32 pairs are kept" begin
        # Positive-definite Float32 covariances whose pair sum, formed in Float32, was not:
        # every pair got chi² = Inf and was cut. Displacements lie on the covariance's major
        # axis (k = 1). One reported precision, so the calibration falls back; the
        # pairs its cut kept are reported.
        sx, sy, sxy = 0.021778854f0, 0.018422747f0, 0.00040122631f0
        em = Emitter2DFit{Float32}[]
        for t in 1:100
            z = (t - 50.5) / 29
            x1 = 2f0 + 0.4f0 * t
            push!(em, Emitter2DFit{Float32}(x1, 5f0, 1000f0, 10f0, sx, sy, sxy, 30f0, 3f0,
                                            1, 1, t, 0))
            push!(em, Emitter2DFit{Float32}(x1 + Float32(sqrt(2) * z * sx),
                                            5f0 + Float32(sqrt(2) * z * sy), 1000f0, 10f0,
                                            sx, sy, sxy, 30f0, 3f0, 2, 1, t, 0))
        end
        r = SMLMFrameConnection.analyze_calibration(make_test_smld(em; n_frames = 2),
                                                    CalibrationConfig(clamp_k_to_one = false))
        @test r.warning == "Reported uncertainties do not vary"
        @test r.n_pairs == 100
    end

    @testset "the 100-pair minimum counts the pairs the fit used" begin
        # 100 pairs, one of them a mismatch the cut leaves out: the fit used 99.
        line = [(r, 100 + 4r, 33) for r in (800.0, 1850.0, 2800.0)]   # k = 2, A = 100 nm²
        cfg = CalibrationConfig(clamp_k_to_one = false)
        r = SMLMFrameConnection.analyze_calibration(rows_smld(vcat(line, [(800.0, 1e6, 1)])), cfg)
        @test !r.calibration_applied
        @test r.warning == "Too few pairs in the fit after the chi² cut (99 < 100)"
        @test r.n_pairs == 99
        r = SMLMFrameConnection.analyze_calibration(rows_smld(vcat(line, [(800.0, 3300.0, 1)])), cfg)
        @test r.calibration_applied && r.n_pairs == 100
        @test r.k_scale ≈ 2 rtol = 1e-6
    end

    @testset "the deprecated chi² track filter is ignored" begin
        # The filter dropped tracks with a pair chi² above the threshold under the
        # uncalibrated CRLB: the tracks that show k > 1. True k 1.5 gave k 1.05 at threshold
        # 6 (0.89 at 4) on this fixture.
        smld = calibration_fixture(k = 1.5, σ_motion = 0.0)
        off = SMLMFrameConnection.analyze_calibration(smld, CalibrationConfig())
        on = @test_logs (:warn, r"filter_high_chi2") match_mode = :any begin
            SMLMFrameConnection.analyze_calibration(smld,
                CalibrationConfig(filter_high_chi2 = true, chi2_filter_threshold = 6.0))
        end
        @test abs(on.k_scale - 1.5) < 0.05
        @test (on.k_scale, on.sigma_motion_nm, on.n_pairs) ==
              (off.k_scale, off.sigma_motion_nm, off.n_pairs)
        @test on.n_tracks_filtered == 0
        # Data too small to calibrate (fewer than 100 pairs) hear the warning too.
        small = calibration_fixture(k = 1.5, σ_motion = 0.0, ntracks = 20, nframes = 2)
        r = @test_logs (:warn, r"filter_high_chi2") match_mode = :any begin
            SMLMFrameConnection.analyze_calibration(small,
                CalibrationConfig(filter_high_chi2 = true))
        end
        @test startswith(r.warning, "Too few frame-to-frame pairs")
    end
end

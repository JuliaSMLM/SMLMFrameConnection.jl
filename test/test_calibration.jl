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
        # Precisions in a narrow range (CRLB 17.5-18.4 nm): intercept and slope are not
        # separable, and an unchecked fit landed on B < 0 with a 26 nm motion term.
        smld = calibration_fixture(k = 1.0, σ_motion = 0.0, photons = (50.0, 55.0))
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
        # Exact lines k²·x with no motion: A is 0 up to rounding, of either sign, and its
        # error about 0. A test that refused a significantly negative intercept fell back on
        # these: (1) 4x at 100-300 nm², first localizations at x = 0 (A = -1.1e-13 nm²);
        # (2) 1.21x on a 0.2% range of 20 nm² (A = -7.5e-11 ± 8.7e-12 nm²); (3) 4x at
        # 20-24 nm² with every track at x = 50 µm. A negative intercept is refit with A = 0,
        # which gives the same k.
        g = SMLMFrameConnection._CAL_TRUNC_FACTOR
        cases = ((k2 = 4.0, reps = (100.0, 200.0, 300.0), n = 100, dy = 1.0, x1 = 0.0),
                 (k2 = 1.21, reps = 20.0 .* (1.0, 1.001, 1.002), n = 200, dy = 0.05, x1 = 0.0),
                 (k2 = 4.0, reps = (20.0, 22.0, 24.0), n = 100, dy = 1.0, x1 = 50.0))
        for c in cases
            em = Emitter2DFit{Float64}[]
            t = 0
            for rep in c.reps, _ in 1:c.n
                t += 1
                σ = sqrt(rep / 2) * 1e-3
                x = c.x1
                push!(em, make_emitter(x, c.dy * t, 1; σ_pos = σ, track_id = t))
                push!(em, make_emitter(x + sqrt(2g * c.k2 * rep) * 1e-3, c.dy * t, 2;
                                       σ_pos = σ, track_id = t))
            end
            r = SMLMFrameConnection.analyze_calibration(make_test_smld(em; n_frames = 2),
                                                        CalibrationConfig(clamp_k_to_one = false))
            @test r.calibration_applied
            @test r.k_scale ≈ sqrt(c.k2) rtol = 1e-6
        end
        # (4) Float32 emitters, 1.21x at 2000-2040 nm², tracks at x = 0 and at x = 10 µm:
        # the same k either way (the refusing test fell back at 10 µm, A = -1.6 ± 0.4 nm²).
        for x0 in (0.0f0, 10.0f0)
            em = Emitter2DFit{Float32}[]
            t = 0
            for rep in (2000.0, 2020.0, 2040.0), _ in 1:100
                t += 1
                σ = Float32(sqrt(rep / 2) * 1e-3)
                y = Float32(0.15t)
                push!(em, Emitter2DFit{Float32}(x0, y, 1000f0, 10f0, σ, σ, 0f0, 30f0, 3f0,
                                                1, 1, t, 0))
                push!(em, Emitter2DFit{Float32}(x0 + Float32(sqrt(2g * 1.21rep) * 1e-3), y,
                                                1000f0, 10f0, σ, σ, 0f0, 30f0, 3f0, 2, 1, t, 0))
            end
            r = SMLMFrameConnection.analyze_calibration(make_test_smld(em; n_frames = 2),
                                                        CalibrationConfig(clamp_k_to_one = false))
            @test r.calibration_applied
            @test r.k_scale ≈ 1.1 rtol = 1e-4
        end
    end

    @testset "a rejected pair does not set the bin range" begin
        # 100 pairs each at reported 100, 200 and 300 nm² (half at 1.2x, half at 1.8x:
        # k² = 1.5) and one pair at 20000 nm² far beyond the cut. Equal-width bins spanning
        # all pairs put the 300 kept pairs in one bin, and the calibration fell back.
        rows = vcat([(r, f * r, 50) for r in (100.0, 200.0, 300.0) for f in (1.2, 1.8)],
                    [(20000.0, 1e6, 1)])
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows),
                CalibrationConfig(clamp_k_to_one = false))
        @test r.calibration_applied
        @test r.k_scale ≈ sqrt(1.5) rtol = 1e-3
        # Values outside the span get bin 0 (left out of the fit).
        @test SMLMFrameConnection._calibration_bins([1.0, 5.0, 14.0, 15.0, 24.0, 30.0], 2,
                                                    collect(5.0:24.0)) == [0, 1, 1, 2, 2, 0]
        # A pair the first cut rejects and a later iteration keeps rejoined the last bin,
        # whose weight assumes one variance for its members: 100 pairs each at four values
        # from 100 to 300 nm² (75 at 0.8x, 25 at 4x: k² = 1.6) and one at 20000 nm². The
        # added pair moved k from 1.265 to 1.456.
        rows = vcat([(r, f * r, n) for r in range(100.0, 300.0; length = 4)
                     for (f, n) in ((0.8, 75), (4.0, 25))],
                    [(20000.0, 135434.08002848545, 1)])
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows), CalibrationConfig())
        @test r.calibration_applied
        @test r.k_scale ≈ sqrt(1.6) rtol = 1e-3
    end

    @testset "a few extreme reported precisions do not decide the calibration" begin
        cfg = CalibrationConfig(clamp_k_to_one = false)
        # `n` localizations turned into failed fits: a reported σ (µm) unrelated to the
        # error, and a position anywhere in the fit box.
        function with_failed_fits(smld, σs; seed = 3)
            Random.seed!(seed)
            em = copy(smld.emitters)
            for (i, σ) in zip(randperm(length(em)), σs)
                e = em[i]
                em[i] = Emitter2DFit{Float64}(e.x + 0.6 * (rand() - 0.5), e.y + 0.6 * (rand() - 0.5),
                                              e.photons, e.bg, σ, σ, 0.0, 1.0, 1.0, e.frame,
                                              e.dataset, e.track_id, e.id)
            end
            return BasicSMLD(em, smld.camera, smld.n_frames, 1, Dict{String,Any}())
        end
        smld = calibration_fixture(k = 1.5, σ_motion = 0.005)
        clean = SMLMFrameConnection.analyze_calibration(smld, cfg)
        # One failed fit of 357 µm among 10,000 pairs put every other pair in one of 20
        # equal-width bins, and the calibration fell back ("Too few valid bins"). 5% of
        # failed fits filled 3 or more bins: k = 0.001 was applied with no warning.
        for σs in ([357.0], [357.0, 40.0, 5.0, 1.0, 0.3], exp.(range(log(0.3), log(400.0); length = 600)))
            r = SMLMFrameConnection.analyze_calibration(with_failed_fits(smld, σs), cfg)
            @test r.calibration_applied
            @test r.warning == ""
            @test abs(r.k_scale - clean.k_scale) < 0.03
            @test abs(r.sigma_motion_nm - clean.sigma_motion_nm) < 0.3
        end
        # A large value below the failed-fit limit stays in, in the last bin, which is
        # weighted by what each of its pairs predicts. Weighted by the variance at the
        # bin's center, 20 fits of 80 nm among 10,000 pairs of 4-9 nm moved k from 1.50 to
        # 1.67 on average; now to 1.54.
        moved = map(1:10) do seed
            s = calibration_fixture(k = 1.5, σ_motion = 0.005, seed = seed, photons = (100.0, 400.0))
            r = SMLMFrameConnection.analyze_calibration(with_failed_fits(s, fill(0.08, 20)), cfg)
            r.k_scale - SMLMFrameConnection.analyze_calibration(s, cfg).k_scale
        end
        @test abs(mean(moved)) < 0.08
        # An extreme value moves no bin edge.
        v = collect(1.0:200.0)
        @test SMLMFrameConnection._calibration_bins(vcat(v[1:199], 1e12), 20) ==
              SMLMFrameConnection._calibration_bins(v, 20) == repeat(1:20; inner = 10)
    end

    @testset "a fallback reports the pairs in the bins it could use" begin
        # Two full bins, one of 5 pairs (4 kept by the cut) and two pairs below the span:
        # the fit fails with 2 bins, and n_pairs counted all 406 kept pairs.
        rows = ((100.0, 700.0, 200), (150.0, 750.0, 200), (80.0, 680.0, 4),
                (80.0, 6000.0, 1), (20.0, 1500.0, 2))
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows),
                CalibrationConfig(clamp_k_to_one = false))
        @test r.warning == "Too few valid bins (2 < 3)"
        @test r.n_pairs == 400
    end

    @testset "a bound refit needs 3 bins after its own cut" begin
        # Determined free fits with A < 0 (bins on the line 41.2x - 3720 nm²), refit with
        # A = 0. The refit's smaller slope cuts 6 of the 10 pairs in a bin, which leaves
        # fewer than the 5 a bin needs: 1 bin is left in the first case, 2 in the second.
        # k was applied from them with no warning. n_pairs counts the pairs in the bins
        # left, not in the bins of fewer than 5 pairs.
        low = ((100.0, 520.0, 108), (100.0, 220.0, 72))
        high = ((300.0, 12500.0, 6), (300.0, 2785.0, 4))
        for (mid, n) in ((((200.0, 7500.0, 6), (200.0, 50.0, 4)), 180), (((200.0, 4520.0, 10),), 190))
            r = SMLMFrameConnection.analyze_calibration(rows_smld((low..., mid..., high...)),
                    CalibrationConfig(clamp_k_to_one = false))
            @test !r.calibration_applied
            @test startswith(r.warning, "Refit with σ_motion = 0: Too few valid bins")
            @test r.n_pairs == n
        end
        # The k = 1 refit of the clamp: bins on the line 200 + 0.2x nm² (k ≈ 0.45), the
        # lowest of 5 pairs, one of them at 700 nm². The free fit keeps it and applies
        # without the clamp; with the clamp, the k = 1 refit's cut drops it, and 2 bins of
        # 200 pairs remain.
        rows = ((100.0, 100.0, 4), (100.0, 700.0, 1), (200.0, 240.0, 200), (300.0, 260.0, 200))
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows),
                CalibrationConfig(clamp_k_to_one = false))
        @test r.calibration_applied
        @test r.k_scale ≈ sqrt(0.2) rtol = 1e-6
        r = SMLMFrameConnection.analyze_calibration(rows_smld(rows), CalibrationConfig())
        @test !r.calibration_applied
        @test r.warning == "Refit with k = 1: Too few valid bins (2 < 3)"
        @test r.n_pairs == 400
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
        # Every localization has the same CRLB: one bin, so the motion term and the CRLB
        # scale cannot be separated.
        for (k, σm) in ((2.0, 0.0), (1.0, 0.010))
            smld = calibration_fixture(k = k, σ_motion = σm, photons = (100.0, 100.0))
            σ = smld.emitters[1].σ_x
            @test all(e -> e.σ_x == σ, smld.emitters)   # the case under test
            r = SMLMFrameConnection.analyze_calibration(smld,
                    CalibrationConfig(clamp_k_to_one = false))
            @test !r.calibration_applied
            @test r.warning == "Too few valid bins (1 < 3)"
        end
    end

    @testset "nearly constant reported precisions: no throw, the calibration falls back" begin
        # Photon counts spread by 2e-8 (σ by 1e-8): the bins' centers differ by about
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

    @testset "precisions equal to within rounding are one bin" begin
        # Reported values a few ulps apart filled several one-ulp bins, whose centers
        # differ only by rounding.
        x = 450.0
        @test SMLMFrameConnection._calibration_bins([x, nextfloat(x), nextfloat(x, 3)], 20) ==
              [1, 1, 1]
        # SMLMSim fixture, photon counts spread by 2e-15 (ρ = 0.5): one bin, no free fit.
        cfg = CalibrationConfig(clamp_k_to_one = false)
        for seed in 1:10
            r = SMLMFrameConnection.analyze_calibration(
                    calibration_fixture(k = 1.5, σ_motion = 0.0, ρ = 0.5, ntracks = 300,
                                        nframes = 2, seed = seed,
                                        photons = (100.0, 100.0 * (1 + 2e-15))), cfg)
            @test !r.calibration_applied
            @test r.warning == "Too few valid bins (1 < 3)"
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

    @testset "bins hold equal numbers of pairs, tied values together" begin
        bins = SMLMFrameConnection._calibration_bins
        # At least 10 pairs per bin, at most n_bins bins; a value on an edge opens the bin.
        @test bins(collect(1.0:30.0), 20) == repeat(1:3; inner = 10)
        @test bins(collect(1.0:400.0), 20) == repeat(1:20; inner = 20)
        # The edge at rank 11 is a value that starts at rank 9: its ties stay together.
        @test bins(vcat(fill(1.0, 8), fill(2.0, 12), fill(3.0, 10)), 20) ==
              vcat(fill(1, 8), fill(2, 12), fill(3, 10))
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

    @testset "R² is weighted about the weighted mean" begin
        # Three bins (reported 10, 20, 30; observed 1000, 1000, 1100; 100 pairs each).
        # The weighted R² used the unweighted mean of the bins: 0.7957 for 0.6231.
        reported = repeat([10.0, 20.0, 30.0]; inner = 100)
        observed = repeat([1000.0, 1000.0, 1100.0]; inner = 100)
        bin_of = repeat([1, 2, 3]; inner = 100)
        fit = SMLMFrameConnection._binned_wls(reported, observed, bin_of, trues(300), 3, 0.0, 1.0)
        c, o = [10.0, 20.0, 30.0], [1000.0, 1000.0, 1100.0]
        w = 1 ./ c .^ 2                      # model weights n/v², v = A + B·c = c
        X = hcat(ones(3), c)
        β = (X' * (w .* X)) \ (X' * (w .* o))
        r2 = 1 - sum(w .* (o .- X * β) .^ 2) / sum(w .* (o .- sum(w .* o) / sum(w)) .^ 2)
        @test fit.r_squared ≈ r2
        @test fit.r_squared ≈ 0.6231 atol = 1e-4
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
        # axis (k = 1). One reported precision, so the calibration falls back (one bin); the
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
        @test r.warning == "Too few valid bins (1 < 3)"
        @test r.n_pairs == 100
    end

    @testset "the 100-pair minimum counts the pairs the fit used" begin
        # 32 pairs in each of three bins and 4 in a bin below them: the fit used 96 pairs
        # (bins need 5), but 100 survived the cut and the calibration was applied.
        em = Emitter2DFit{Float64}[]
        reps = vcat(fill(700.0, 4), fill(800.0, 32), fill(1850.0, 32), fill(2800.0, 32))   # nm², (vx + vy)/2
        for (t, rep) in enumerate(reps)
            σ = sqrt(rep / 2) * 1e-3
            d = sqrt((4 * rep + 100) * SMLMFrameConnection._CAL_TRUNC_FACTOR) * 1e-3   # k = 2, A = 100 nm²
            push!(em, make_emitter(2.0 + 0.4t, 5.0, 1; σ_pos = σ, track_id = t))
            push!(em, make_emitter(2.0 + 0.4t + d, 5.0 + d, 2; σ_pos = σ, track_id = t))
        end
        r = SMLMFrameConnection.analyze_calibration(make_test_smld(em; n_frames = 2),
                                                    CalibrationConfig(clamp_k_to_one = false))
        @test !r.calibration_applied
        @test r.n_pairs == 96
    end

    @testset "equal reported variances share a bin" begin
        # 25² + 60² = 33² + 56²: five pairs with mathematically equal reported variance.
        # Scaling each axis to nm² before averaging rounded them apart across a bin edge
        # (3 and 2 pairs): the bin of 2, under the 5 a bin needs, was dropped, and the
        # calibration fell back.
        q, h = 220002 / 2^30, 0.018372090982907863
        rows = vcat([(1/128, 1/128, a) for a in range(0.5, 1.5, length = 37)],
                    [(h, h, a) for a in range(0.5, 1.5, length = 58)],
                    [(25q, 60q, a) for a in (0.8, 0.9)],
                    [(33q, 56q, a) for a in (1.0, 1.1, 1.2)])
        em = Emitter2DFit{Float64}[]
        for (t, (sx, sy, a)) in enumerate(rows)
            x0, y0 = 5.0 + 2 * mod(t - 1, 20), 5.0 + 2 * div(t - 1, 20)
            push!(em, Emitter2DFit{Float64}(x0, y0, 1000.0, 10.0, sx, sy, 0.0, 30.0, 3.0,
                                            1, 1, t, 0))
            push!(em, Emitter2DFit{Float64}(x0 + sqrt(2a) * sx, y0 + sqrt(2a) * sy, 1000.0,
                                            10.0, sx, sy, 0.0, 30.0, 3.0, 2, 1, t, 0))
        end
        r = SMLMFrameConnection.analyze_calibration(make_test_smld(em; n_frames = 2),
                                                    CalibrationConfig())
        @test r.calibration_applied
        @test r.n_pairs == 100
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

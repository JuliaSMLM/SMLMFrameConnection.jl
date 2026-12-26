using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

using Random

@testset "Input checks and degenerate inputs" begin
    @testset "3D localizations are refused, not flattened" begin
        # x and y both vary, so the fixture is not also a zero-area precluster.
        em3 = [Emitter3DFit{Float64}(5.0 + 0.003i, 5.0 + 0.002i^2, 0.5, 1000.0, 10.0,
                                     0.01, 0.01, 0.03, 30.0, 3.0; frame = i)
               for i in 1:4]
        smld3 = BasicSMLD(em3, make_test_camera(), 4, 1, Dict{String,Any}())
        @test_throws ArgumentError frameconnect(smld3)
        @test_throws ArgumentError frameconnect(smld3, FrameConnectConfig())
        @test_throws ArgumentError combinelocalizations(smld3)
        @test_throws ArgumentError defineidealFC(smld3)
    end

    @testset "invalid inputs are refused at entry" begin
        good = [make_emitter(5.0 + 0.01i, 5.0 + 0.003i, i) for i in 1:4]
        bad(f) = (em = copy(good); em[2] = f(em[2]); make_test_smld(em; n_frames = 4))
        with(e; kw...) = Emitter2DFit{Float64}(get(kw, :x, e.x), e.y, e.photons, e.bg,
            get(kw, :σ_x, e.σ_x), e.σ_y, get(kw, :σ_xy, e.σ_xy), e.σ_photons, e.σ_bg,
            get(kw, :frame, e.frame), e.dataset, e.track_id, e.id)
        # Before: NaN σ crashed in precluster (BoundsError) or reached the LAP; zero σ
        # gave a SingularException or NaN combined positions; frame 0 and a too-small
        # n_frames gave a BoundsError in the cost matrix.
        for f in (e -> with(e; σ_x = NaN), e -> with(e; σ_x = 0.0), e -> with(e; x = NaN),
                  e -> with(e; σ_xy = 1.0), e -> with(e; frame = 0))
            @test_throws ArgumentError frameconnect(bad(f))
        end
        @test_throws ArgumentError frameconnect(make_test_smld(good; n_frames = 3))
        @test frameconnect(make_test_smld(good; n_frames = 0))[2].n_input == 4   # unknown
        # combinelocalizations: a zero σ gave NaN position and σ silently.
        tr = [make_emitter(5.0, 5.0, f; track_id = 1) for f in 1:2]
        tr[2] = with(tr[2]; σ_x = 0.0)
        @test_throws ArgumentError combinelocalizations(make_test_smld(tr; n_frames = 2))
    end

    @testset "failed fits are left out, not refused" begin
        # GaussMLE reports infinite uncertainties for a fit that measured nothing. One such fit made
        # frameconnect refuse the whole table.
        failed(f; x = 5.0, track_id = 0) = Emitter2DFit{Float64}(x, 5.0, 1.0, 10.0, Inf, Inf, 0.0, Inf, Inf,
                                                                 f, 1, track_id, 77)
        good = [make_blinking_molecule(5.0, 5.0, 1:4); make_blinking_molecule(8.0, 8.0, 2:5)]
        # First, between and last; one in the frame of a blink, one without a position.
        em = [failed(1); good[1:3]; failed(3; x = NaN); good[4:8]; failed(5)]
        at = [1, 5, 11]
        warned(f) = Test.collect_test_logs(f; min_level = Base.CoreLogging.Warn)
        _, (combined, info) = warned(() -> frameconnect(make_test_smld(good; n_frames = 5)))
        for config in (FrameConnectConfig(), FrameConnectConfig(calibration = CalibrationConfig()))
            logs, (c, i) = warned(() -> frameconnect(make_test_smld(em; n_frames = 5), config))
            @test count(l -> occursin("frameconnect: 3 of 11 localizations left out", l.message), logs) == 1
            @test [(e.x, e.y, e.σ_x, e.track_id) for e in c.emitters] ==
                  [(e.x, e.y, e.σ_x, e.track_id) for e in combined.emitters]
            @test (i.n_input, i.n_tracks, i.n_combined) == (11, 2, 2)
            # In the caller's order, the failed ones in no track.
            back = i.connected.emitters
            @test [e.id == 77 for e in back] == [k in at for k in 1:11]
            @test all(back[k].track_id == 0 && back[k].σ_x == Inf for k in at)
            @test [e.track_id for e in back[setdiff(1:11, at)]] == [e.track_id for e in info.connected.emitters]
        end
        # Nothing but failed fits, also in Float32.
        for T in (Float64, Float32)
            only = [Emitter2DFit{T}(5, 5, 1, 10, Inf, Inf, 0, Inf, Inf, f, 1, 0, 0) for f in 1:3]
            logs, (c, i) = warned(() -> frameconnect(make_test_smld(only; n_frames = 3)))
            @test length(logs) == 1 && isempty(c.emitters)
            @test length(i.connected.emitters) == 3 && i.n_input == 3 && i.n_tracks == 0
            @test eltype(i.connected.emitters) == Emitter2DFit{T}
        end
        # The same in the two functions for given tracks.
        tracks = [make_emitter(5.0, 5.0, 1; track_id = 1), failed(2; track_id = 1), make_emitter(5.0, 5.0, 3; track_id = 1)]
        logs, c = warned(() -> combinelocalizations(make_test_smld(tracks; n_frames = 3)))
        @test occursin("combinelocalizations: 1 of 3", only(logs).message)
        @test only(c.emitters).σ_x ≈ 0.02 / sqrt(2)
        logs, (connected, c) = warned(() -> defineidealFC(make_test_smld(tracks; n_frames = 3)))
        @test length(connected.emitters) == 3 && only(c.emitters).σ_x ≈ 0.02 / sqrt(2)
    end

    @testset "combinelocalizations keeps unlinked and per-dataset tracks apart" begin
        # track_id 0 is SMLMData's "unlinked": three of them used to become one
        # localization at their mean position, across datasets.
        em = [make_emitter(1.0, 1.0, 1; dataset = 1), make_emitter(5.0, 5.0, 2; dataset = 1),
              make_emitter(9.0, 9.0, 3; dataset = 2)]
        out = combinelocalizations(make_test_smld(em; n_frames = 3, n_datasets = 2)).emitters
        @test length(out) == 3
        @test sort([e.x for e in out]) == [1.0, 5.0, 9.0]
        @test all(e -> e.track_id == 0, out)
        # One track_id in two datasets is two tracks.
        em = [make_emitter(1.0, 1.0, 1; track_id = 7, dataset = 1),
              make_emitter(1.0, 1.0, 2; track_id = 7, dataset = 1),
              make_emitter(9.0, 9.0, 1; track_id = 7, dataset = 2)]
        out = combinelocalizations(make_test_smld(em; n_frames = 2, n_datasets = 2)).emitters
        @test length(out) == 2
        @test sort([e.dataset for e in out]) == [1, 2]
    end

    @testset "a positive-definite Float32 covariance is accepted" begin
        # σ_xy just below σ_xσ_y: positive definite (exact determinant 3.5e-15), but
        # σ_xy² and σ_x²σ_y² rounded equal in Float32 and the entry check refused it.
        sx, sy, sxy = 0.03f0, 0.02f0, 0.00059999997f0
        @test Float64(sxy) < Float64(sx) * Float64(sy)          # the case under test
        em = [Emitter2DFit{Float32}(5f0 + 0.002f0 * i, 5f0, 1000f0, 10f0, sx, sy, sxy,
                                    30f0, 3f0, i, 1, 0, 0) for i in 1:4]
        smld = BasicSMLD(em, make_test_camera(), 4, 1, Dict{String,Any}())
        combined, info = frameconnect(smld)
        @test info.n_input == 4
        @test all(e -> isfinite(e.x) && isfinite(e.σ_x), combined.emitters)
        # Singular in exact arithmetic (σ_xy = σ_xσ_y exactly) is still refused.
        sing = [Emitter2DFit{Float32}(5f0 + 0.002f0 * i, 5f0, 1000f0, 10f0, 0.5f0, 0.25f0,
                                      0.125f0, 30f0, 3f0, i, 1, 0, 0) for i in 1:2]
        @test_throws ArgumentError frameconnect(BasicSMLD(sing, make_test_camera(), 2, 1,
                                                          Dict{String,Any}()))
    end

    @testset "apply_calibration keeps covariances positive definite" begin
        # A correlation as close to 1 as Float32 holds, scaled by k² and rounded back to
        # Float32, crossed 1 in about 7% of cases; combinelocalizations then refused
        # the calibrated data.
        Random.seed!(11)
        em = Emitter2DFit{Float32}[]
        for i in 1:2000
            sx, sy = Float32(0.005 + 0.03rand()), Float32(0.005 + 0.03rand())
            sxy = prevfloat(Float32(Float64(sx) * Float64(sy)))
            while Float64(sxy) >= Float64(sx) * Float64(sy)
                sxy = prevfloat(sxy)
            end
            push!(em, Emitter2DFit{Float32}(5f0, 5f0, 1000f0, 10f0, sx, sy, sxy, 30f0, 3f0,
                                            1, 1, i, i))
        end
        smld = BasicSMLD(em, make_test_camera(), 1, 1, Dict{String,Any}())
        for ksq in (1.21, 1.4217910694289009, 2.0)
            r = CalibrationResult(0.0, sqrt(ksq), 0.0, ksq, 0.0, 0.0, 1.0, 2.0, 1000, 100, 0,
                                  Float64[], Float64[], Int[],
                                  Dict{Int,Vector{NTuple{2,Float64}}}(), true, "")
            cal = SMLMFrameConnection.apply_calibration(smld, r)
            @test all(e -> abs(Float64(e.σ_xy)) < Float64(e.σ_x) * Float64(e.σ_y), cal.emitters)
        end
    end

    @testset "a group of one keeps its covariance; small σ is not floored" begin
        # σ = 0.1 nm: σ_x²σ_y² = 1e-16 μm⁴ fell below an absolute floor eps() = 2.2e-16,
        # so a lone localization came back with σ 0.149 nm and a pair of them with
        # 0.105 nm instead of 0.0707 nm.
        em = [make_emitter(5.0, 5.0, 1; σ_pos = 1e-4),
              make_emitter(6.0, 6.0, 1; σ_pos = 1e-4, track_id = 1),
              make_emitter(6.0, 6.0, 2; σ_pos = 1e-4, track_id = 1)]
        out = sort(combinelocalizations(make_test_smld(em; n_frames = 2)).emitters;
                   by = e -> e.track_id)
        @test out[1].σ_x == 1e-4 && out[1].σ_y == 1e-4 && out[1].σ_xy == 0.0
        @test out[2].σ_x ≈ 1e-4 / sqrt(2) rtol = 1e-12
        @test out[2].σ_y ≈ 1e-4 / sqrt(2) rtol = 1e-12
        # A lone Float32 localization comes back bit for bit.
        e32 = Emitter2DFit{Float32}(5.1f0, 4.9f0, 1000f0, 10f0, 0.013f0, 0.011f0, 2f-5,
                                    30f0, 3f0, 1, 1, 0, 0)
        o32 = combinelocalizations(BasicSMLD([e32], make_test_camera(), 1, 1,
                                             Dict{String,Any}())).emitters[1]
        @test (o32.x, o32.y, o32.σ_x, o32.σ_y, o32.σ_xy) == (e32.x, e32.y, e32.σ_x, e32.σ_y, e32.σ_xy)
        # A zero keeps its sign: x₁ + 0.0 turned -0.0 into +0.0.
        for T in (Float32, Float64)
            ez = Emitter2DFit{T}(-zero(T), -zero(T), 1000, 10, T(0.013), T(0.011), T(2e-5),
                                 30, 3, 1, 1, 0, 0)
            oz = combinelocalizations(BasicSMLD([ez], make_test_camera(), 1, 1,
                                                Dict{String,Any}())).emitters[1]
            @test oz.x === -zero(T) && oz.y === -zero(T)
        end
    end

    @testset "nearly singular covariances stay finite and positive definite" begin
        # Positive definite in exact arithmetic, |σ_xy| within a rounding error of
        # σ_xσ_y (inputs from the Codex re-review of cba16d3, where each failed).
        e64(x, y, f, t; tid = 0) = Emitter2DFit{Float64}(x, y, 1000.0, 10.0, t..., 30.0, 3.0,
                                                         f, 1, tid, 0)
        e32(x, y, f, t; tid = 0) = Emitter2DFit{Float32}(x, y, 1000f0, 10f0, t..., 30f0, 3f0,
                                                         f, 1, tid, 0)
        posdef(e) = SMLMFrameConnection._cov_det(e.σ_x, e.σ_y, e.σ_xy) > 0
        # Float64 σ_xσ_y rounds onto σ_xy: refused before, accepted now.
        t6 = (0.03, 0.02, 0.0006)
        @test SMLMFrameConnection._cov_det(t6...) > 0
        @test frameconnect(make_test_smld([e64(5.0 + 0.002i, 5.0, i, t6) for i in 1:4];
                                          n_frames = 4))[2].n_input == 4
        # The sum of two such covariances: its determinant came out negative, and the
        # link cost took its logarithm (DomainError).
        t4 = (0.025553879796731797, 0.018355861103728575, 0.00046906346821018463)
        d = SMLMFrameConnection._LinkInput(make_test_smld([e64(5.0, 5.0, 2, t4; tid = 1),
            e64(5.001, 5.0, 3, t4; tid = 1)]; n_frames = 5), 5)
        chi2, det = SMLMFrameConnection._pair_chi2(d, 1, 2)
        @test isfinite(chi2) && chi2 >= 0 && det > 0
        # Combining two at one position gave (NaN, NaN, Inf, Inf, Inf).
        tb = (0.01761696674838718, 0.011928085556888963, 0.00021013668662763022)
        o = combinelocalizations(make_test_smld([e64(5.0, 5.0, 1, tb; tid = 1),
                                                 e64(5.0, 5.0, 2, tb; tid = 1)];
                                                n_frames = 2)).emitters[1]
        @test (o.x, o.y) == (5.0, 5.0)
        @test all(isfinite, (o.σ_x, o.σ_y, o.σ_xy)) && posdef(o)
        # Float32 rounding of the combined covariance crossed ρ = 1, so the output was
        # refused when combined again.
        t5 = (0.023896482f0, 0.028789306f0, 0.0006879631f0)
        o = combinelocalizations(make_test_smld([e32(5f0, 5f0, 1, t5; tid = 1),
                                                 e32(5f0, 5f0, 2, t5; tid = 1)];
                                                n_frames = 2)).emitters[1]
        @test posdef(o)
        @test length(combinelocalizations(make_test_smld([o]; n_frames = 2)).emitters) == 1
        # σ² underflowing in Float32 made apply_calibration loop forever.
        tiny = BasicSMLD([e32(5f0, 5f0, 1, (1f-24, 1f-24, 0f0))], make_test_camera(), 1, 1,
                         Dict{String,Any}())
        r = CalibrationResult(0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 2.0, 1000, 100, 0,
                              Float64[], Float64[], Int[],
                              Dict{Int,Vector{NTuple{2,Float64}}}(), true, "")
        out = SMLMFrameConnection.apply_calibration(tiny, r).emitters[1]
        @test out.σ_x == 1f-24 && posdef(out)
    end

    @testset "the precision-weighted mean keeps every position's information" begin
        # Positions entered relative to the first localization, which lost a far, heavy
        # one: (1e16, σ 1e16) and (1, σ 1) gave (0, 0) in that order and (1, 1) reversed.
        pm(idx) = SMLMFrameConnection._precision_mean([1e16, 1.0], [1e16, 1.0], [1e16, 1.0],
                                                      [1e16, 1.0], zeros(2), idx)[1:2]
        @test pm(1:2) == (1.0, 1.0)
        @test pm([2, 1]) == (1.0, 1.0)
        # Anchoring both coordinates at the localization with the largest total precision
        # lost the other's precise x: (x 1, σ (1, 2)) and (x 1e16, σ (1e16, 0.5)) gave x 0.
        # Each coordinate now has its own anchor.
        q = SMLMFrameConnection._precision_mean([1.0, 1e16], [0.0, 0.0], [1.0, 1e16],
                                                [2.0, 0.5], zeros(2), 1:2)
        @test q[1] == 1.0 && q[2] == 0.0
        # Identical localizations: the combined center is exactly their position. A sum of
        # xᵢ/n rounded six at x = 25 to 25.000000000000004; the density estimate read that
        # as a separation from the other group's center (a density of 3e28 per μm²)
        # and frameconnect returned 9 tracks instead of 2.
        em = [Emitter2DFit{Float64}(25.0, 25.0, 1000.0, 10.0, 0.01, 0.02, 0.0, 30.0, 3.0,
                                    f, 1, 0, f) for f in vcat(1:3, 20:25)]
        _, info = frameconnect(make_test_smld(em; n_frames = 25))
        @test info.n_tracks == 2
        # Two precluster centers equal in exact arithmetic (a symmetric set around x = 10,
        # and three at 10) but a rounding error apart: the density estimate counted the
        # 2e-15 μm separation (density 1e29 per μm²) and returned 543 tracks. The first group
        # is three tracks: it jumps twice by 8 times the localization error.
        xs = vcat(fill(9.875, 180), fill(10.0, 180), fill(10.125, 180), fill(10.0, 3))
        fs = vcat(1:540, 560:562)
        em = [Emitter2DFit{Float64}(x, 25.0, 1000.0, 10.0, 1/64, 1/64, 0.0, 30.0, 3.0,
                                    f, 1, 0, f) for (x, f) in zip(xs, fs)]
        _, info = frameconnect(make_test_smld(em; n_frames = 562))
        @test info.n_tracks == 4
        # Identical covariances at coordinates near the Float64 limit: the mean is finite.
        r = SMLMFrameConnection._precision_mean([0.0, 1e308, 1e308], fill(5.0, 3),
                                                fill(1e4, 3), fill(1e4, 3), zeros(3), 1:3)
        @test isfinite(r[1]) && r[1] ≈ (1e308 / 3) * 2
        # Identical covariances, nearly singular: the mean is the arithmetic mean (the
        # precision form returned the second position).
        e(x, y, f) = Emitter2DFit{Float64}(x, y, 1000.0, 10.0, 0.03, 0.02, 0.0006, 30.0, 3.0,
                                           f, 1, 1, 0)
        o = combinelocalizations(make_test_smld([e(5.0, 5.0, 1), e(5.003, 5.002, 2)];
                                                n_frames = 2)).emitters[1]
        @test o.x ≈ 5.0015 atol = 1e-12
        @test o.y ≈ 5.001 atol = 1e-12
        @test o.σ_x ≈ 0.03 / sqrt(2) rtol = 1e-14
    end

    @testset "one zero-area precluster returns" begin
        # Two localizations of one molecule at exactly one position: the precluster's
        # bounding box has zero area. This used to give an infinite density, a NaN
        # cost, and a LAP solve that never returned.
        smld = make_test_smld([make_emitter(5.0, 5.0, 1), make_emitter(5.0, 5.0, 2)];
                              n_frames = 2)
        combined, info = frameconnect(smld)
        @test info.n_combined == 1

        # Two same-frame localizations at one y (zero height): never connectable.
        smld = make_test_smld([make_emitter(5.0, 5.0, 1), make_emitter(5.05, 5.0, 1)];
                              n_frames = 1)
        combined, info = frameconnect(smld)
        @test info.n_combined == 2
    end

    @testset "links between localizations that compete" begin
        # Four localizations, one in each of frames 1 and 3 and two in frame 2: at most one of
        # the two is linked on, and never two of one frame.
        em = [make_emitter(5.0, 5.0, 1; σ_pos = 0.01), make_emitter(5.002, 5.0, 2; σ_pos = 0.01),
              make_emitter(5.03, 5.0, 2; σ_pos = 0.01), make_emitter(5.001, 5.0, 3; σ_pos = 0.01)]
        _, info = frameconnect(make_test_smld(em; n_frames = 10))
        track = [e.track_id for e in info.connected.emitters]
        @test track[1] == track[2] == track[4]
        @test track[3] != track[1]
        @test info.n_tracks == 2
    end

    @testset "the linking is type stable for $T" for T in (Float32, Float64)
        em = [Emitter2DFit{T}(5.0, 5.0, 1000.0, 10.0, 0.01, 0.01, 0.0, 30.0, 3.0, f, 1, 1, f) for f in 1:3]
        smld = BasicSMLD(em, IdealCamera(1:128, 1:128, 0.1), 3, 1, Dict{String,Any}())
        track, gaps, scale = @inferred SMLMFrameConnection.linklocalizations(
            smld, FrameConnectConfig(), 3)
        @test track isa Vector{Int} && gaps isa Vector{Float64} && scale isa Float64
    end

    @testset "gaps the recording is too short for" begin
        em = [make_emitter(5.0, 5.0, f; σ_pos = 0.01) for f in (1, 4, 7)]
        _, info = frameconnect(make_test_smld(em; n_frames = 7), max_frame_gap = 80)
        @test info.n_tracks == 1
        @test length(info.gap_probabilities) == 6 && sum(info.gap_probabilities) <= 1
        @test frameconnect(make_test_smld(em; n_frames = 7), max_frame_gap = typemax(Int))[2].n_tracks == 1
        _, info = frameconnect(make_test_smld(em; n_frames = 7), max_frame_gap = 0)
        @test info.n_tracks == 3 && isempty(info.gap_probabilities)
        # Two localizations bridge a gap of 6 frames; no link spans it.
        em = [make_emitter(5.0, 5.0, 1; σ_pos = 0.01), make_emitter(5.09, 5.0, 4; σ_pos = 0.01),
              make_emitter(5.0, 5.0, 7; σ_pos = 0.01)]
        _, info = frameconnect(make_test_smld(em; n_frames = 100))
        track = [e.track_id for e in info.connected.emitters]
        @test track[1] != track[3]
    end
end

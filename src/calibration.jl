# Uncertainty calibration for frame-connected tracks.
#
# Analyzes frame-to-frame jitter within connected tracks to estimate motion
# variance (σ_motion²) and CRLB scale factor (k²), then applies corrected
# uncertainties: Σ_corrected = σ_motion² I + k² Σ_CRLB

# A localization with a reported σ_x or σ_y above this (µm) is a failed fit: 0.1 µm is close to
# the width of the image of a single emitter, the error of locating it from one photon. Its
# reported uncertainty says nothing about its error, and its chi² near 0 passes the cut
# below. It is left out by this fixed limit, not by weighting or by comparison with the other
# localizations: where a motion term dominates, one such pair pulls the slope like tens of
# ordinary pairs, and a limit taken from the data loses the dim localizations of a mixture.
const _CAL_MAX_SIGMA = 0.1
# Pairs whose chi² under the current fit exceeds the chi²(2) 99.7% point are left out
# of the fit as mismatches.
const _CAL_CHI2_CUT = -2 * log(0.003)
# The cut statistic is S = dᵀ S_pair⁻¹ d with the full pair covariance S_pair (x–y term
# included). Whitened, d = L·w with w ~ N(0, I) and S = |w|², so
# E[d dᵀ | S ≤ c] = L·E[w wᵀ | S ≤ c]·Lᵀ = g(c)·S_pair, with
# g(c) = E[S | S ≤ c] / 2 = 1 - (c/2)·e^(-c/2) / (1 - e^(-c/2)) for S ~ chi²(2).
# Dividing the truncated per-axis mean square by g(c) makes it an unbiased estimate of
# the per-axis pair variance again, whatever the correlation.
const _CAL_TRUNC_FACTOR = 1 - (_CAL_CHI2_CUT / 2) * exp(-_CAL_CHI2_CUT / 2) /
                              (1 - exp(-_CAL_CHI2_CUT / 2))
const _CAL_MAX_ITER = 100
# The fitted slope B = k² is used only when B ≥ this many standard errors.
const _CAL_MIN_SLOPE_SIGNIF = 3.0
# Fewest frame-to-frame pairs a calibration is applied from (after the cut).
const _CAL_MIN_PAIRS = 100
# The signs of molecules that move (see _moving_warning): a scale k of _CAL_MOVING_K or more
# from tracks of which more than half hold one localization, or of _CAL_MOVING_K_ALONE or
# more from any tracks. On SMLMSim data with mostly one-localization tracks, diffusing
# molecules gave k from 1.97 to 3.1, and immobile molecules at most 1.05 when their reported
# precision was right and at most 1.66 when it was 1.6 times too small. With a max_sigma_dist
# of 20 or 50 diffusing molecules can keep longer tracks. Their k was then 4 to 9, or near 1
# with the movement in σ_motion instead, which gives no warning; immobile molecules gave at
# most 2.63, with a reported precision 3 times too small.
const _CAL_MOVING_K = 1.75
const _CAL_MOVING_K_ALONE = 3.0
# Reported precisions whose range is at most this fraction of the largest are one value:
# equal to within rounding.
const _CAL_EQUAL_REL = 1e-12
# The bins reported for diagnostic plots: at most _CAL_MAX_BINS, of at least _CAL_BIN_PAIRS.
const _CAL_MAX_BINS = 20
const _CAL_BIN_PAIRS = 10

# chi² of a pair difference (dx, dy) under the pair covariance [sxx sxy; sxy syy] with
# determinant `det` (given, computed without cancellation); it is chi²(2) when that
# covariance is right. Written as dx²/sxx + (dy - (sxy/sxx)·dx)²·sxx/det, a sum of
# squares. Inf when the covariance is not positive definite: the cut then leaves the
# pair out.
function _pair_chi2(dx, dy, sxx, syy, sxy, det)
    (sxx > 0 && syy > 0 && det > 0) || return Inf
    return dx^2 / sxx + sxx * (dy - (sxy / sxx) * dx)^2 / det
end

# Pairs kept by the cut: chi² under the model covariance A·I + B·(Σ₁ + Σ₂), whose
# determinant A² + A·B·(vx + vy) + B²·det(Σ₁ + Σ₂) is a sum of non-negative terms (A ≥ 0).
function _cut_keep(dx, dy, vx, vy, cxy, dS, A::Float64, B::Float64)
    keep = falses(length(dx))
    @inbounds for i in eachindex(dx)
        detC = A^2 + A * B * (vx[i] + vy[i]) + B^2 * dS[i]
        keep[i] = _pair_chi2(dx[i], dy[i], A + B * vx[i], A + B * vy[i], B * cxy[i], detC) <=
                  _CAL_CHI2_CUT
    end
    return keep
end

# Variance the fit (A, B) predicts for a pair of reported variance `r`. A negative intercept
# can make it small or negative at the lowest reported values; it is floored at half the
# slope term there. (With B ≤ 0 the cut keeps only pairs whose prediction is positive.)
_cal_predicted(A, B, r) = B > 0 ? max(A + B * r, 0.5 * B * r) : A + B * r

# Variance of the sum of the pairs' terms `u`. Two pairs that share a localization
# (`shares[i]`: pair i with pair i - 1) are correlated; all others are independent.
function _pair_sum_var(u, shares)
    shared = sum(u[i-1] * u[i] for i in eachindex(u) if shares[i]; init = 0.0)
    return sum(abs2, u) + 2 * max(shared, 0.0)
end

# Weighted least squares of `observed` on `reported` over the pairs in `keep`. Each pair is
# weighted by 1/v², with v the variance the current fit (A, B) predicts for it: a pair's
# (dx² + dy²)/2 is v·chi²(2)/2, whose variance is v². The pairs are fitted one by one, not
# grouped by reported value first, so no group edge depends on a few extreme values.
# `fixA` or `fixB` holds that parameter at the given value and fits the other alone (the
# refits of a determined free fit whose bound binds). Standard errors are from the scatter
# about the line and count the correlation of pairs that share a localization.
# Returns a NamedTuple, or a String naming why no fit was possible.
function _pair_wls(reported, observed, keep, shares, A, B;
                   fixA::Union{Nothing,Float64} = nothing,
                   fixB::Union{Nothing,Float64} = nothing)
    x, y = reported, observed
    n = count(keep)
    # Only a trial fit far from the data empties the cut: a range of reported uncertainties
    # too narrow to fix the slope (or displacements that are all zero).
    n < 3 && return "Motion and CRLB scale not separable ($n pairs near the trial fit)"
    x_min, x_max = extrema(@view x[keep])
    x_max - x_min > _CAL_EQUAL_REL * x_max || return "Reported uncertainties do not vary"
    w = [keep[i] ? 1 / _cal_predicted(A, B, x[i])^2 : 0.0 for i in eachindex(x)]
    sw = sum(w)
    # uA, uB: change of A and B per unit change of each pair's observed value.
    if fixA === nothing && fixB === nothing
        # Centered at the weighted mean: the normal equations of (1, x) cancel when the
        # reported precisions barely vary.
        xbar, ybar = sum(w .* x) / sw, sum(w .* y) / sw
        uB = w .* (x .- xbar) ./ sum(w .* (x .- xbar) .^ 2)
        uA = w ./ sw .- xbar .* uB
        Bfit = sum(uB .* (y .- ybar))
        Afit = ybar - Bfit * xbar
    elseif fixA !== nothing
        uA, uB = zero(w), w .* x ./ sum(w .* x .^ 2)
        Afit, Bfit = fixA, sum(uB .* (y .- fixA))
    else
        uA, uB = w ./ sw, zero(w)
        Afit, Bfit = sum(uA .* (y .- fixB .* x)), fixB
    end
    r = y .- (Afit .+ Bfit .* x)
    return (A = Afit, B = Bfit, A_sigma = sqrt(_pair_sum_var(uA .* r, shares)),
            B_sigma = sqrt(_pair_sum_var(uB .* r, shares)), n_used = n)
end

# The fitted pairs in bins of about equal numbers of pairs, in order of reported value, for
# diagnostic plots; the fit does not use them. Equal values share a bin. Also the R² of the
# bin means about the line A + B·x, each weighted by its pairs' predicted variances.
function _calibration_bins(reported, observed, keep, A, B)
    order = sort(findall(keep); by = i -> reported[i])
    n = length(order)
    x = reported[order]
    size = max(_CAL_BIN_PAIRS, cld(n, _CAL_MAX_BINS))
    starts = [1]
    while true
        k = starts[end] + size - 1                          # last pair of a full bin
        k = k < n ? searchsortedlast(x, x[k]) + 1 : n + 1   # the next larger value
        n + 1 - k >= _CAL_BIN_PAIRS || break
        push!(starts, k)
    end
    bins = [order[a:b-1] for (a, b) in zip(starts, [starts[2:end]; n + 1])]
    centers = [mean(@view reported[m]) for m in bins]
    means = [mean(@view observed[m]) for m in bins]
    w = [length(m) / mean(_cal_predicted(A, B, reported[i])^2 for i in m) for m in bins]
    ss_tot = sum(w .* (means .- sum(w .* means) / sum(w)) .^ 2)
    ss_res = sum(w .* (means .- (A .+ B .* centers)) .^ 2)
    return (centers = centers, observed = means, counts = length.(bins),
            r_squared = ss_tot > 0 ? 1 - ss_res / ss_tot : NaN)
end

# The text of the warning for a calibration that molecules in motion can explain, or "".
# Frame connection links a localization to the next only within a few times their
# uncertainties. A molecule that moves farther than that between two frames is split over
# many tracks, often of one localization, and the links that remain are its shortest steps:
# they are larger than the reported uncertainties allow, and the fit reads them as a scale k
# far above 1. `track_lengths` are the numbers of localizations per track.
function _moving_warning(k_scale, track_lengths)
    single = count(==(1), track_lengths) / length(track_lengths)
    (k_scale >= _CAL_MOVING_K && single > 0.5) || k_scale >= _CAL_MOVING_K_ALONE || return ""
    k = round(k_scale, digits = 1)
    return "The molecules may be moving: the calibration scales the reported uncertainties " *
           "by $k, and $(round(Int, 100 * single))% of the tracks hold one localization. " *
           "Frame connection is for molecules that stay in place. It splits the path of a " *
           "moving molecule into many tracks, and the calibration then measures the movement, " *
           "not the precision. If the molecules do not move, their reported uncertainties are " *
           "about $k times too small"
end

# Iterate cut, truncation-corrected fit, and weights from (A, B) to a fixed
# point; `fixA`/`fixB` as in `_pair_wls`. `dx`, `dy` are the pair differences, `vx`,
# `vy`, `cxy` the sums of the pair's reported variances and covariances, `dS` the
# determinant of that sum (_pair_cov_det). Returns (fit, keep, converged).
function _iterate_calibration(reported, observed, shares, dx, dy, vx, vy, cxy, dS, A, B;
                              fixA = nothing, fixB = nothing)
    fit = "No calibration fit was attempted"
    keep = trues(length(reported))
    converged = false
    for _ in 1:_CAL_MAX_ITER
        # The cut uses the pair's full model covariance A·I + B·(Σ₁ + Σ₂), x–y term
        # included: only then is its statistic chi²(2) and the truncation factor right.
        # A trial A < 0 (σ_motion² < 0, outside the model) enters the cut as 0: with a
        # strongly correlated Σ, A·I + B·Σ is not positive definite for any A below
        # -B·λ_min(Σ), and every such pair would be cut. Its determinant,
        # A² + A·B·(vx + vy) + B²·det(Σ₁ + Σ₂), is a sum of non-negative terms.
        Ac = max(A, 0.0)
        keep = _cut_keep(dx, dy, vx, vy, cxy, dS, Ac, B)
        fit = _pair_wls(reported, observed, keep, shares, A, B; fixA = fixA, fixB = fixB)
        fit isa String && break
        done = abs(fit.B - B) <= 1e-6 * max(1.0, abs(B)) &&
               abs(fit.A - A) <= 1e-6 * max(1.0, mean(reported))
        A, B = fit.A, fit.B
        converged = done
        done && break
    end
    return fit, keep, converged
end

"""
    analyze_calibration(smld::BasicSMLD, config::CalibrationConfig) -> CalibrationResult

Analyze frame-to-frame jitter in connected tracks to estimate uncertainty
calibration parameters.

Collects consecutive-frame pairs within each track, computes observed positional
variance vs CRLB variance, and fits the model: `observed_var = A + B * CRLB_var`
using weighted least squares over the pairs. `A = 2σ_motion²` (both localizations of a
pair carry motion jitter) and `B = k²`. Pairs whose chi² under the current fit (with the
pair's full covariance, σ_xy included) exceeds the chi²(2) 99.7% point are left out as
mismatches; the observed variances are corrected for the pairs the cut removes, and the fit
iterates to convergence. The bins in the result are for diagnostic plots; the fit does not
use them.

Pairs with a localization that reports σ_x or σ_y above 0.1 μm are not used: an uncertainty
near the width of a single emitter's image marks a failed fit.

The fit is applied only when it separates the two terms: slope positive and at least 3
standard errors. A determined fit whose bound binds (A < 0, or B < 1 with
`clamp_k_to_one`) is refit with that parameter held at its bound.

Falls back gracefully (returns `calibration_applied=false`, with the reason in `warning`)
if fewer than 100 such pairs are available, the reported precisions are one
value (their range is at most 1e-12 of the largest), the fit cannot separate the two terms
(a narrow range of reported precisions, or a dominant motion term), or fewer than 100
pairs remain in the applied fit after the cut.

Logs a warning, and puts the same text in `warning`, when the applied fit gives k ≥ 1.75 and
more than half of the tracks hold one localization, or k ≥ 3: the signs of molecules that
move, which frame connection does not handle. The fit is applied all the same.
"""
function analyze_calibration(smld::BasicSMLD{T,E},
                             config::CalibrationConfig) where {T, E<:SMLMData.AbstractEmitter}
    emitters = smld.emitters
    n = length(emitters)

    # Group emitters by track_id
    track_map = Dict{Int, Vector{Int}}()
    for i in 1:n
        tid = emitters[i].track_id
        tid == 0 && continue
        if haskey(track_map, tid)
            push!(track_map[tid], i)
        else
            track_map[tid] = [i]
        end
    end

    # Collect frame-to-frame pairs and frame shifts
    dx_vec = Float64[]
    dy_vec = Float64[]
    var_x_vec = Float64[]  # sum of CRLB variances for pair
    var_y_vec = Float64[]
    cov_xy_vec = Float64[]  # sum of CRLB covariances σ_xy for pair
    det_vec = Float64[]     # determinant of the pair's summed CRLB covariance
    shares_vec = Bool[]     # the pair shares a localization with the pair before it
    n_failed = 0            # pairs left out for a failed fit
    n_tracks_used = 0
    frame_shifts = Dict{Int, Vector{NTuple{2,Float64}}}()

    for (tid, indices) in track_map
        length(indices) < 2 && continue

        # Sort by frame within track
        sorted = sort(indices, by=i -> emitters[i].frame)
        n_before = length(dx_vec)
        last_pair = 0   # j of the track's last pair used

        for j in 1:(length(sorted) - 1)
            i1, i2 = sorted[j], sorted[j+1]
            e1, e2 = emitters[i1], emitters[i2]

            # Only consecutive frames in same dataset
            e1.dataset != e2.dataset && continue
            abs(e2.frame - e1.frame) != 1 && continue
            if max(e1.σ_x, e1.σ_y, e2.σ_x, e2.σ_y) > _CAL_MAX_SIGMA
                n_failed += 1
                continue
            end

            # Each field promoted to Float64 before any arithmetic: squares and sums
            # formed in Float32 can turn two positive-definite covariances into a pair
            # covariance that is not.
            dx = Float64(e2.x) - Float64(e1.x)
            dy = Float64(e2.y) - Float64(e1.y)
            vx = Float64(e1.σ_x)^2 + Float64(e2.σ_x)^2
            vy = Float64(e1.σ_y)^2 + Float64(e2.σ_y)^2
            cxy = Float64(e1.σ_xy) + Float64(e2.σ_xy)

            push!(shares_vec, last_pair > 0 && last_pair == j - 1)
            last_pair = j
            push!(dx_vec, dx)
            push!(dy_vec, dy)
            push!(var_x_vec, vx)
            push!(var_y_vec, vy)
            push!(cov_xy_vec, cxy)
            push!(det_vec, _pair_cov_det(e1.σ_x, e1.σ_y, e1.σ_xy, e2.σ_x, e2.σ_y, e2.σ_xy))

            # Store frame shifts for jitter diagnostic
            ds = e1.dataset
            shift = (dx, dy)
            if haskey(frame_shifts, ds)
                push!(frame_shifts[ds], shift)
            else
                frame_shifts[ds] = [shift]
            end
        end

        length(dx_vec) > n_before && (n_tracks_used += 1)
    end

    # The track filter is deprecated and ignored (see CalibrationConfig): it dropped tracks
    # by their chi² under the uncalibrated CRLB, which are the tracks that show k > 1, and
    # biased k_scale toward 1 (true k 1.5 gave 1.05). The fit's own cut leaves out
    # mismatched pairs. Warned before any return, so small data hear it too.
    config.filter_high_chi2 && @warn "CalibrationConfig(filter_high_chi2 = true) is " *
        "deprecated and ignored: dropping tracks by their uncalibrated chi² biased " *
        "k_scale toward 1. The fit already leaves out mismatched pairs." maxlog = 1

    n_pairs = length(dx_vec)
    mean_chi2 = n_pairs > 0 ?
        mean(_pair_chi2.(dx_vec, dy_vec, var_x_vec, var_y_vec, cov_xy_vec, det_vec)) : NaN

    # Fallback: not enough data
    if n_pairs < _CAL_MIN_PAIRS
        return _fallback_result(mean_chi2, n_pairs, n_tracks_used, frame_shifts,
                                "Too few frame-to-frame pairs ($n_pairs < $_CAL_MIN_PAIRS)" *
                                (n_failed == 0 ? "" : "; $n_failed left out for an " *
                                 "uncertainty above $_CAL_MAX_SIGMA μm"))
    end

    # Model, per axis, for the difference of two consecutive localizations of one
    # emitter: Var(Δx) = A + B·(σ_x1² + σ_x2²). Each localization carries its own
    # motion jitter, so the intercept is A = 2·σ_motion²; the slope is B = k².
    #
    # Fit robustly to mismatched pairs (double fits, wrong links) without biasing the
    # scale: a pair is left out when its chi² under the CURRENT fit exceeds the
    # chi²(2) 99.7% point, the observed variances are divided by the factor the
    # truncation removes, and the fit repeats until it settles. A fixed cut on the
    # uncalibrated chi² (the earlier method) removes exactly the large pairs that
    # carry the excess when the CRLB is too small, and biases k toward 1.
    vx_nm2 = var_x_vec .* 1e6
    vy_nm2 = var_y_vec .* 1e6
    cxy_nm2 = cov_xy_vec .* 1e6
    det_nm4 = det_vec .* 1e12
    dx_nm = dx_vec .* 1e3
    dy_nm = dy_vec .* 1e3
    reported_all = ((var_x_vec .+ var_y_vec) ./ 2) .* 1e6
    observed_all = (((dx_vec .^ 2 .+ dy_vec .^ 2) ./ 2) .* 1e6) ./ _CAL_TRUNC_FACTOR

    # Start from the median: with A = 0, chi²/B is chi²(2), whose median is 2·log(2).
    z_raw = _pair_chi2.(dx_nm, dy_nm, vx_nm2, vy_nm2, cxy_nm2, det_nm4)
    A = 0.0
    B = median(z_raw) / (2 * log(2))

    iter(A0, B0; kw...) = _iterate_calibration(reported_all, observed_all, shares_vec,
                                               dx_nm, dy_nm, vx_nm2, vy_nm2, cxy_nm2,
                                               det_nm4, A0, B0; kw...)
    fallback(msg, n) = _fallback_result(mean_chi2, n, n_tracks_used, frame_shifts, msg)
    too_few(n) = "Too few pairs in the fit after the chi² cut ($n < $_CAL_MIN_PAIRS)"

    fit, keep, converged = iter(A, B)
    # No fit when the reported precisions are one value.
    fit isa String && return fallback(fit, count(keep))
    free = fit   # reported as A, B, errors, R² and the bins
    bins = _calibration_bins(reported_all, observed_all, keep, free.A, free.B)

    # The free fit separates a motion term from the CRLB scale only when its slope is
    # positive and determined (B > 0, B ≥ 3 standard errors). When it is not,
    # the reported precisions span too narrow a range to tell the two terms apart, or a
    # motion term dominates and the observed variance barely changes with the CRLB: the
    # calibration falls back rather than apply an undetermined split.
    determined = free.B > 0 && free.B >= _CAL_MIN_SLOPE_SIGNIF * free.B_sigma
    determined || return fallback("Motion and CRLB scale not separable (free fit: B = " *
        "$(round(free.B, sigdigits=3)) ± $(round(free.B_sigma, sigdigits=3)))", free.n_used)
    # A determined free fit with A < 0 refits the scale alone: the bound σ_motion² ≥ 0
    # binds, and keeping the slope fitted jointly with the negative intercept moves the
    # applied variance away from the data.
    if fit.A < 0
        fit, keep, conv = iter(0.0, fit.B; fixA = 0.0)
        converged &= conv
        fit isa String && return fallback("Refit with σ_motion = 0: $fit", count(keep))
    end
    if config.clamp_k_to_one && fit.B < 1
        fit, keep, conv = iter(max(fit.A, 0.0), 1.0; fixB = 1.0)
        converged &= conv
        fit isa String && return fallback("Refit with k = 1: $fit", count(keep))
        if fit.A < 0   # both bounds bind: the CRLB as reported, no motion term
            fit = merge(fit, (A = 0.0, A_sigma = 0.0))
        end
    end
    # Every refit runs its own cut: the applied fit, not only the free one, must use
    # enough pairs (kept by its cut).
    n_pairs = fit.n_used
    n_pairs < _CAL_MIN_PAIRS && return fallback(too_few(n_pairs), n_pairs)
    # Applied: within the bounds (A ≥ 0; B ≥ 1 with the clamp). Fit was in nm².
    A_applied, B_applied = fit.A, fit.B
    sigma_motion_nm = sqrt(A_applied / 2)   # A is the pair intercept 2·σ_motion²
    k_scale = sqrt(B_applied)                # B is k²

    warnings = String[]
    converged || push!(warnings, "Calibration fit did not converge in $(_CAL_MAX_ITER) " *
                                 "iterations; the last fit was applied")
    moving = _moving_warning(k_scale, length.(values(track_map)))
    if !isempty(moving)
        @warn "frameconnect calibration: $moving."
        push!(warnings, moving)
    end

    # Reported fit: the free two-parameter fit (A, B, errors, R², bins), so the line
    # A + B·x goes through the stored bins. Converted from nm² to μm².
    (; A, B, A_sigma, B_sigma) = free

    return CalibrationResult(
        sigma_motion_nm, k_scale,
        A * 1e-6, B, A_sigma * 1e-6, B_sigma, bins.r_squared, mean_chi2,
        n_pairs, n_tracks_used, 0,   # n_tracks_filtered: the track filter is ignored
        bins.centers .* 1e-6, bins.observed .* 1e-6, bins.counts, frame_shifts,
        true, join(warnings, "; "),
        A_applied * 1e-6, B_applied
    )
end

"""
    apply_calibration(smld::BasicSMLD, result::CalibrationResult) -> BasicSMLD

Apply calibrated uncertainties to emitters. Returns a new SMLD with corrected
covariance: `Σ_corrected = σ_motion² I + k² Σ_CRLB`.

Only modifies σ_x, σ_y, σ_xy. Positions and other fields are unchanged.
"""
function apply_calibration(smld::BasicSMLD{T,E},
                           result::CalibrationResult) where {T, E<:SMLMData.AbstractEmitter}
    !result.calibration_applied && return smld

    sigma_motion_sq = (result.sigma_motion_nm / 1000)^2  # nm to μm, then squared
    k_sq = result.k_scale^2

    emitters = smld.emitters
    ET = typeof(first(emitters).x)
    new_emitters = Vector{SMLMData.Emitter2DFit{ET}}(undef, length(emitters))

    for i in eachindex(emitters)
        e = emitters[i]
        # Σ_corrected = σ_motion² I + k² Σ_CRLB
        # In Float64 (squares of tiny Float32 values underflow), then rounded to ET. A
        # positive-definite input stays positive definite: _round_cov keeps it so through
        # the rounding. Other input (only reachable by calling this directly;
        # frameconnect refuses it) is converted as computed.
        sx = sqrt(sigma_motion_sq + k_sq * Float64(e.σ_x)^2)
        sy = sqrt(sigma_motion_sq + k_sq * Float64(e.σ_y)^2)
        sxy = k_sq * Float64(e.σ_xy)
        new_σx, new_σy, new_σxy = _cov_det(e.σ_x, e.σ_y, e.σ_xy) > 0 ?
            _round_cov(ET, sx, sy, sxy) : (ET(sx), ET(sy), ET(sxy))

        new_emitters[i] = SMLMData.Emitter2DFit{ET}(
            e.x, e.y, e.photons, e.bg,
            new_σx, new_σy, new_σxy,
            e.σ_photons, e.σ_bg,
            e.frame, e.dataset, e.track_id, e.id
        )
    end

    return BasicSMLD(new_emitters, smld.camera, smld.n_frames,
                     smld.n_datasets, copy(smld.metadata))
end

function _fallback_result(mean_chi2, n_pairs, n_tracks_used, frame_shifts, warning)
    return CalibrationResult(
        0.0, 1.0,               # sigma_motion_nm, k_scale
        0.0, 1.0, 0.0, 0.0,    # A, B, A_sigma, B_sigma
        0.0, mean_chi2,         # r_squared, mean_chi2
        n_pairs, n_tracks_used, 0,   # n_tracks_filtered: the track filter is ignored
        Float64[], Float64[], Int[],   # bin_centers, bin_observed, bin_counts
        frame_shifts,
        false, warning,
        0.0, 1.0                # A_applied, B_applied: no correction
    )
end

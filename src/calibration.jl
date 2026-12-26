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
# Reported precisions whose range is at most this fraction of the largest are one value:
# equal to within rounding.
const _CAL_EQUAL_REL = 1e-12
# From this share of steps beyond the distance limit of the links on, weighted as in the fit, the
# result says so. In simulations with 2 to 7 nm of motion and precisions of 0.7 to 13 nm k was up
# to 1.08 times too large below it and the motion term 3% too small; at 18%, 1.5 times and 14%.
const _CAL_MAX_BEYOND = 0.05
# The result says that the model does not hold in two cases. First, the fit is made again without the
# pairs that report less than this share of the variance of the median track (half its σ), such as
# those of a bead, which weigh most: the slope then changes the scale by this much or more, and by 3
# standard errors. In 336 simulations with 1 or 3 beads of 0.3 to 2 nm on a sample that shakes by 0
# to 15 nm, 131 gave a scale 1.1 to 2.6 for 1. The fit without the beads gave 0.97 to 1.07, and this
# check or the distance limit told of all but 8 of them, of 1.2 at most. It told of none of the 165
# where the scale was right.
const _CAL_PRECISE = 0.25
const _CAL_MAX_SCALE_CHANGE = 0.05
# Second, the bins lie this far from the fitted line (rms, relative, what chance gives taken off):
# datasets with uncertainties wrong by factors 1.2 apart or more put them 9 to 17% off. The
# uncertainties of real fits hold to a few percent only: 0 to 7%, where the scale is right.
const _CAL_MAX_OFF_LINE = 0.1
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

# The same from what the model says of the pairs, not from their scatter: a pair of variance v
# per axis has a mean square of variance v², and two pairs that share a localization of variance
# s have mean squares of covariance s².
function _pair_sum_var_model(weight, v, s, shares)
    shared = sum(weight[i-1] * weight[i] * s[i]^2 for i in eachindex(v) if shares[i]; init = 0.0)
    return sum((weight .* v) .^ 2) + 2 * max(shared, 0.0)
end

# Weighted least squares of `observed` on `reported` over the pairs in `keep`. Each pair is
# weighted by 1/v², with v the variance the current fit (A, B) predicts for it: a pair's
# (dx² + dy²)/2 is v·chi²(2)/2, whose variance is v². The pairs are fitted one by one, not
# grouped by reported value first, so no group edge depends on a few extreme values.
# `fixA` or `fixB` holds that parameter at the given value and fits the other alone (the
# refits of a determined free fit whose bound binds). Standard errors are the larger of two:
# from the scatter about the line, and from the model. The scatter alone misses a few pairs that
# decide the slope by themselves: the line goes through them. Both count the correlation of pairs
# that share a localization; `leading` is the reported variance of each pair's first one.
# Returns a NamedTuple, or a String naming why no fit was possible.
function _pair_wls(reported, observed, keep, shares, leading, A, B;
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
    v = [keep[i] ? _cal_predicted(A, B, x[i]) : 0.0 for i in eachindex(x)]
    s = [keep[i] ? _cal_predicted(A / 2, B, leading[i]) : 0.0 for i in eachindex(x)]
    err(u) = sqrt(max(_pair_sum_var(u .* r, shares), _pair_sum_var_model(u, v, s, shares)))
    return (A = Afit, B = Bfit, A_sigma = err(uA), B_sigma = err(uB), n_used = n)
end

# The fitted pairs in bins of about equal numbers of pairs, in order of reported value, for
# diagnostic plots and `_off_line`; the fit does not use them. Equal values share a bin. Also the R² of the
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

# `result` with `text` added to its warning.
function _with_warning(result::CalibrationResult, text::String)
    isempty(text) && return result
    joined = isempty(result.warning) ? text : result.warning * "; " * text
    return CalibrationResult((f == :warning ? joined : getfield(result, f)
                              for f in fieldnames(CalibrationResult))...)
end

# How far the bins lie from the line of `fit`, relative, rms over the pairs. By chance a bin of n
# pairs lies 1/√n off; that is taken off, and the result is 0 where chance can explain it.
function _off_line(bins, fit)
    off2 = @. bins.counts * (bins.observed / (fit.A + fit.B * bins.centers) - 1)^2
    excess = sum(off2) - length(off2)
    return excess >= 2 * length(off2) ? sqrt(excess / sum(bins.counts)) : 0.0
end

# The scale of a free fit without the most precise pairs (see `_CAL_PRECISE`); NaN where there are none
# or it agrees with the scale of the free fit `fit` of all pairs. `typical` is the reported variance of
# the median track; the other arguments are those of `_iterate_calibration`.
function _scale_without_precise(typical, fit, reported, observed, shares, columns...)
    rest = reported .>= _CAL_PRECISE * typical
    (all(rest) || count(rest) < _CAL_MIN_PAIRS) && return NaN
    shares = [shares[i] && rest[i-1] for i in eachindex(rest) if rest[i]]
    other, _, _ = _iterate_calibration(reported[rest], observed[rest], shares,
                                       (c[rest] for c in columns)..., max(fit.A, 0.0), fit.B)
    other isa String && return NaN
    scale = sqrt(max(other.B, 0.0))
    differs = abs(scale / sqrt(fit.B) - 1) >= _CAL_MAX_SCALE_CHANGE &&
              abs(other.B - fit.B) >= 3 * other.B_sigma
    return differs ? scale : NaN
end

# Iterate cut, truncation-corrected fit, and weights from (A, B) to a fixed
# point; `fixA`/`fixB` as in `_pair_wls`. `dx`, `dy` are the pair differences, `vx`,
# `vy`, `cxy` the sums of the pair's reported variances and covariances, `dS` the
# determinant of that sum (_pair_cov_det). Returns (fit, keep, converged).
function _iterate_calibration(reported, observed, shares, leading, dx, dy, vx, vy, cxy, dS, A, B;
                              fixA = nothing, fixB = nothing)
    fit = "No calibration fit was attempted"
    keep = trues(length(reported))
    converged = false
    past = NTuple{2,Float64}[]
    tol_A = 1e-6 * max(1.0, mean(reported))
    for _ in 1:_CAL_MAX_ITER
        # The cut uses the pair's full model covariance A·I + B·(Σ₁ + Σ₂), x–y term
        # included: only then is its statistic chi²(2) and the truncation factor right.
        # A trial A < 0 (σ_motion² < 0, outside the model) enters the cut as 0: with a
        # strongly correlated Σ, A·I + B·Σ is not positive definite for any A below
        # -B·λ_min(Σ), and every such pair would be cut. Its determinant,
        # A² + A·B·(vx + vy) + B²·det(Σ₁ + Σ₂), is a sum of non-negative terms.
        Ac = max(A, 0.0)
        keep = _cut_keep(dx, dy, vx, vy, cxy, dS, Ac, B)
        fit = _pair_wls(reported, observed, keep, shares, leading, A, B; fixA = fixA, fixB = fixB)
        fit isa String && break
        # Settled: back at the last fit, or at an earlier one, when pairs at the edge of the cut
        # go in and out of it in turn. Any fit of such a round is as good as the others.
        push!(past, (A, B))
        done = any(p -> abs(fit.B - p[2]) <= 1e-6 * max(1.0, abs(p[2])) &&
                        abs(fit.A - p[1]) <= tol_A, past)
        A, B = fit.A, fit.B
        converged = done
        done && break
    end
    return fit, keep, converged
end

"""
    analyze_calibration(smld::BasicSMLD, config::CalibrationConfig;
                        max_sigma_dist = Inf) -> CalibrationResult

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

`max_sigma_dist` is the limit the tracks were linked with: localizations farther apart than that
many times the sum of their mean σ are hardly linked. Where the applied fit puts 5% of the steps
or more beyond it (weighted as in the fit), as on a sample that shakes by more than the reported
uncertainties, `warning` says so and asks for a larger limit: the longest distances are not in the
fit, so the motion term comes out too small, and `k_scale` too large or too small. `warning` also
says when the most precise localizations decide the fit (without them its scale differs by 5% or
more), as those of a bead do on a sample that shakes, and when the bins lie 10% or more off the
fitted line, as where datasets have uncertainties that are wrong by different factors.

Falls back gracefully (returns `calibration_applied=false`, with the reason in `warning`)
if fewer than 100 such pairs are available, the reported precisions are one
value (their range is at most 1e-12 of the largest), the fit cannot separate the two terms
(a narrow range of reported precisions, or a dominant motion term), or fewer than 100
pairs remain in the applied fit after the cut.
"""
function analyze_calibration(smld::BasicSMLD{T,E}, config::CalibrationConfig;
                             max_sigma_dist::Real = Inf) where {T, E<:SMLMData.AbstractEmitter}
    emitters = smld.emitters
    n = length(emitters)

    # Group emitters by track. Tracks linked elsewhere may use the same ID in each dataset.
    track_map = Dict{Tuple{Int,Int}, Vector{Int}}()
    for i in 1:n
        emitters[i].track_id == 0 && continue
        tid = (emitters[i].dataset, emitters[i].track_id)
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
    limit_vec = Float64[]   # distance up to which the pair could be linked
    leading_vec = Float64[]   # reported variance of the pair's first localization, mean of x and y
    shares_vec = Bool[]     # the pair shares a localization with the pair before it
    first_pairs = Int[]     # the first pair of each track
    n_failed = 0            # pairs left out for a failed fit
    frame_shifts = Dict{Int, Vector{NTuple{2,Float64}}}()

    for indices in values(track_map)
        length(indices) < 2 && continue

        # Sort by frame within track
        sorted = sort(indices, by=i -> emitters[i].frame)
        n_before = length(dx_vec)
        last_pair = 0   # j of the track's last pair used

        for j in 1:(length(sorted) - 1)
            i1, i2 = sorted[j], sorted[j+1]
            e1, e2 = emitters[i1], emitters[i2]

            # Only consecutive frames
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
            push!(limit_vec, max_sigma_dist * (Float64(e1.σ_x) + Float64(e1.σ_y) +
                                               Float64(e2.σ_x) + Float64(e2.σ_y)) / 2)
            push!(leading_vec, (Float64(e1.σ_x)^2 + Float64(e1.σ_y)^2) / 2)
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

        length(dx_vec) > n_before && push!(first_pairs, n_before + 1)
    end

    n_tracks_used = length(first_pairs)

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
    leading_nm2 = leading_vec .* 1e6
    dx_nm = dx_vec .* 1e3
    dy_nm = dy_vec .* 1e3
    reported_all = ((var_x_vec .+ var_y_vec) ./ 2) .* 1e6
    observed_all = (((dx_vec .^ 2 .+ dy_vec .^ 2) ./ 2) .* 1e6) ./ _CAL_TRUNC_FACTOR

    # Start from the median: with A = 0, chi²/B is chi²(2), whose median is 2·log(2).
    z_raw = _pair_chi2.(dx_nm, dy_nm, vx_nm2, vy_nm2, cxy_nm2, det_nm4)
    A = 0.0
    B = median(z_raw) / (2 * log(2))

    iter(A0, B0; kw...) = _iterate_calibration(reported_all, observed_all, shares_vec,
                                               leading_nm2, dx_nm, dy_nm, vx_nm2, vy_nm2, cxy_nm2,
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
    # Under the applied fit a pair is farther apart than its limit l with probability
    # exp(-l²/2v), v its variance per axis, and then hardly linked. Weighted as in the fit
    # (1/v²): a few precise pairs, of a bead, can decide it.
    predicted = A_applied .+ B_applied .* reported_all
    beyond = sum(@. exp(-(1e3 * limit_vec)^2 / 2predicted) / predicted^2) / sum(@. 1 / predicted^2)
    beyond >= _CAL_MAX_BEYOND &&
        push!(warnings, _limit_warning(max_sigma_dist, "k_scale and sigma_motion_nm can be off"))
    signs = String[]
    scale = _scale_without_precise(median(reported_all[first_pairs]), free, reported_all, observed_all,
                                   shares_vec, leading_nm2, dx_nm, dy_nm, vx_nm2, vy_nm2, cxy_nm2, det_nm4)
    isnan(scale) || push!(signs, "without the most precise localizations the fitted scale is " *
                                 "$(round(scale, digits = 2)), not $(round(sqrt(free.B), digits = 2))")
    off_line = _off_line(bins, free)
    off_line >= _CAL_MAX_OFF_LINE && push!(signs, "bins $(round(Int, 100 * off_line))% off the line")
    isempty(signs) ||
        push!(warnings, "The scatter does not grow with the reported variance as fitted (" *
              join(signs, "; ") * "), so k_scale and sigma_motion_nm can be off. On a sample that " *
              "shakes, beads do this: remove them before frame connection. So do datasets whose " *
              "uncertainties are wrong by different factors: connect them in separate calls")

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

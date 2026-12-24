"""
    costmatrix = create_costmatrix(clusterdata::Vector{Matrix{Float64}},
        params::ParamStruct, clusterind::Int64, nframes::Int64,
        base_rho_on::Vector{Float64})

Create a cost matrix for connections between localizations in `clusterdata`.

# Description
The costs associated with connecting/not connecting the localizations in the
input set of data in `clusterdata` are placed in entries of the output matrix
`costmatrix`.  For N localizations in `clusterdata`, the output `costmatrix`
will be an 2Nx2N block matrix.  The NxN blocks are attributed the following
meanings: the upper-left "connection" block corresponds to adding localizations
to existing clusters of other localizations, the bottom-left "birth" block
corresponds to introduction of a new cluster, and the upper-right "death" block
corresponds to preventing admission of any more localizations to a cluster.
The bottom-right "auxillary" block is the transpose of the "connection" block.
Forbidden connections cost `Inf`.

A link and a birth are two explanations of one observation, a localization at this
position in this frame, and both costs are the negative log of its probability density
per unit area:

- link to a localization `Δf` frames earlier at a distance `Δr`:
  `p_miss^(Δf-1) (1-p_miss) exp(-(k_off+k_bleach) Δf) N(Δr; 0, Σ₁+Σ₂)`. The normal density
  `N` is what remains after integrating over the emitter's true position.
- birth: `(1-p_miss)` times the emitters per area that turn on in this frame, or that were
  on before and missed in every frame looked back on, at the emitter density around this
  cluster. Integrating over the new emitter's true position, for a density that is even
  over the localization error, leaves that density unchanged, so the size of the
  localization error does not enter.

A link takes the place of one birth and of the death of the earlier localization, the
probability that its emitter turned off, bleached or was missed in every later frame looked
at, which has no unit. Link and birth are both per area, as in Schodt and Lidke (2021), so
the links do not depend on the unit of length.

`base_rho_on` is a precomputed unit-density on-state density curve of length
`nframes`, shared across all clusters to avoid per-cluster allocation.
"""
function create_costmatrix(clusterdata::Vector{Matrix{Float64}},
    params::ParamStruct, clusterind::Int64, nframes::Int64,
    base_rho_on::Vector{Float64})
    # Extract some entries from clusterdata and params to make the code more
    # readable.
    # Column layout: 1:x 2:y 3:σ_x 4:σ_y 5:σ_xy 6:frame 7:dataset 8:connectID 9:sortindex
    cluster = clusterdata[clusterind]
    x = @view cluster[:, 1]
    y = @view cluster[:, 2]
    x_se = @view cluster[:, 3]
    y_se = @view cluster[:, 4]
    xy_cov = @view cluster[:, 5]
    framenum = @view cluster[:, 6]
    k_on = params.k_on
    k_off = params.k_off
    k_bleach = params.k_bleach
    p_miss = params.p_miss
    rho_0 = params.initial_density[clusterind]
    max_frame_gap = params.max_frame_gap

    # Populate the upper-left "connection" block.
    nlocalizations = length(framenum)
    n2 = 2 * nlocalizations
    costmatrix = fill(Inf32, (n2, n2))
    validcost = fill(false, (n2, n2))
    for mm = 1:nlocalizations, nn = (mm+1):nlocalizations
        deltaframe = abs(framenum[mm] - framenum[nn])
        if deltaframe == 0
            continue
        end
        # Combined covariance matrix for two localizations:
        # Σ_comb = Σ_mm + Σ_nn (variances add for independent measurements)
        σ_x² = x_se[mm]^2 + x_se[nn]^2
        σ_xy = xy_cov[mm] + xy_cov[nn]
        # det(Σ_mm + Σ_nn), positive for positive-definite inputs however close to
        # singular (σ_x²σ_y² - σ_xy² of the sums cancels there)
        det_Σ = _pair_cov_det(x_se[mm], y_se[mm], xy_cov[mm], x_se[nn], y_se[nn], xy_cov[nn])

        # Mahalanobis distance Δᵀ Σ⁻¹ Δ, as Δx²/σ_x² + (Δy - (σ_xy/σ_x²)Δx)²·σ_x²/det:
        # a sum of squares, never negative
        Δx, Δy = x[mm] - x[nn], y[mm] - y[nn]
        mahal = Δx^2 / σ_x² + σ_x² * (Δy - (σ_xy / σ_x²) * Δx)^2 / det_Σ

        # Negative log-likelihood: -log(p) = log(2π) + 0.5*log(det) + 0.5*mahal
        separationcost = log(2*pi) + 0.5*log(det_Σ) + 0.5*mahal
        observationcost = -_logpow(p_miss, deltaframe - 1) - log1p(-p_miss)
        stilloncost = (k_off+k_bleach) * deltaframe
        costmatrix[mm, nn] = (separationcost+observationcost+stilloncost) / 2.0
        costmatrix[nn+nlocalizations, mm+nlocalizations] = costmatrix[mm, nn]
        validcost[mm, nn] = true
        validcost[nn+nlocalizations, mm+nlocalizations] = true
    end

    # Populate the lower-left "birth" block and the upper-right "death" block.
    # Use precomputed base_rho_on, scaled by per-cluster density rho_0.
    startframe = 1
    birth_range = (nlocalizations+1):n2
    for nn in 1:nlocalizations
        frm = Int32(framenum[nn])
        deltaframe_past = min(max_frame_gap, frm - startframe)
        deltaframe_future = min(max_frame_gap, nframes - frm)
        rho_off_f = rho_0 * base_rho_on[frm] * k_off / k_on
        rho_on_past = rho_0 * base_rho_on[frm - deltaframe_past]
        # Added as logarithms: the products underflow to zero, and at another density in
        # another unit of length, when k_on is large.
        birthcost = -log1p(-p_miss) -
            _logaddexp(log(rho_off_f) + log(-expm1(-k_on)) - deltaframe_past * k_on,
                       log(rho_on_past) + _logpow(p_miss, deltaframe_past))
        deathcost = -log((1-exp(-k_off)) +
            (1-exp(-k_bleach)) +
            (p_miss^deltaframe_future))
        costmatrix[birth_range, nn] .= birthcost
        costmatrix[nn, birth_range] .= deathcost
        validcost[birth_range, nn] .= true
        validcost[nn, birth_range] .= true
    end

    # A valid assignment with a non-finite cost (Inf from p_miss = 0, NaN from a
    # degenerate density) gets a cost larger than any assignment made of finite costs,
    # so the solver can still use it but never prefers it. The bound uses absolute
    # values: costs can be negative, and a NaN never reaches the LAP solver (it does
    # not return on a matrix holding NaN).
    # A -Inf (a certain event, e.g. an infinite birth density) gets the negative of that
    # bound, so it stays the most favorable choice.
    badcosts = .!isfinite.(costmatrix) .& validcost
    if any(badcosts)
        finitecosts = costmatrix[validcost .& .!badcosts]
        bigcost = 2 * sum(abs, finitecosts; init = 0.0f0) + 1
        for i in findall(badcosts)
            costmatrix[i] = costmatrix[i] == -Inf32 ? -bigcost : bigcost
        end
    end

    return costmatrix
end

# log(p^n), 0 for n = 0 also at p = 0, and log(exp(a) + exp(b)), without underflow.
_logpow(p, n) = n == 0 ? 0.0 : n * log(p)
_logaddexp(a, b) = a == b ? a + log(2.0) : max(a, b) + log1p(exp(-abs(a - b)))

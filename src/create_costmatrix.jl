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
Forbidden connections (two localizations in one frame, or more than
`params.max_frame_gap` frames apart) are `Inf`; the auxiliary block keeps the entries
of pairs beyond the gap.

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

        # Negative log-likelihood: -log(p) = 0.5*log(2π) + 0.5*log(det) + 0.5*mahal
        separationcost = log(2*pi) + 0.5*log(det_Σ) + 0.5*mahal
        observationcost = -log((p_miss^(deltaframe-1)) * (1-p_miss))
        stilloncost = (k_off+k_bleach) * deltaframe
        linkcost = (separationcost+observationcost+stilloncost) / 2.0
        costmatrix[nn+nlocalizations, mm+nlocalizations] = linkcost
        validcost[nn+nlocalizations, mm+nlocalizations] = true
        # Further apart than max_frame_gap: no link. A precluster can hold such pairs,
        # joined through localizations in the frames between them. Only the link itself
        # is forbidden: the auxiliary entry above stays, so a solution whose links all
        # respect the gap keeps its cost and remains the optimum.
        if deltaframe <= max_frame_gap
            costmatrix[mm, nn] = linkcost
            validcost[mm, nn] = true
        end
    end

    # Populate the lower-left "birth" block and the upper-right "death" block.
    # Use precomputed base_rho_on, scaled by per-cluster density rho_0.
    startframe = 1
    birth_range = (nlocalizations+1):n2
    for nn in 1:nlocalizations
        frm = Int32(framenum[nn])
        deltaframe_past = min(max_frame_gap, frm - startframe)
        deltaframe_future = min(max_frame_gap, nframes - frm)
        # Localization uncertainty ellipse area (μm²) to make density dimensionless
        # Area = π√det(Σ) where det(Σ) = σ_x²σ_y² - σ_xy²
        det_loc = _cov_det(x_se[nn], y_se[nn], xy_cov[nn])   # > 0: the entry check holds
        loc_area = pi * sqrt(det_loc)
        rho_off_f = rho_0 * base_rho_on[frm] * k_off / k_on
        rho_on_past = rho_0 * base_rho_on[frm - deltaframe_past]
        birthcost = -log(1-p_miss) -
            log(rho_off_f * loc_area * (1-exp(-k_on)) * exp(-deltaframe_past*k_on) +
                rho_on_past * loc_area * (p_miss^deltaframe_past))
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

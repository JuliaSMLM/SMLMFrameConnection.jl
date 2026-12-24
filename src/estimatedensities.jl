using SMLMData
using NearestNeighbors
using Statistics

"""
    initial_density = estimatedensities(smld::BasicSMLD{T,E},
        clusterdata::Vector{Matrix{Float64}}, params::ParamStruct) where {T, E<:SMLMData.AbstractEmitter}

Estimate local emitter densities for clusters in `smld` and `clusterdata`.

# Description
The initial local densities `initial_density` around each pre-cluster present in
`smld`/`clusterdata` are estimated based on the local density of pre-clusters
in the same dataset as well as some of the rate parameters provided in `params`.
Pre-clusters are counted out to the `params.n_density_neighbors`-th nearest one, but
over at least 10 localization errors.
Datasets are kept apart because localizations are linked only within one, and the
same emitters imaged again in another dataset are not additional emitters.
"""
function estimatedensities(smld::BasicSMLD{T,E},
    clusterdata::Vector{Matrix{Float64}},
    params::ParamStruct) where {T, E<:SMLMData.AbstractEmitter}

    # Get max frame from n_frames or from emitters
    if smld.n_frames > 0
        maxframe = smld.n_frames
    else
        maxframe = maximum(e.frame for e in smld.emitters)
    end

    datasets = [c[1, 7] for c in clusterdata]   # a pre-cluster lies in one dataset
    initial_density = zeros(length(clusterdata))
    for ds in unique(datasets)
        inds = findall(==(ds), datasets)
        initial_density[inds] = _dataset_densities(clusterdata[inds], params, maxframe)
    end

    return initial_density
end

# Preclusters are counted over at least this many localization errors around each one: the
# distance over which the default settings search for a link (`max_sigma_dist = 5` times the
# errors of both localizations). The blinks of one emitter that lights up several times lie
# within a few nm of each other. Out to the nearest of them only, they read as emitters
# thousands of times denser than there are, and new blinks as that much more likely.
const _DENSITY_MIN_RADIUS = 10.0

# Local emitter density around each pre-cluster of one dataset.
function _dataset_densities(clusterdata::Vector{Matrix{Float64}}, params::ParamStruct,
                            maxframe::Int)
    # Determine the center of all clusters assuming each arose from the same
    # emitter using precision-weighted mean with full covariance.
    nclusters = length(clusterdata)
    clustercenters = zeros(2, nclusters)
    minradius = zeros(nclusters)
    for nn = 1:nclusters
        # Column layout: 1:x 2:y 3:σ_x 4:σ_y 5:σ_xy 6:frame ...
        # Precision-weighted mean with full covariance: center = (Σ Pᵢ)⁻¹ Σ Pᵢ posᵢ
        c = clusterdata[nn]
        μx, μy, _, _, _ = _precision_mean(view(c, :, 1), view(c, :, 2), view(c, :, 3),
                                          view(c, :, 4), view(c, :, 5), axes(c, 1))
        clustercenters[1, nn] = μx
        clustercenters[2, nn] = μy
        # The error of the precise localizations: in a plain mean, one failed fit with a
        # huge reported error would widen the circle of its whole pre-cluster.
        n = size(c, 1)
        minradius[nn] = _DENSITY_MIN_RADIUS *
            (n / sum(abs2 ∘ inv, view(c, :, 3)) * (n / sum(abs2 ∘ inv, view(c, :, 4))))^(1/4)
    end

    clusterdensity = _local_density(clustercenters, minradius, params.n_density_neighbors)

    # Estimate the density of underlying emitters based on cluster density. A recording of
    # one frame holds no link; counted as two frames, its density is finite.
    duration = max(maxframe - 1.0, 1.0)
    dutycycle = params.k_on / (params.k_on + params.k_off + params.k_bleach)
    lambda1 = params.k_bleach * dutycycle
    lambda2 = (params.k_on + params.k_off + params.k_bleach) - lambda1
    initial_density = clusterdensity *
                     (1.0 / dutycycle) * (1.0 / params.k_off) * (1.0 / (1.0 - params.p_miss)) ./
                     ((1.0 / lambda1) * (1.0 - exp(-lambda1 * duration)) -
                      (1.0 / lambda2) * (1.0 - exp(-lambda2 * duration)))

    return initial_density
end

# Points per area around each of `centers` (2 × n), itself included: out to its k-th nearest
# neighbor, or over `minradius` where that neighbor is closer.
function _local_density(centers::Matrix{Float64}, minradius::Vector{Float64}, kneighbors::Int)
    n = size(centers, 2)
    kdtree = NearestNeighbors.KDTree(centers)
    _, distances = NearestNeighbors.knn(kdtree, centers, min(max(kneighbors, 1), n - 1) + 1)
    density = zeros(n)
    for c in 1:n
        # A hair wider, so that a center at exactly this distance counts whichever way its
        # distance was rounded.
        radius = (1 + 1e-9) * max(maximum(distances[c]), minradius[c])
        density[c] = NearestNeighbors.inrangecount(kdtree, centers[:, c], radius) / (pi * radius^2)
    end
    return density
end

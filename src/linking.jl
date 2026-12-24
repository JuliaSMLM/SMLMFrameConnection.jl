"""
Linking: which localizations are the same blink.

A blink is the set of localizations of one emitter that follow each other within
`max_frame_gap` frames. Each localization has at most one next and one previous one, and
two explanations compete for every pair `i`, `j` of a pre-cluster, `g` frames apart:

- `j` is the next localization of `i`: probability `q[g]`, times the normal density of
  their distance, with covariance `s²(Σᵢ + Σⱼ)`. The density is what remains after
  integrating over the emitter's true position.
- `i` is the last of its blink and `j` the first of another: probability
  `D = 1 - (q[1] + … + q[max_frame_gap])` (summed only to the end of the recording), times
  `b`, the blinks that start per area and frame around `j`.

The logarithm of their ratio is what a link is worth,

    w = log(q[g] N(rᵢ - rⱼ; 0, s²(Σᵢ + Σⱼ)) / (D b)),

and the links chosen are those with the largest total worth: a linear assignment problem, as
in Schodt and Lidke (2021). Both explanations are per area, so the choice does not depend on
the unit of length.

There, `q` and `b` follow from a model with rates of turning on, turning off and bleaching and
a probability of missing a localization. That model gives an emitter that goes dark for a few
frames almost no chance to be linked, and its rates are poorly determined in short recordings.
Here `q`, `b` and the scale `s` of the reported uncertainties are measured on the links
themselves: links, then `q`, `b` and `s` from the links, and again, until they no longer
change (`_LINK_PASSES` at most). `s` is at least 1.
"""

# Passes over the links at most; 2 to 4 are usual.
const _LINK_PASSES = 8
# Fewest links from which the scale of the uncertainties is measured.
const _SCALE_MIN_LINKS = 100
# Largest scale: beyond it distances up to the pre-clustering limit all look alike.
const _SCALE_MAX = 3.0
# The first pass has no links yet. It takes a localization's next one to be the first later
# one within 3 errors: 99% of the pairs of one emitter whose uncertainties are right.
const _FIRST_PASS_CHI2 = 9.0

# The sorted input as columns, and the localizations of each pre-cluster in order of frame.
struct _LinkInput
    x::Vector{Float64}
    y::Vector{Float64}
    σ_x::Vector{Float64}
    σ_y::Vector{Float64}
    σ_xy::Vector{Float64}
    frame::Vector{Int}
    dataset::Vector{Int}
    groups::Vector{Vector{Int}}
    nframes::Int
end

function _LinkInput(smld::BasicSMLD, nframes::Int)
    em = smld.emitters
    frame = Int[e.frame for e in em]
    group = Int[e.track_id for e in em]
    groups = [Int[] for _ in 1:maximum(group; init = 0)]
    for i in sortperm(frame)
        push!(groups[group[i]], i)
    end
    return _LinkInput(Float64[e.x for e in em], Float64[e.y for e in em],
                      Float64[e.σ_x for e in em], Float64[e.σ_y for e in em],
                      Float64[e.σ_xy for e in em], frame, Int[e.dataset for e in em],
                      groups, nframes)
end

# Squared distance of two localizations in units of their summed covariance, and the
# determinant of that covariance.
function _pair_chi2(d::_LinkInput, i, j)
    sxx = d.σ_x[i]^2 + d.σ_x[j]^2
    sxy = d.σ_xy[i] + d.σ_xy[j]
    det = _pair_cov_det(d.σ_x[i], d.σ_y[i], d.σ_xy[i], d.σ_x[j], d.σ_y[j], d.σ_xy[j])
    dx, dy = d.x[i] - d.x[j], d.y[i] - d.y[j]
    # A sum of squares: never negative.
    return dx^2 / sxx + sxx * (dy - (sxy / sxx) * dx)^2 / det, det
end

"""
    track, gaps, scale = linklocalizations(smld::BasicSMLD, params::ParamStruct, nframes::Int)

Link the localizations of the pre-clustered `smld` into blinks (see `_LINK_PASSES` and the
text at the head of this file).

# Outputs
- `track`: the blink of each localization, `1:nblinks`
- `gaps`: `gaps[g]`, the probability that the next localization of a blink comes `g` frames
  later, for `g = 1:max_frame_gap`
- `scale`: how many times larger than reported the uncertainties are, at least 1
"""
function linklocalizations(smld::BasicSMLD, params::ParamStruct, nframes::Int)
    d = _LinkInput(smld, nframes)
    maxgap = max(params.max_frame_gap, 1)
    next = _first_next(d, maxgap)
    track = Vector{Int}(undef, length(next))
    for (k, group) in enumerate(d.groups)
        track[group] .= k
    end
    gaps, scale = _gap_probabilities(d, next, maxgap), _uncertainty_scale(d, next)
    for _ in 1:_LINK_PASSES
        density = _blink_density(d, track, scale, params.n_density_neighbors)
        _best_next!(next, d, gaps, scale, density)
        track = _follow(next)
        newgaps, newscale = _gap_probabilities(d, next, maxgap), _uncertainty_scale(d, next)
        settled = abs(newscale - scale) < 0.005 &&
                  all(abs.(newgaps .- gaps) .< 0.01 .* gaps .+ 1e-5)
        gaps, scale = newgaps, newscale
        settled && break
    end
    return track, gaps, scale
end

# Before there are links: the first later localization of the same pre-cluster within 3 errors.
function _first_next(d::_LinkInput, maxgap)
    next = zeros(Int, length(d.x))
    for group in d.groups, a in eachindex(group)
        i = group[a]
        for b in a+1:length(group)
            j = group[b]
            gap = d.frame[j] - d.frame[i]
            gap > maxgap && break
            if gap > 0 && _pair_chi2(d, i, j)[1] < _FIRST_PASS_CHI2
                next[i] = j
                break
            end
        end
    end
    return next
end

# gaps[g] from the links: of the localizations not followed within g - 1 frames, and with at
# least g frames of the recording left, the share followed g frames later. A half is added to
# the count so that no gap is impossible because it was not seen.
function _gap_probabilities(d::_LinkInput, next, maxgap)
    followed, waiting = zeros(maxgap), zeros(maxgap)
    for i in eachindex(next)
        gap = next[i] == 0 ? maxgap + 1 : d.frame[next[i]] - d.frame[i]
        for g in 1:min(gap, maxgap, d.nframes - d.frame[i])
            waiting[g] += 1
        end
        gap <= maxgap && (followed[gap] += 1)
    end
    gaps = zeros(maxgap)
    left = 1.0
    for g in 1:maxgap
        share = (followed[g] + 0.5) / (waiting[g] + 1)
        gaps[g] = left * share
        left *= 1 - share
    end
    return gaps
end

# How many times larger than reported the uncertainties are: from the median of the squared
# distances of linked localizations, 2log(2) if they are right. A median, because failed fits
# and links to a neighbor are far out.
function _uncertainty_scale(d::_LinkInput, next)
    chi2 = [_pair_chi2(d, i, next[i])[1] for i in eachindex(next) if next[i] != 0]
    length(chi2) < _SCALE_MIN_LINKS && return 1.0
    return clamp(sqrt(Statistics.median!(chi2) / (2 * log(2))), 1.0, _SCALE_MAX)
end

# Blinks per area around each localization, from the centers of the tracks of its dataset.
function _blink_density(d::_LinkInput, track, scale, kneighbors)
    ntracks = maximum(track; init = 0)
    first_ = zeros(Int, ntracks)
    n, w, wx, wy = zeros(Int, ntracks), zeros(ntracks), zeros(ntracks), zeros(ntracks)
    for i in eachindex(track)
        k = track[i]
        first_[k] == 0 && (first_[k] = i)
        wi = 1 / (d.σ_x[i] * d.σ_y[i])
        n[k] += 1
        w[k] += wi
        wx[k] += wi * (d.x[i] - d.x[first_[k]])
        wy[k] += wi * (d.y[i] - d.y[first_[k]])
    end
    density = zeros(ntracks)
    for tracks in _by_value(d.dataset[first_])
        centers = Matrix{Float64}(undef, 2, length(tracks))
        for (c, k) in enumerate(tracks)
            centers[1, c] = d.x[first_[k]] + wx[k] / w[k]
            centers[2, c] = d.y[first_[k]] + wy[k] / w[k]
        end
        minradius = _DENSITY_MIN_RADIUS .* scale .* sqrt.(n[tracks] ./ w[tracks])
        density[tracks] = _local_density(centers, minradius, kneighbors)
    end
    return density[track]
end

# The indices of each distinct value of `v`.
function _by_value(v)
    order = sortperm(v)
    starts = [k for k in eachindex(order) if k == 1 || v[order[k]] != v[order[k-1]]]
    stops = [starts[2:end] .- 1; length(order)]
    return [order[a:b] for (a, b) in zip(starts, stops)]
end

# The next localization of each one, 0 for the last of a blink: the links with the largest
# total worth.
function _best_next!(next, d::_LinkInput, gaps, scale, density)
    fill!(next, 0)
    maxgap = length(gaps)
    # logend[h+1]: log of the probability of no next localization in h more frames
    logend = log.(1 .- [0.0; cumsum(gaps)])
    loggaps = log.(gaps)
    logstart = log.(density ./ d.nframes)
    lognorm = log(2π * scale^2)
    links = Tuple{Int,Int,Float64}[]
    for group in d.groups
        length(group) == 1 && continue
        empty!(links)
        parent = collect(eachindex(group))
        for a in eachindex(group)
            i = group[a]
            for b in a+1:length(group)
                j = group[b]
                gap = d.frame[j] - d.frame[i]
                gap > maxgap && break
                gap == 0 && continue
                chi2, det = _pair_chi2(d, i, j)
                worth = loggaps[gap] - lognorm - log(det) / 2 - chi2 / (2 * scale^2) -
                        logend[min(maxgap, d.nframes - d.frame[i])+1] - logstart[j]
                if worth > 0
                    push!(links, (a, b, worth))
                    _uf_union!(parent, a, b)
                end
            end
        end
        isempty(links) && continue
        # Links that share no localization, directly or through others, are chosen apart.
        for set in _by_value([_uf_find!(parent, a) for (a, _, _) in links])
            _choose!(next, group, view(links, set))
        end
    end
    return next
end

# Choose among links (from, to, worth > 0) so that no localization has two next or two
# previous ones and the total worth is largest.
function _choose!(next, group, links)
    from = unique(first.(links))
    to = unique(getindex.(links, 2))
    if length(from) == length(links) == length(to)   # no two compete
        for (a, b, _) in links
            next[group[a]] = group[b]
        end
        return next
    end
    size_ = max(length(from), length(to))
    size_ > _LARGE_ASSIGNMENT && _warn_large_assignment(size_)
    cost = zeros(size_, size_)
    row = Dict(a => k for (k, a) in enumerate(from))
    column = Dict(b => k for (k, b) in enumerate(to))
    for (a, b, worth) in links
        cost[row[a], column[b]] = -worth
    end
    assignment, _ = Hungarian.hungarian(cost)
    for (k, a) in enumerate(from)
        c = assignment[k]
        if 1 <= c <= length(to) && cost[k, c] < 0
            next[group[a]] = group[to[c]]
        end
    end
    return next
end

# Number the chains of `next`: 1 for the blink of the first localization, and so on.
function _follow(next)
    hasprevious = falses(length(next))
    for j in next
        j != 0 && (hasprevious[j] = true)
    end
    track = zeros(Int, length(next))
    ntracks = 0
    for i in eachindex(next)
        hasprevious[i] && continue
        ntracks += 1
        j = i
        while j != 0
            track[j] = ntracks
            j = next[j]
        end
    end
    return track
end

# The time of an assignment problem grows as the cube of its size.
const _LARGE_ASSIGNMENT = 2000

function _warn_large_assignment(n)
    @warn "frameconnect: $n localizations in one place compete for links. The time for " *
          "this grows as the cube of their number; a smaller max_sigma_dist or " *
          "max_frame_gap lowers it." maxlog = 1
    return nothing
end

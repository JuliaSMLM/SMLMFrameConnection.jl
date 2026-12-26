"""
Linking: which localizations are the same blink.

A blink is the set of localizations of one emitter that follow each other within
`max_frame_gap` frames. Each localization has at most one next and one previous one, and
two explanations compete for every pair `i`, `j` of a pre-cluster, `g` frames apart:

- `j` is the next localization of `i`: probability `q[g]`, times the normal density of
  their distance, with covariance `s²(Σᵢ + Σⱼ)`. The density is what remains after
  integrating over the emitter's true position.
- `i` is the last of its blink and `j` the first of another emitter's: probability
  `D = 1 - (q[1] + … + q[max_frame_gap])` (summed only to the end of the recording), times
  `b`, the blinks that start per area and frame around `j` at that time.

The logarithm of their ratio is what a link is worth,

    w = log(q[g] N(rᵢ - rⱼ; 0, s²(Σᵢ + Σⱼ)) / (D b)),

and the links chosen are those with the largest total worth: a linear assignment problem, as
in Schodt and Lidke (2021). Both explanations are per area, so the choice does not depend on
the unit of length.

There, `q` and `b` follow from a model with rates of turning on, turning off and bleaching and
a probability of missing a localization. That model gives an emitter that goes dark for a few
frames almost no chance to be linked, and its rates are poorly determined in short recordings.
Here `q`, `b` and the scale `s` of the reported uncertainties are measured on the links
themselves: links, then `q`, `b` and `s` from the links, and again, until the links no longer
change, or `_LINK_PASSES` times. `s` is one number, at least 1, for the whole input except the
emitters of the next paragraph. `b` leaves out blinks at the same place, which can be the same emitter: it may light up again, but within
`max_frame_gap` frames that is the same blink.

A bead is so bright that its reported uncertainties are far smaller than the shaking of the
sample, which hardly matters for the other localizations. One scale for all would cut it into
hundreds of tracks. An emitter that stays on alone at its place (`_LONE_MIN`) therefore gets
its own, from the distances of its successive localizations. In the scale of all others it
counts as one link, however long it stays on: a few beads would otherwise outnumber the
blinks of a sparse recording.

Pairs are weighed one by one, so a failed fit with a very large uncertainty could be the next
localization of one place and the previous one of another, micrometers away. Its links are cut
where they would join two such places (`_cut_bridges!`).
"""

# Passes over the links at most; 2 to 9 were usual in simulations. In crowded samples up to 1%
# of the links go on changing between answers that are about as good; after 60 passes the
# shares of split and merged blinks were within 0.4 points of those after 10.
const _LINK_PASSES = 10
# The scale of the uncertainties counts as 1 from this many more links than there are, so that
# a few links do not decide it. An emitter that stays on alone brings at least `_LONE_MIN` links
# of its own, so where such emitters are most of what there is, the weight is less by their share.
const _SCALE_PRIOR_LINKS = 20
# Links to the next frame from which the scale is measured on these alone.
const _SCALE_MIN_NEAR = 20
# Largest scale: beyond it distances up to the pre-clustering limit all look alike.
const _SCALE_MAX = 3.0
# The first pass has no links yet. It takes a localization's next one to be the first later
# one within 3 errors: 99% of the pairs of one emitter whose uncertainties are right.
const _FIRST_PASS_CHI2 = 9.0
# Pairs farther apart than this are never worth a link, not even at the largest scale.
const _PAIR_MAX_CHI2 = 70 * _SCALE_MAX^2
# Blinks nearer than this many localization errors count as the same emitter lit again.
const _SAME_PLACE = 2.0
# Blinks are counted over at least this many localization errors around each one: the distance
# over which the default settings search for a link (`max_sigma_dist = 5` times the errors of
# both localizations).
const _DENSITY_MIN_RADIUS = 10.0
# A place with this many localizations, in at least half of the frames from its first to its
# last, holds one emitter that stays on, such as a bead some of whose fits were dropped: its
# scatter is measured by itself. Two localizations in one frame may be at most this share of
# them: of blinking neighbors that fill half of the frames, about 30% would coincide.
const _LONE_MIN = 50
const _LONE_SHARE = 0.5
const _LONE_DOUBLES = 0.05
# A localization this many times less precise than the one before it does not lead on to a
# place farther than 5 errors from that one.
const _BRIDGE_PRECISION = 2.0
const _BRIDGE_CHI2 = 25.0
# Blinks from which the rate of new blinks at one time is estimated.
const _RATE_MIN_BLINKS = 30

# The sorted input as columns. `lone[i]`: localization i is of an emitter that stays on alone at
# its place; its uncertainties are already enlarged by that emitter's own scale.
struct _LinkInput
    x::Vector{Float64}
    y::Vector{Float64}
    σ_x::Vector{Float64}
    σ_y::Vector{Float64}
    σ_xy::Vector{Float64}
    frame::Vector{Int}
    dataset::Vector{Int}
    lone::BitVector
    nframes::Int
end

_LinkInput(smld::BasicSMLD, nframes::Int) =
    _LinkInput((Float64[getproperty(e, f) for e in smld.emitters]
                for f in (:x, :y, :σ_x, :σ_y, :σ_xy))...,
               Int[e.frame for e in smld.emitters], Int[e.dataset for e in smld.emitters],
               falses(length(smld.emitters)), nframes)

# The scale still to be applied to the uncertainties of localization i.
_scale(d::_LinkInput, i, scale) = d.lone[i] ? 1.0 : scale

# The pairs that can be linked: `from[p]` and `to[p]` are in one pre-cluster, `gap[p]` frames
# apart. `chi2` is their squared distance in units of their summed covariance, `logdet` the
# logarithm of its determinant. In order of `from`, then of frame.
struct _Pairs
    from::Vector{Int}
    to::Vector{Int}
    gap::Vector{Int}
    chi2::Vector{Float64}
    logdet::Vector{Float64}
end

function _pair_chi2(d::_LinkInput, i, j)
    sxx = d.σ_x[i]^2 + d.σ_x[j]^2
    sxy = d.σ_xy[i] + d.σ_xy[j]
    det = _pair_cov_det(d.σ_x[i], d.σ_y[i], d.σ_xy[i], d.σ_x[j], d.σ_y[j], d.σ_xy[j])
    dx, dy = d.x[i] - d.x[j], d.y[i] - d.y[j]
    # A sum of squares: never negative.
    return dx^2 / sxx + sxx * (dy - (sxy / sxx) * dx)^2 / det, det
end

function _Pairs(d::_LinkInput, groups::Vector{Vector{Int}}, maxgap::Int)
    pairs = _Pairs(Int[], Int[], Int[], Float64[], Float64[])
    for group in groups
        for a in eachindex(group)
            i = group[a]
            for b in a+1:length(group)
                j = group[b]
                gap = d.frame[j] - d.frame[i]
                gap > maxgap && break
                gap == 0 && continue
                chi2, det = _pair_chi2(d, i, j)
                chi2 <= _PAIR_MAX_CHI2 || continue
                push!(pairs.from, i)
                push!(pairs.to, j)
                push!(pairs.gap, gap)
                push!(pairs.chi2, chi2)
                push!(pairs.logdet, log(det))
            end
        end
    end
    return pairs
end

"""
    track, gaps, scale = linklocalizations(smld::BasicSMLD, config::FrameConnectConfig, nframes::Int)

Link the localizations of the pre-clustered `smld` into blinks (see the text at the head of
this file).

# Outputs
- `track`: the blink of each localization, `1:nblinks`
- `gaps`: `gaps[g]`, the probability that the next localization of a blink comes `g` frames
  later, for `g` up to `max_frame_gap` or to the length of the recording
- `scale`: how many times larger than reported the uncertainties are, at least 1; an emitter
  that stays on alone at its place counts as one link

`gaps` and `scale` are measured on the links returned.
"""
function linklocalizations(smld::BasicSMLD, config::FrameConnectConfig, nframes::Int)
    d = _LinkInput(smld, nframes)
    precluster = Int[e.track_id for e in smld.emitters]
    maxgap = clamp(config.max_frame_gap, 0, max(nframes - 1, 0))
    groups = _by_value(precluster)
    foreach(group -> sort!(group; by = i -> d.frame[i]), groups)
    lonechi2 = _scale_lone_places!(d, groups)
    pairs = _Pairs(d, groups, maxgap)
    # link[i]: the pair that leads from localization i to the next of its blink, 0 if none
    link = _first_links(pairs, length(d.x))
    gaps, logend = _gap_probabilities(d, pairs, link, maxgap)
    scale = _uncertainty_scale(d, pairs, link, lonechi2)
    lograte = _log_blink_rate(d, precluster, scale, config.n_density_neighbors)
    warned = Ref(false)     # of a large assignment: once for each recording, not in every pass
    for pass in 1:_LINK_PASSES
        newlink = _best_links(d, pairs, gaps, logend, scale, lograte, warned)
        changed = count(newlink .!= link)
        link = newlink
        # Settled: the same links again (in large data, all but 1 in 10,000).
        pass > 1 && changed <= length(link) ÷ 10_000 && break
        newgaps, newlogend = _gap_probabilities(d, pairs, link, maxgap)
        newscale = _uncertainty_scale(d, pairs, link, lonechi2)
        newlograte = _log_blink_rate(d, _tracks(pairs, link), newscale, config.n_density_neighbors)
        if pass > 3     # half steps, for links that go back and forth
            newgaps = (newgaps .+ gaps) ./ 2
            newlogend = log.((exp.(newlogend) .+ exp.(logend)) ./ 2)
            newscale, newlograte = (newscale + scale) / 2, (newlograte .+ lograte) ./ 2
        end
        gaps, logend, scale, lograte = newgaps, newlogend, newscale, newlograte
    end
    # What the user is told is counted on the links returned, with nothing added.
    gaps, _ = _gap_probabilities(d, pairs, link, maxgap; added = 0.0)
    return _tracks(pairs, link), gaps, _uncertainty_scale(d, pairs, link, lonechi2)
end

# Enlarge the uncertainties of each emitter that stays on alone at its place by its own scale,
# and mark its localizations. Returns for each such emitter the median squared distance of its
# successive localizations in units of the reported uncertainties.
# `groups`: the localizations of each pre-cluster in order of frame.
function _scale_lone_places!(d::_LinkInput, groups)
    lonechi2 = Float64[]
    for group in groups
        length(group) >= _LONE_MIN || continue
        n = length(group)
        nframes = d.frame[group[end]] - d.frame[group[1]] + 1
        gap(k) = d.frame[group[k]] - d.frame[group[k-1]]
        n >= _LONE_SHARE * nframes && count(k -> gap(k) == 0, 2:n) <= _LONE_DOUBLES * n || continue
        chi2 = Statistics.median!([_pair_chi2(d, group[k-1], group[k])[1] for k in 2:n if gap(k) > 0])
        push!(lonechi2, chi2)
        d.lone[group] .= true
        scale = sqrt(chi2 / (2 * log(2)))
        scale > 1 || continue
        d.σ_x[group] .*= scale
        d.σ_y[group] .*= scale
        d.σ_xy[group] .*= scale^2
    end
    return lonechi2
end

# Before there are links: the first later localization within 3 errors. (A hair more, so that
# rounding does not decide about one at exactly that distance.)
function _first_links(pairs::_Pairs, n)
    link = zeros(Int, n)
    for p in eachindex(pairs.from)
        if link[pairs.from[p]] == 0 && pairs.chi2[p] <= _FIRST_PASS_CHI2 * (1 + 1e-9)
            link[pairs.from[p]] = p
        end
    end
    return link
end

# gaps[g] from the links: of the localizations not followed within g - 1 frames, and with at
# least g frames of the recording left, the share followed g frames later. `added` to the
# count, a half while links are decided, keeps a gap that was not seen possible. logend[h+1] is the logarithm
# of the probability of no next localization within h frames.
function _gap_probabilities(d::_LinkInput, pairs::_Pairs, link, maxgap; added = 0.5)
    followed, waiting = zeros(maxgap), zeros(maxgap)
    for i in eachindex(link)
        gap = link[i] == 0 ? maxgap + 1 : pairs.gap[link[i]]
        for g in 1:min(gap, maxgap, d.nframes - d.frame[i])
            waiting[g] += 1
        end
        gap <= maxgap && (followed[gap] += 1)
    end
    gaps, logend = zeros(maxgap), zeros(maxgap + 1)
    for g in 1:maxgap
        # No localization has g frames left: such a gap cannot occur.
        share = waiting[g] == 0 ? 0.0 : (followed[g] + added) / (waiting[g] + 2added)
        gaps[g] = exp(logend[g]) * share
        logend[g+1] = logend[g] + log1p(-share)
    end
    return gaps, logend
end

# How many times larger than reported the uncertainties are: from the median of the squared
# distances of linked localizations, 2log(2) if they are right. A median, because failed fits
# and links to a neighbor are far out. From the links to the next frame, if there are enough:
# in crowded clusters the others lead more often to a neighbor, a larger scale admits more of
# those, and the scale would run up. An emitter that stays on alone at its place counts as one
# link, with its median `lonechi2`: its many links would decide the scale of all others.
function _uncertainty_scale(d::_LinkInput, pairs::_Pairs, link, lonechi2)
    links = [p for p in link if p != 0 && !d.lone[pairs.from[p]]]
    near = [p for p in links if pairs.gap[p] == 1]
    length(near) >= _SCALE_MIN_NEAR && (links = near)
    chi2 = [pairs.chi2[links]; lonechi2]
    n = length(chi2)
    n == 0 && return 1.0
    ratio = Statistics.median!(chi2) / (2 * log(2))
    prior = _SCALE_PRIOR_LINKS * length(links) / n
    return clamp(sqrt((n * ratio + prior) / (n + prior)), 1.0, _SCALE_MAX)
end

# Logarithm of the blinks that start per area and frame at the place and time of each
# localization, from the tracks of its dataset: blinks per area around it, times the share of
# them that start in one frame at that time of the recording.
function _log_blink_rate(d::_LinkInput, track, scale, kneighbors)
    ntracks = maximum(track; init = 0)
    first_ = zeros(Int, ntracks)      # the first localization of each track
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
    start = fill(typemax(Int), ntracks)
    for i in eachindex(track)
        start[track[i]] = min(start[track[i]], d.frame[i])
    end
    logdensity = zeros(ntracks)
    logtime = Dict{Int,Vector{Float64}}()
    for tracks in _by_value(d.dataset[first_])
        centers = Matrix{Float64}(undef, 2, length(tracks))
        for (c, k) in enumerate(tracks)
            centers[1, c] = d.x[first_[k]] + wx[k] / w[k]
            centers[2, c] = d.y[first_[k]] + wy[k] / w[k]
        end
        # A track lies in one pre-cluster: all or none of its localizations are `lone`.
        errors = _scale.(Ref(d), first_[tracks], scale) .* sqrt.(n[tracks] ./ w[tracks])
        logdensity[tracks] = log.(_neighbor_density(centers, errors, kneighbors))
        logtime[d.dataset[first_[tracks[1]]]] = _log_start_share(start[tracks], d.nframes)
    end
    return [logdensity[track[i]] + logtime[d.dataset[i]][d.frame[i]] for i in eachindex(track)]
end

# Blinks per area around each of `centers` (2 × n), without those that can be the same emitter
# lit again: within 10 localization errors, or as far out as it takes to count `kneighbors`.
function _neighbor_density(centers, errors, kneighbors)
    n = size(centers, 2)
    kdtree = NearestNeighbors.KDTree(centers)
    density = zeros(n)
    for c in 1:n
        center = centers[:, c]
        inner = _SAME_PLACE * errors[c]
        same = NearestNeighbors.inrangecount(kdtree, center, inner)
        outer = _DENSITY_MIN_RADIUS * errors[c] * (1 + 1e-9)
        others = NearestNeighbors.inrangecount(kdtree, center, outer) - same
        while others < max(kneighbors, 1) && others + same < n
            outer *= 2
            others = NearestNeighbors.inrangecount(kdtree, center, outer) - same
        end
        density[c] = max(others, 1) / (π * (outer^2 - inner^2))
    end
    return density
end

# Logarithm of the share of the blinks that start in each frame: from the frames around it
# that hold at least `_RATE_MIN_BLINKS` starts. Blinks of the first frame may have been on
# before, and are left out.
function _log_start_share(start, nframes)
    cumulative = zeros(Int, nframes + 1)
    for f in start
        f > 1 && (cumulative[f+1] += 1)
    end
    cumsum!(cumulative, cumulative)
    share = zeros(nframes)
    for f in 1:nframes
        half = 1
        lo, hi = max(2, f - half), min(nframes, f + half)
        while cumulative[hi+1] - cumulative[lo] < _RATE_MIN_BLINKS && (lo > 2 || hi < nframes)
            half *= 2
            lo, hi = max(2, f - half), min(nframes, f + half)
        end
        seen = hi < lo ? 0 : cumulative[hi+1] - cumulative[lo]
        share[f] = log(max(seen, 0.5) / (max(hi - lo + 1, 1) * length(start)))
    end
    return share
end

# The indices of each distinct value of `v`.
function _by_value(v)
    order = sortperm(v)
    starts = [k for k in eachindex(order) if k == 1 || v[order[k]] != v[order[k-1]]]
    stops = [starts[2:end] .- 1; length(order)]
    return [order[a:b] for (a, b) in zip(starts, stops)]
end

# The links with the largest total worth, as in `linklocalizations`.
function _best_links(d::_LinkInput, pairs::_Pairs, gaps, logend, scale, lograte, warned)
    n = length(d.x)
    link = zeros(Int, n)
    loggaps = log.(gaps)
    maxgap = length(gaps)
    worthwhile, worth = Int[], Float64[]
    # Links compete when they lead from or to the same localization, directly or through
    # others: `i` stands for a localization that is linked on, `n + j` for one linked to.
    parent = collect(1:2n)
    for p in eachindex(pairs.from)
        i, j = pairs.from[p], pairs.to[p]
        s2 = _scale(d, i, scale)^2
        w = loggaps[pairs.gap[p]] - log(2π * s2) - pairs.logdet[p] / 2 -
            pairs.chi2[p] / (2 * s2) - logend[min(maxgap, d.nframes - d.frame[i])+1] - lograte[j]
        if w > 0
            push!(worthwhile, p)
            push!(worth, w)
            _uf_union!(parent, i, n + j)
        end
    end
    root = [_uf_find!(parent, pairs.from[p]) for p in worthwhile]
    order = sortperm(root)
    a = 1
    while a <= length(order)
        b = a
        while b < length(order) && root[order[b+1]] == root[order[a]]
            b += 1
        end
        if a == b
            p = worthwhile[order[a]]
            link[pairs.from[p]] = p
        else
            _choose!(link, pairs, worthwhile[order[a:b]], worth[order[a:b]], warned)
        end
        a = b + 1
    end
    return _cut_bridges!(link, d, pairs, scale)
end

# A failed fit has a very large uncertainty and fits to any place around it, so two places far
# apart can both be linked to it, one before and one after. Follow each chain and compare every
# localization with the last one that was not much less precise than its predecessors.
function _cut_bridges!(link, d::_LinkInput, pairs::_Pairs, scale)
    linkedto = falses(length(link))
    for p in link
        p != 0 && (linkedto[pairs.to[p]] = true)
    end
    size2(i) = d.σ_x[i] * d.σ_y[i]
    for first_ in eachindex(link)
        linkedto[first_] && continue
        reference = i = first_
        while link[i] != 0
            j = pairs.to[link[i]]
            if reference != i && _pair_chi2(d, reference, j)[1] > _BRIDGE_CHI2 * _scale(d, first_, scale)^2
                link[i] = 0
                reference = j
            elseif size2(j) <= _BRIDGE_PRECISION^2 * size2(reference)
                reference = j
            end
            i = j
        end
    end
    return link
end

# Of links that compete, choose those with the largest total worth.
function _choose!(link, pairs::_Pairs, competing, worth, warned)
    from = unique(pairs.from[p] for p in competing)
    to = unique(pairs.to[p] for p in competing)
    size_ = max(length(from), length(to))
    if size_ > _LARGE_ASSIGNMENT && !warned[]
        warned[] = true
        _warn_large_assignment(size_)
    end
    row = Dict(i => k for (k, i) in enumerate(from))
    column = Dict(j => k for (k, j) in enumerate(to))
    cost, pair = zeros(size_, size_), zeros(Int, size_, size_)
    for (p, w) in zip(competing, worth)
        r, c = row[pairs.from[p]], column[pairs.to[p]]
        cost[r, c], pair[r, c] = -w, p
    end
    assignment, _ = Hungarian.hungarian(cost)
    for r in eachindex(from)
        c = assignment[r]
        c != 0 && pair[r, c] != 0 && (link[from[r]] = pair[r, c])
    end
    return link
end

# Number the chains of links: 1 for the blink of the first localization, and so on.
function _tracks(pairs::_Pairs, link)
    linkedto = falses(length(link))
    for p in link
        p != 0 && (linkedto[pairs.to[p]] = true)
    end
    track = zeros(Int, length(link))
    ntracks = 0
    for i in eachindex(link)
        linkedto[i] && continue
        ntracks += 1
        j = i
        while true
            track[j] = ntracks
            link[j] == 0 && break
            j = pairs.to[link[j]]
        end
    end
    return track
end

# The time of an assignment problem grows as the cube of its size, its memory as the square.
const _LARGE_ASSIGNMENT = 2000

function _warn_large_assignment(n)
    @warn "frameconnect: $n localizations in one place compete for links. The time for " *
          "this grows as the cube of their number and the memory as the square " *
          "($(round(16e-9 * n^2, sigdigits = 2)) GB here). Remove beads before frame " *
          "connection; among molecules a smaller max_sigma_dist or max_frame_gap helps."
    return nothing
end

# Rates measured on the finished tracks.

"""
    rates = blinkrates(frames, tracks, nframes, max_frame_gap)

Measure on the finished tracks the rate at which a blink ends and the share of its
localizations that are missed. `frames` and `tracks` hold the frame and the track of every
localization, `nframes` is the length of the recording. Returns the named tuple
`(k_off, k_off_sigma, p_miss, p_miss_sigma)`, the values with their standard errors.

# Description
A blink that is lit at the start of a frame is still lit at the start of the next one with
probability `q = exp(-k_off)`, and is localized there with probability `1 - p`. So a
localization has another one in its track one frame later with probability `A₁ = q (1 - p)`,
and two frames later, whatever is in between, with probability `A₂ = q² (1 - p)`:

    q = A₂ / A₁,    p = 1 - A₁ / q.

`p` cancels in `q`, so `k_off` is right also where some emitters are dimmer than others and
missed more often. `p_miss` then is a mean over the localizations, in which the bright ones,
missed less, count for more.

Counted are the localizations that follow another one of their track within two frames and
have two frames of the recording left. The first localization of a blink says something else:
an emitter that lights up late in a frame is more likely to be lit in the next. An emitter
that is dark for a single frame counts as lit and missed: where a return within two frames is
about as likely as a blink that lasts two more, as with blinks of a frame or less, `k_off` is far
too low and `p_miss` far too high (numbers in [`FrameConnectInfo`](@ref)). `max_frame_gap` changes nothing from
2 on; below 2 there is no second frame to compare with.

The standard errors take the tracks as independent, not the localizations in a track, which
are not. They include the weight of one localization, so that a few localizations without an
end do not read as a certain rate of 0.

All four are `NaN` where the tracks hold no answer: `max_frame_gap` below 2, no localization
with another one or two frames later, or more of them two frames later than one, by more than
three standard errors: then localizations are not missed at random.
"""
function blinkrates(frames::AbstractVector{<:Integer}, tracks::AbstractVector{<:Integer},
                    nframes::Integer, max_frame_gap::Integer)
    unknown = (k_off = NaN, k_off_sigma = NaN, p_miss = NaN, p_miss_sigma = NaN)
    max_frame_gap >= 2 || return unknown
    order = sortperm(collect(zip(tracks, frames)))
    # Of the localizations that count, for each track: all, followed one frame later, followed
    # two frames later.
    counts = NTuple{3,Int}[]
    for k in 2:length(order)
        track, frame = tracks[order[k]], frames[order[k]]
        # The localization `step` places on in its track is `gap` frames later (or earlier).
        at(step, gap) = 1 <= k + step <= length(order) && tracks[order[k+step]] == track &&
                        frames[order[k+step]] == frame + gap
        tracks[order[k-1]] == track || (push!(counts, (0, 0, 0)); continue)
        k == 2 && push!(counts, (0, 0, 0))
        (at(-1, -1) || at(-1, -2)) && frame <= nframes - 2 || continue
        counts[end] = counts[end] .+ (1, at(1, 1), at(1, 2) || at(2, 2))
    end
    filter!(c -> c[1] > 0, counts)
    n, n1, n2 = (sum(c[i] for c in counts; init = 0) for i in 1:3)
    (n1 == 0 || n2 == 0) && return unknown
    k_off = log(n1 / n2)
    # Relative errors of n1/n2 and of n1²/(n n2) = 1 - p, from the scatter between tracks and
    # from one localization more or less.
    function relative_error(share)
        ntracks = length(counts)
        between = ntracks > 1 ? sum(share(c)^2 for c in counts) * ntracks / (ntracks - 1) : 0.0
        return sqrt(between + 1 / n1^2)
    end
    k_off_sigma = relative_error(c -> c[2] / n1 - c[3] / n2)
    k_off < -3 * k_off_sigma && return unknown
    seen = min(n1^2 / (n * n2), 1.0)
    p_miss_sigma = seen * relative_error(c -> 2 * c[2] / n1 - c[1] / n - c[3] / n2)
    return (k_off = max(k_off, 0.0), k_off_sigma = k_off_sigma, p_miss = 1 - seen,
            p_miss_sigma = p_miss_sigma)
end

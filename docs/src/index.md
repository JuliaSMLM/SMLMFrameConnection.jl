```@meta
CurrentModule = SMLMFrameConnection
```

# SMLMFrameConnection

Frame-connection for 2D single molecule localization microscopy (SMLM) data: linking localizations from the same fluorophore blinking event across consecutive frames into single, higher-precision localizations. Uses spatiotemporal LAP assignment to optimally connect temporally adjacent detections based on spatial proximity and measured blinking. The assignment follows [Schodt & Lidke 2021](https://doi.org/10.3389/fbinf.2021.724325); the costs of the links are measured on the data instead of computed from fitted rates.

!!! warning "Molecules must stay in place"
    Frame connection reads the localizations of one blink as repeated measurements of one
    position and combines them into that position. It does not track molecules that move. A
    molecule that moves farther than a few times its precision between two frames is split
    into many short tracks, often one frame long: in a simulation of 40 molecules that
    diffuse at 0.15 μm²/s, seen in 100 frames at 50 frames per second with a precision of 4
    to 10 nm, `frameconnect` returned about 2,100 tracks. A slower molecule stays in one
    track, and its path is averaged into one position with an uncertainty far smaller than
    the path. Use a single-particle tracking program for such data.

    `frameconnect` warns when linked localizations scatter 1.3 times or more what their
    reported uncertainties allow (`info.uncertainty_scale`, 3 at most). Moving molecules do
    that, and so do uncertainties that are too small, a sample that shakes and neighboring
    molecules linked to each other. No warning does not mean that the molecules stay in place:
    slow ones may not set it off, nor does it come with only a few links.

## Installation

```julia
using Pkg
Pkg.add(["SMLMFrameConnection", "SMLMData"])
```

## Quick Start

```julia
using SMLMFrameConnection

# Run frame connection on your BasicSMLD with Emitter2DFit emitters
(combined, info) = frameconnect(smld)

# combined is the main output - higher precision localizations
# info contains track assignments and algorithm metadata
```

## Input Requirements

Input `BasicSMLD` must contain `Emitter2DFit` emitters with:

**Required:**
- `x`, `y`: Position coordinates (microns), finite
- `σ_x`, `σ_y`: Position uncertainties (microns), finite and > 0
- `σ_xy`: Position covariance (μm²); the covariance must be positive definite, `|σ_xy| < σ_x σ_y`
- `frame`: Frame number; for `frameconnect`, at least 1, and `smld.n_frames` is at least the largest frame, or 0 (unknown)

**Optional:**
- `photons`, `bg`: Photometry (summed in output)
- `dataset`: Dataset identifier (default: 1)

A localization with an infinite `σ_x` or `σ_y`, as fitters mark a failed fit, is left out with a
warning that counts them; it has `track_id` 0 in `info.connected`. `frameconnect` refuses other
input that breaks these with an `ArgumentError` naming the localization and field;
`combinelocalizations` checks the same except the frame rules (it only groups by track and takes
each track's earliest frame). Localizations that carry `z` (3D) are refused the same way by both;
frame connection is 2D only.

Localizations may come in any order (for example SMLMSim's output, grouped by emitter):
`frameconnect` works on a copy sorted by every field, so the result is the same for any
input order, and `info.connected` keeps the caller's order.

`combinelocalizations` combines localizations that share a `track_id` within a dataset.
`track_id` 0 means unlinked: each such localization passes through on its own, as does a
track of one localization.

## Algorithm Overview

1. **Preclustering**: Groups spatially and temporally adjacent localizations into candidate clusters
2. **Linking**: Solves a linear assignment problem (LAP) for the best set of links, from the distances and frame gaps measured on the links themselves, in a few passes
3. **Combination**: Combines connected localizations using MLE weighted mean for improved precision

## Outputs

| Output | Description |
|--------|-------------|
| `combined` | **Main output** - combined high-precision localizations |
| `info.connected` | Original localizations with `track_id` assigned |
| `info.n_tracks` | Number of tracks formed |
| `info.elapsed_s` | Wall time in seconds |

No rate of blinking is reported. Where the images of two lit emitters overlap, one or both are not
localized, which looks the same as the end of a blink, and a blink can be several tracks.

## Parameters

```julia
frameconnect(smld;
    n_density_neighbors = 2,   # Neighbors, at least, for the local density of blinks
    max_sigma_dist = 5.0,        # Distance threshold multiplier
    max_frame_gap = 5,        # Max frame gap for connections
    max_neighbors = 2,              # Nearest neighbors for preclustering
    track_length = nothing,     # Inclusive (min,max) locs-per-track filter; nothing disables
    calibration = nothing       # CalibrationConfig() corrects the reported uncertainties
)
```

- `max_sigma_dist`: Higher values allow connections over larger distances
- `max_frame_gap`: Increase for dyes with long dark states (dSTORM: 10-20)
- `track_length`: `(2.0, Inf)` drops single-frame blinks; `(2.0, 50.0)` also drops over-long tracks (fiducial beads, sticky strands). A bead that shakes by more than about 3 times its reported uncertainty comes out in many short tracks: remove such beads by their photon count before frame connection. Count dropped is reported in `info.n_filtered`

The links are decided by what the data show: how often a localization is followed after 1, 2, …
`max_frame_gap` frames, whether the molecule was missed or went dark in between; how far
linked localizations scatter compared with their `σ_x` and `σ_y`; and how many blinks start
per area and frame. These are measured on the links and the links made again, a few times.
The links therefore allow for uncertainties that are reported too small, up to 3 times, or a
sample that shakes from frame to frame; `info.uncertainty_scale` says by how much. From about
2.3 on the limit `max_sigma_dist = 5` splits blinks: raise it to 10 if the molecules stay in
place. The scale is one number, the scatter of the typical localization. An emitter that stays on alone at its place,
such as a bead, has its own, and counts as one link in that of the others. Where the sample
shakes and few of the molecules are much brighter than the rest, add the shaking to all `σ_x`
and `σ_y` first (`sqrt(σ^2 + shaking^2)`), or the bright ones are split. Connect datasets whose
uncertainties are wrong by different factors in separate calls: mostly no warning tells of them. The
uncertainties of the combined localizations are corrected only with `calibration`.

## API Reference

```@index
```

```@autodocs
Modules = [SMLMFrameConnection]
```

## Citation

David J. Schodt and Keith A. Lidke, "Spatiotemporal Clustering of Repeated Super-Resolution Localizations via Linear Assignment Problem", Frontiers in Bioinformatics, 2021. [DOI: 10.3389/fbinf.2021.724325](https://doi.org/10.3389/fbinf.2021.724325)

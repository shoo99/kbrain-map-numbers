#!/usr/bin/env python3
"""Card: neurons-near-vessels

Share of neurons in the H01 human cortex sample whose cell-body centre lies within 50 um of a
blood vessel.

Usage:  python neurons-near-vessels.py [cache_dir]

Needs: pip install DracoPy numpy   (to decode the vessel meshes).
First run reads about 10 MB (somas.csv, 6 MB, plus 4 MB of byte ranges of the vessel mesh shard,
kept as about 3,000 small files) into cache_dir (default: ./cache); about a minute the first
time, under 10 seconds after that.

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0), gs://h01-release
  Neurons: somas.csv (c3 release), celltype PYRAMIDAL, INTERNEURON, SPINY_ATYPICAL,
  SPINY_STELLATE or UNCLASSIFIED_NEURON; position x, y, z in voxels of 8 x 8 x 33 nm.
  Vessels: the public gallery state "blood_vessels" (gallery.html, caption "Vasculature within
  the tissue rendered in 3D"): every segment listed in its blood_vessels_segmented layer
  (data/20210601/blood_vessels_segmented), finest mesh level (LOD 0). Segments without a mesh are
  skipped.
  Away from the sample edges: a neuron is kept if it lies at least 50 um (x, y) and 30 um (z)
  inside the bounding box of all vessel-mesh vertices, so that its nearest vessel is not cut off
  by the edge of the sample.
  Distance: from the soma centre to the nearest vessel-mesh vertex (not to the vessel centre
  line). The vessel segmentation may miss some capillaries, so the distances are upper bounds.
  Same steps as our October 2026 measurement (science-shorts data/fetch-seg.js and
  blog/neurons-vessels/figs.py).
"""
import numpy as np

import _h01
from _tables import H01_NEURONS, h01_somas

VESSELS = _h01.BUCKET + "data/20210601/blood_vessels_segmented"
EDGE_XY_UM, EDGE_Z_UM = 50, 30
CELL_UM = 10.0


def nearest_distance(points, queries):
    """Exact distance from each query to its nearest point, using a uniform grid of CELL_UM boxes."""
    keys = np.floor(points / CELL_UM).astype(np.int64)
    order = np.lexsort(keys.T[::-1])
    keys, points = keys[order], points[order]
    uniq, start, count = np.unique(keys, axis=0, return_index=True, return_counts=True)
    grid = {tuple(k): points[s:s + c] for k, s, c in zip(uniq.tolist(), start, count)}
    shells = {}

    def shell(r):
        if r not in shells:
            rng = np.arange(-r, r + 1)
            o = np.stack(np.meshgrid(rng, rng, rng, indexing="ij"), -1).reshape(-1, 3)
            shells[r] = [tuple(x) for x in o[np.abs(o).max(axis=1) == r].tolist()]
        return shells[r]

    out = np.empty(len(queries))
    for i, q in enumerate(queries):
        k = np.floor(q / CELL_UM).astype(np.int64)
        best, r = np.inf, 0
        while best > (r - 1) * CELL_UM:      # boxes in shell r are at least (r - 1) boxes away
            cand = [grid[c] for c in ((k[0] + a, k[1] + b, k[2] + d) for a, b, d in shell(r))
                    if c in grid]
            if cand:
                best = min(best, np.sqrt(((np.vstack(cand) - q) ** 2).sum(axis=1)).min())
            r += 1
        out[i] = best
    return out


def main():
    state = _h01.gallery_state("blood_vessels")
    layer = next(l for l in state["layers"]
                 if "blood_vessels_segmented" in str(l.get("source")) and l.get("segments"))
    ids = layer["segments"]
    got = _h01.meshes(VESSELS, "blood_vessels_segmented", ids, 0)
    with_mesh = [v for v, f in (got[i] or (None, None) for i in ids) if v is not None and len(v)]
    verts = np.vstack(with_mesh) / 1000                                     # um
    print("vessel segments in the gallery state: %d, with a mesh: %d; LOD 0 vertices: %d"
          % (len(ids), len(with_mesh), len(verts)))

    rows = [r for r in h01_somas() if r["celltype"] in H01_NEURONS]
    somas = np.array([[int(r["x"]) * 8, int(r["y"]) * 8, int(r["z"]) * 33] for r in rows]) / 1000
    lo, hi = verts.min(axis=0), verts.max(axis=0)
    m = np.array([EDGE_XY_UM, EDGE_XY_UM, EDGE_Z_UM])
    inside = ((somas > lo + m) & (somas < hi - m)).all(axis=1)
    d = nearest_distance(verts, somas[inside])
    print("neurons in somas.csv: %d; away from the edges: %d" % (len(somas), inside.sum()))
    print("distance from soma centre to the nearest vessel-mesh vertex: median %.1f um, "
          "max %.0f um" % (np.median(d), d.max()))
    print("within 50 um: %d of %d = %.1f%% (within 30 um %.0f%%, within 20 um %.0f%%)"
          % ((d <= 50).sum(), len(d), 100 * (d <= 50).mean(), 100 * (d <= 30).mean(),
             100 * (d <= 20).mean()))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Card: inhibition-near-soma

Almost all inputs within 20 um of the cell body of one pyramidal neuron in the H01 human cortex
sample (c3 cell 6644185383) are inhibitory, in both public synapse releases.

Usage:  python inhibition-near-soma.py [cache_dir]

Needs: pip install DracoPy numpy   (to decode the cell's mesh, used to find the soma centre).
First run reads about 1 MB (byte ranges of three public shard files) and keeps it in cache_dir
(default: ./cache); under 10 seconds.

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0), gs://h01-release
  Synapses: data/<release>/c3/synapses/precomputed, the post_synaptic_cell index (every synapse
  whose postsynaptic segment is the cell). Releases 20210601 and 20210729 (the one that matches
  the paper). Synapse position = the annotation's postsynaptic point (voxels of 8 x 8 x 33 nm).
  Type: property "type" == 2 is excitatory, anything else inhibitory.
  Soma centre: from the cell's c3 mesh (data/20210601/c3, LOD 2): start at the centre of the
  10 x 10 x 10 um grid box holding the most mesh vertices, then 30 mean-shift steps over the
  vertices within 15 um. Same steps as our October 2026 tool (science-shorts
  data/fetch-scene.js and verify/h01-inputs.js).
  "Within 20 um" = straight-line distance from the soma centre below 20 um.
"""
import numpy as np

import _h01

CELL = "6644185383"
RADIUS_UM = 20


def soma_centre_nm(verts):
    """Densest 10 um box of the mesh vertices, then mean-shift (radius 15 um, 30 steps)."""
    keys = np.floor(verts / 10000).astype(np.int64)
    uniq, first, counts = np.unique(keys, axis=0, return_index=True, return_counts=True)
    best = uniq[np.flatnonzero(counts == counts.max())[np.argmin(first[counts == counts.max()])]]
    start = (best + 0.5) * 10000
    p = (verts - start) / 1000
    c = np.zeros(3)
    for _ in range(30):
        c = p[np.linalg.norm(p - c, axis=1) < 15].mean(axis=0)
    return start + c * 1000


def main():
    verts, _ = _h01.mesh(_h01.C3, "c3", CELL, 2)
    soma = soma_centre_nm(verts)
    print("cell %s: soma centre (nm) %s, from %d mesh vertices (LOD 2)"
          % (CELL, ", ".join("%.0f" % v for v in soma), len(verts)))
    for release in ("20210601", "20210729"):
        syn = _h01.synapses(release, CELL, "post_synaptic_cell")
        near = [s for s in syn
                if np.linalg.norm((np.array(s["post"]) - soma) / 1000) < RADIUS_UM]
        inh = sum(s["type"] == "inh" for s in near)
        print("release %s: %d input synapses (%d inhibitory); within %d um of the soma centre: "
              "%d, of which %d inhibitory = %.1f%%"
              % (release, len(syn), sum(s["type"] == "inh" for s in syn), RADIUS_UM,
                 len(near), inh, 100 * inh / len(near)))


if __name__ == "__main__":
    main()

"""Card: whorled-axon (H01 human temporal cortex, CC BY 4.0).

Measures the THICKNESS on the card (~1.6 um) of the flat, whorled axon coiled on a neuron's
cell body in the H01 gallery example "axon_whorl". Port of our October 2026 check on the finest
meshes. The card's SIZE (disc about 6 x 7 um, "about 7 um across") was read by eye from a
rendered face-on view of the finest mesh with a 2 um scale bar; it is not computed here.
Along the first two axes this measurement gives about 11 x 5 um, because a 6 um sphere also
takes in the axon running into and out of the whorl. (Method text corrected 2026-12-12,
CORRECTIONS.md case 15; the card value did not change.)

Usage:  python whorled-axon.py [cache_dir]
Needs: pip install DracoPy numpy

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0), gs://h01-release
  Gallery state "axon_whorl" lists 99 c3 segments. Two have a cell body in somas.csv
  (6485311589, the neuron the whorl sits on, and 33734721840, a neighbour); the other 97 are
  pieces of the whorled axon. Their finest meshes (LOD 0, data/20210601/c3) are used.
  Whorl centre: the gallery state's view position. Vertices of the 97 axon meshes within 6 um
  of it; principal axes of those vertices; extent along each axis = 98th minus 2nd percentile.
"""
import numpy as np

import _h01
from _tables import h01_somas

R_UM = 6


def main():
    state = _h01.gallery_state("axon_whorl")
    segs = next(l for l in state["layers"] if l.get("segments") and "c3" in str(l.get("source")))["segments"]
    with_soma = {r[k] for r in h01_somas() for k in ("c3_rep_strict", "c3_rep_manual")}
    cells = [s for s in segs if s in with_soma]
    axon = [s for s in segs if s not in with_soma]
    got = _h01.meshes(_h01.C3, "c3", axon, 0)
    v = np.vstack([m[0] for m in got.values() if m is not None]) / 1000
    print("gallery segments %d: with a cell body %s; axon pieces %d, LOD 0 %d vertices, %d triangles"
          % (len(segs), ", ".join(cells), len(axon), len(v), sum(len(m[1]) for m in got.values() if m)))
    centre = np.array(state["position"]) * np.array(_h01.VOXEL_NM) / 1000
    k = v[np.linalg.norm(v - centre, axis=1) < R_UM]
    x = k - k.mean(axis=0)
    w, vec = np.linalg.eigh(np.cov(x.T))
    pr = x @ vec[:, ::-1]
    ext = np.percentile(pr, 98, axis=0) - np.percentile(pr, 2, axis=0)
    print("axon vertices within %d um of the gallery view position: %d; extent (2-98%%) along the "
          "principal axes: %.1f x %.1f x %.2f um (the last = thickness)" % (R_UM, len(k), *ext))


if __name__ == "__main__":
    main()

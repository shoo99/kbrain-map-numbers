#!/usr/bin/env python3
"""Card: glia-on-neuron

How much of a glial cell's surface is pressed against a neuron's cell body, in the H01 public
gallery example "parasitic_glial".

Usage:  python glia-on-neuron.py [cache_dir]

Needs: pip install DracoPy numpy   (to decode the cell meshes).
First run reads about 12 MB (somas.csv, 6 MB, plus 6 MB of byte ranges of two mesh shard files)
and keeps it in cache_dir (default: ./cache); about 10 seconds.

H01 (Shapson-Coe et al. 2024, Science 384:eadk4858, CC BY 4.0), gs://h01-release
  Cells: the gallery state "parasitic_glial" (gallery.html: "Many glial cells appear "glued" to
  onto large pyramidal cells") lists three c3 segments: the pyramidal neuron 2104939055 and two
  glial cells (MG_OPC in somas.csv). The card is about the glial cell whose cell body touches the
  neuron's, 3036468700 (the other one, 2934875093, is 47 um away).
  Meshes (data/20210601/c3): glial cell at LOD 0 (finest), neuron at LOD 1 (the next level; the
  neuron's LOD 0 mesh is 7.4 million vertices). These are the levels of our October 2026
  measurement; with the neuron at LOD 0 as well the result is 246 um2 (8.0%) and 5.4%.
  Soma centres: somas.csv (row whose c3_rep_strict is the segment), voxels of 8 x 8 x 33 nm.
  Contact: a glial triangle counts as touching when all three of its vertices lie within 0.25 um
  of a neuron mesh vertex (neuron vertices within 40 um of the neuron's soma centre). Glial
  surface = sum of triangle areas.
  Share of the neuron's cell body: neuron mesh vertices within 12 um of its soma centre that lie
  within 0.25 um of a glial vertex, as a share of those vertices (a vertex count, not an area).
  Added 2026-12-23: the same share as an area, from the neuron's triangles within 12 um; and where
  the glial contact lies, by the distance of each touching glial triangle from the neuron's soma
  centre.
"""
import numpy as np

import _h01
from _tables import h01_somas

NEURON, GLIA = "2104939055", "3036468700"
TOUCH_UM = 0.25


def within(points, queries, r, chunk=200000):
    """For each query: is any point closer than r? Exact, using a grid of r-sized boxes."""
    lo = np.floor(np.minimum(points.min(0), queries.min(0)) / r).astype(np.int64) - 1
    pk = np.floor(points / r).astype(np.int64) - lo
    n = pk.max(0) + 2
    n = np.maximum(n, (np.floor(queries / r).astype(np.int64) - lo).max(0) + 2)

    def enc(k):
        return (k[:, 0] * n[1] + k[:, 1]) * n[2] + k[:, 2]
    order = np.argsort(enc(pk), kind="stable")
    skeys, spts = enc(pk)[order], points[order]
    out = np.zeros(len(queries), dtype=bool)
    offs = np.stack(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing="ij"), -1).reshape(-1, 3)
    for s in range(0, len(queries), chunk):
        q = queries[s:s + chunk]
        qk = np.floor(q / r).astype(np.int64) - lo
        hit = np.zeros(len(q), dtype=bool)
        for o in offs:
            key = enc(qk + o)
            a = np.searchsorted(skeys, key, "left")
            b = np.searchsorted(skeys, key, "right")
            cnt = b - a
            m = (cnt > 0) & ~hit
            if not m.any():
                continue
            qi = np.repeat(np.flatnonzero(m), cnt[m])
            first = np.repeat(np.cumsum(cnt[m]) - cnt[m], cnt[m])
            pi = np.repeat(a[m], cnt[m]) + np.arange(len(qi)) - first
            close = ((spts[pi] - q[qi]) ** 2).sum(1) < r * r
            hit[qi[close]] = True
        out[s:s + chunk] = hit
    return out


def area(v, t):
    return 0.5 * np.linalg.norm(np.cross(v[t[:, 1]] - v[t[:, 0]], v[t[:, 2]] - v[t[:, 0]]), axis=1)


def main():
    state = _h01.gallery_state("parasitic_glial")
    segs = next(l for l in state["layers"] if l.get("segments"))["segments"]
    assert NEURON in segs and GLIA in segs, segs
    rows = {r["c3_rep_strict"]: r for r in h01_somas()}
    soma = {i: np.array([int(rows[i]["x"]) * 8, int(rows[i]["y"]) * 8, int(rows[i]["z"]) * 33]) / 1000
            for i in (NEURON, GLIA)}
    print("gallery segments %s; %s is %s, %s is %s; soma centres %.1f um apart"
          % (", ".join(segs), NEURON, rows[NEURON]["celltype"], GLIA, rows[GLIA]["celltype"],
             np.linalg.norm(soma[NEURON] - soma[GLIA])))

    nv, nt = _h01.mesh(_h01.C3, "c3", NEURON, 1)
    gv, gt = _h01.mesh(_h01.C3, "c3", GLIA, 0)
    nv, gv = nv / 1000, gv / 1000                                            # um
    print("meshes: neuron LOD 1 %d vertices, glial cell LOD 0 %d vertices / %d triangles"
          % (len(nv), len(gv), len(gt)))

    near_n = nv[np.linalg.norm(nv - soma[NEURON], axis=1) < 40]
    touch = within(near_n, gv, TOUCH_UM)
    a = area(gv, gt)
    tri_touch = touch[gt].all(axis=1)
    print("glial surface %.0f um2; within %.2f um of the neuron: %.0f um2 (%.0f%%)"
          % (a.sum(), TOUCH_UM, a[tri_touch].sum(), 100 * a[tri_touch].sum() / a.sum()))
    # Added 2026-12-23: where on the neuron that contact lies. Each touching glial triangle is
    # placed by the distance of its centre from the neuron's soma centre.
    dc = np.linalg.norm(gv[gt[tri_touch]].mean(axis=1) - soma[NEURON], axis=1)
    at = a[tri_touch]
    print("  of that, within 16 um of the neuron's soma centre: %.0f um2 (%.0f%%); farther out: %.0f um2"
          % (at[dc < 16].sum(), 100 * at[dc < 16].sum() / at.sum(), at[dc >= 16].sum()))
    print("  by distance from the neuron's soma centre (um: um2): %s"
          % ", ".join("%d-%d: %.0f" % (x, x + 4, at[(dc >= x) & (dc < x + 4)].sum()) for x in range(0, 40, 4)))

    body = nv[np.linalg.norm(nv - soma[NEURON], axis=1) < 12]
    covered = within(gv, body, TOUCH_UM)
    print("neuron vertices within 12 um of its soma centre: %d; within %.2f um of the glial cell: "
          "%d (%.1f%%)" % (len(body), TOUCH_UM, covered.sum(), 100 * covered.mean()))

    # Added 2026-12-23: the same share as an area. Neuron triangles whose three vertices lie
    # within 12 um of its soma centre; covered when all three vertices lie within 0.25 um of the
    # glial cell.
    inb = np.linalg.norm(nv - soma[NEURON], axis=1) < 12
    tb = nt[inb[nt].all(axis=1)]
    idx = np.flatnonzero(inb)
    cov = np.zeros(len(nv), dtype=bool)
    cov[idx] = within(gv, nv[idx], TOUCH_UM)
    na = area(nv, tb)
    nc = cov[tb].all(axis=1)
    print("neuron surface within 12 um of its soma centre: %.0f um2; covered by the glial cell "
          "(all three vertices within %.2f um): %.0f um2 (%.1f%%)"
          % (na.sum(), TOUCH_UM, na[nc].sum(), 100 * na[nc].sum() / na.sum()))


if __name__ == "__main__":
    main()

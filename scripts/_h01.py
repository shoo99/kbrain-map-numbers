"""Shared helpers for the H01 card scripts that read the public precomputed volumes.

H01 (human temporal cortex): Shapson-Coe et al. 2024, Science 384:eadk4858, data CC BY 4.0,
public bucket gs://h01-release (read over HTTPS: https://storage.googleapis.com/h01-release/...).

What this reads (Neuroglancer "precomputed" formats, read directly over HTTP):
  - uint64 sharded v1 indexes (identity or murmurhash3_x86_128 hash, gzip): synapse annotations
    by related cell, and mesh manifests;
  - multi-resolution Draco meshes (neuroglancer_multilod_draco): level of detail (LOD) 0 is the
    finest, higher LODs are coarser;
  - synapse annotations (LINE: pre point, post point; property "type": 2 = excitatory, else inhibitory).

Needs: pip install DracoPy numpy   (DracoPy decodes the Draco mesh fragments; it imports numpy
but does not install it.)

Small whole files (info JSONs, gallery states) go through _tables.fetch(), so their SHA-256 is
checked against checksums.json. Shard files are hundreds of MB, so only the byte ranges that are
needed are read (HTTP Range) and cached under <cache_dir>/h01_ranges/. For every shard file that is
read, the bucket's object generation and whole-object MD5 (from the response headers) are written
to <cache_dir>/h01_ranges/objects.json, so a later run can tell whether a shard has been replaced.
"""
import concurrent.futures
import gzip
import hashlib
import json
import os
import struct
import sys
import threading
import time
import urllib.request

from _tables import cache_dir, fetch

BUCKET = "https://storage.googleapis.com/h01-release/"
C3 = BUCKET + "data/20210601/c3"
GALLERY = BUCKET + "assets/neuroglancer_states/20210601/gallery/"
VOXEL_NM = (8, 8, 33)          # c3 segmentation, somas.csv and synapse coordinates

_lock = threading.Lock()
_objects = None


def _gunzip_maybe(b):
    return gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b


def fetch_json(url, name):
    """Whole JSON file through _tables.fetch (SHA-256 checked); gzip-stored files are unpacked."""
    with open(fetch(url, name), "rb") as f:
        return json.loads(_gunzip_maybe(f.read()).decode("utf-8"))


def gallery_state(name):
    """Neuroglancer state of one H01 gallery entry (as linked from gallery.html)."""
    return fetch_json(GALLERY + name + ".json", "h01_gallery_" + name + ".json")


def _note_object(url, headers):
    global _objects
    gen = headers.get("x-goog-generation")
    md5 = None
    for h in (headers.get_all("x-goog-hash") or []):
        for part in h.split(","):
            part = part.strip()
            if part.startswith("md5="):
                md5 = part[4:]
    path = os.path.join(cache_dir(), "h01_ranges", "objects.json")
    with _lock:
        if _objects is None:
            _objects = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else {}
        old = _objects.get(url)
        if old and gen and old.get("generation") != gen:
            sys.exit("%s changed in the bucket (generation %s, cached ranges are from %s); "
                     "delete %s to recount" % (url, gen, old.get("generation"),
                                               os.path.join(cache_dir(), "h01_ranges")))
        if not old:
            _objects[url] = {"generation": gen, "md5": md5}
            with open(path + ".part", "w", encoding="utf-8") as f:
                json.dump(_objects, f, indent=1, sort_keys=True)
            os.replace(path + ".part", path)


_key_locks = {}


def get_range(url, start, end):
    """Bytes [start, end) of url, cached on disk. Returns None for a missing file (404)."""
    key = hashlib.sha1(("%s#%d-%d" % (url, start, end)).encode()).hexdigest()
    with _lock:
        lk = _key_locks.setdefault(key, threading.Lock())
    with lk:                                         # one thread per byte range
        return _get_range(url, start, end, key)


def _get_range(url, start, end, key):
    d = os.path.join(cache_dir(), "h01_ranges")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, key)
    if os.path.exists(path):
        with open(path, "rb") as f:
            return f.read()
    if os.path.exists(path + ".404"):
        return None
    req = urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % (start, end - 1)})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                b = r.read()
                _note_object(url, r.headers)
            break
        except urllib.error.HTTPError as e:
            if e.code == 404:
                open(path + ".404", "w").close()
                return None
            if attempt == 4:
                raise
        except OSError:
            if attempt == 4:
                raise
        time.sleep(2 * (attempt + 1))
    if len(b) != end - start:
        sys.exit("short read %s [%d, %d): got %d bytes" % (url, start, end, len(b)))
    with open(path + ".part", "wb") as f:
        f.write(b)
    os.replace(path + ".part", path)
    return b


# --- uint64 sharded v1 -------------------------------------------------------------------------

def _rotl(x, r):
    return ((x << r) | (x >> (32 - r))) & 0xFFFFFFFF


def _fmix(h):
    h ^= h >> 16
    h = (h * 0x85EBCA6B) & 0xFFFFFFFF
    h ^= h >> 13
    h = (h * 0xC2B2AE35) & 0xFFFFFFFF
    h ^= h >> 16
    return h


def murmur64(key):
    """Low 64 bits of MurmurHash3_x86_128 (seed 0) of the 8-byte little-endian key."""
    c1, c2, c3 = 0x239B961B, 0xAB0E9789, 0x38B34AE5
    lo, hi = key & 0xFFFFFFFF, key >> 32
    k2 = (hi * c2) & 0xFFFFFFFF
    k2 = _rotl(k2, 16)
    k2 = (k2 * c3) & 0xFFFFFFFF
    h2 = k2
    k1 = (lo * c1) & 0xFFFFFFFF
    k1 = _rotl(k1, 15)
    k1 = (k1 * c2) & 0xFFFFFFFF
    h1 = k1
    h3 = h4 = 0
    h1 ^= 8; h2 ^= 8; h3 ^= 8; h4 ^= 8
    h1 = (h1 + h2 + h3 + h4) & 0xFFFFFFFF
    h2 = (h2 + h1) & 0xFFFFFFFF
    h3 = (h3 + h1) & 0xFFFFFFFF
    h4 = (h4 + h1) & 0xFFFFFFFF
    h1, h2, h3, h4 = _fmix(h1), _fmix(h2), _fmix(h3), _fmix(h4)
    h1 = (h1 + h2 + h3 + h4) & 0xFFFFFFFF
    h2 = (h2 + h1) & 0xFFFFFFFF
    return h1 | (h2 << 32)


def shard_read(base, sh, seg_id):
    """Data stored for seg_id in a sharded volume: (bytes, absolute start in shard file, shard url)."""
    seg_id = int(seg_id)
    k = seg_id >> sh["preshift_bits"]
    hashed = k if sh["hash"] == "identity" else murmur64(k)
    mini = hashed & ((1 << sh["minishard_bits"]) - 1)
    shard = (hashed >> sh["minishard_bits"]) & ((1 << sh["shard_bits"]) - 1)
    url = "%s/%0*x.shard" % (base, -(-sh["shard_bits"] // 4), shard)
    idx_len = 16 * (1 << sh["minishard_bits"])
    ent = get_range(url, mini * 16, mini * 16 + 16)
    if ent is None:
        return None
    s, e = struct.unpack("<QQ", ent)
    if e <= s:
        return None
    mi = get_range(url, idx_len + s, idx_len + e)
    if sh.get("minishard_index_encoding") == "gzip":
        mi = gzip.decompress(mi)
    n = len(mi) // 24
    vals = struct.unpack("<%dQ" % (3 * n), mi)
    cid = off = 0
    for i in range(n):
        cid += vals[i]
        off += vals[n + i]
        size = vals[2 * n + i]
        if cid == seg_id:
            start = idx_len + off
            buf = get_range(url, start, start + size)
            if sh.get("data_encoding") == "gzip":
                buf = gzip.decompress(buf)
            return buf, start, url
        off += size
    return None


# --- multi-LOD Draco meshes --------------------------------------------------------------------

_info_cache = {}


def _seg_infos(seg_url, tag):
    if seg_url not in _info_cache:
        info = fetch_json(seg_url + "/info", "h01_%s_info.json" % tag)
        mdir = seg_url + "/" + info.get("mesh", "mesh")
        minfo = fetch_json(mdir + "/info", "h01_%s_mesh_info.json" % tag)
        _info_cache[seg_url] = (mdir, minfo)
    return _info_cache[seg_url]


def mesh(seg_url, tag, seg_id, lod):
    """One LOD of a segment's mesh: (vertices in nm as float64 N x 3, triangles as int64 M x 3).

    lod 0 is the finest; a lod beyond the coarsest is clamped to the coarsest (like the
    original tool). Returns None if the segment has no mesh. tag names the cached info files.
    """
    import DracoPy
    import numpy as np
    mdir, mi = _seg_infos(seg_url, tag)
    r = shard_read(mdir, mi["sharding"], seg_id)
    if r is None:
        return None
    m, start, url = r
    p = 0

    def take(fmt, n):
        nonlocal p
        v = struct.unpack_from("<%d%s" % (n, fmt), m, p)
        p += 4 * n
        return v
    chunk = take("f", 3)
    origin = take("f", 3)
    nl = take("I", 1)[0]
    take("f", nl)                                   # lod_scales (not needed)
    voff = [take("f", 3) for _ in range(nl)]
    nfr = take("I", nl)
    lods = []
    for l in range(nl):
        fp = [take("I", nfr[l]) for _ in range(3)]
        sizes = take("I", nfr[l])
        lods.append((fp, sizes))
    total = sum(sum(s) for _, s in lods)
    lod = min(lod, nl - 1)
    before = sum(sum(lods[l][1]) for l in range(lod))
    fp, sizes = lods[lod]
    nbytes = sum(sizes)
    data_start = start - total + before
    blob = get_range(url, data_start, data_start + nbytes) if nbytes else b""
    T = np.array(mi["transform"], dtype=np.float64).reshape(3, 4)
    q = 2 ** mi.get("vertex_quantization_bits", 10) - 1
    cs = np.array(chunk, dtype=np.float64) * 2 ** lod
    base = np.array(origin, dtype=np.float64) + np.array(voff[lod], dtype=np.float64)
    P, F, o, nv = [], [], 0, 0
    for i, sz in enumerate(sizes):
        if not sz:
            continue
        d = DracoPy.decode(blob[o:o + sz])
        o += sz
        pts = np.asarray(d.points, dtype=np.float64).reshape(-1, 3)
        g = base + cs * (np.array([fp[0][i], fp[1][i], fp[2][i]], dtype=np.float64) + pts / q)
        P.append(g @ T[:, :3].T + T[:, 3])
        F.append(np.asarray(d.faces, dtype=np.int64).reshape(-1, 3) + nv)
        nv += len(pts)
    if not P:
        return np.zeros((0, 3)), np.zeros((0, 3), dtype=np.int64)
    return np.vstack(P), np.vstack(F)


def meshes(seg_url, tag, ids, lod, workers=16):
    """mesh() for many segments in parallel; returns {id: (verts, tris) or None} in input order."""
    _seg_infos(seg_url, tag)                         # read the info files once, before the threads
    with concurrent.futures.ThreadPoolExecutor(workers) as ex:
        out = list(ex.map(lambda i: mesh(seg_url, tag, i, lod), ids))
    return dict(zip(ids, out))


# --- synapses ----------------------------------------------------------------------------------

def synapses(release, cell_id, rel="post_synaptic_cell"):
    """Synapses of one c3 cell from a synapse release (e.g. "20210601" or "20210729").

    rel = post_synaptic_cell: the cell's inputs; pre_synaptic_cell: its outputs.
    Returns a list of dicts: pre, post (nm), type ("exc" if property type == 2 else "inh"), id.
    """
    base = BUCKET + "data/%s/c3/synapses/precomputed" % release
    info = fetch_json(base + "/info", "h01_synapses_%s_info.json" % release)
    r = next(x for x in info["relationships"] if x["id"] == rel)
    got = shard_read(base + "/" + r["key"], r["sharding"], cell_id)
    if got is None:
        return []
    buf = got[0]
    n = struct.unpack_from("<Q", buf, 0)[0]
    out = []
    for i in range(n):
        o = 8 + i * 28                      # LINE (6 x float32) + type (uint32)
        x = struct.unpack_from("<6fI", buf, o)
        out.append({"pre": (x[0] * 8, x[1] * 8, x[2] * 33), "post": (x[3] * 8, x[4] * 8, x[5] * 33),
                    "type": "exc" if x[6] == 2 else "inh"})
    ids = struct.unpack_from("<%dQ" % n, buf, 8 + n * 28)
    for s, i in zip(out, ids):
        s["id"] = i
    return out

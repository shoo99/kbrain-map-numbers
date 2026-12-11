"""Shared helpers: download and read the two public cell tables.

H01 (human temporal cortex): somas.csv, c3 release.
  Shapson-Coe et al. 2024, Science 384:eadk4858, data CC BY 4.0.
MICrONS (mouse visual cortex): aibs_cell_info, materialization v1300.
  MICrONS Consortium 2025, Nature 640:435. The table has no header row;
  column names come from aibs_cell_info_header.csv in the same folder.

Male CNS (fruit fly): segment-properties files under
  gs://flyem-male-cns/v1.0/segmentation/<name>/info, Berg et al. 2026, Cell, CC BY.

Python 3 standard library only. Files are kept in a cache folder
(first command-line argument, default ./cache).

Every downloaded file is checked against the SHA-256 pinned in checksums.json
(same folder as this file). A file whose hash differs stops the script: the
public file has changed since the card was counted, so the card may not apply to it.
"""
import csv
import gzip
import hashlib
import io
import json
import os
import sys
import urllib.request

H01_SOMAS = "https://storage.googleapis.com/h01-release/data/20210601/c3/tables/somas.csv"
MICRONS = "https://storage.googleapis.com/mat_dbs/public/minnie65_phase3_v1/v1300/"

MCNS = "https://storage.googleapis.com/flyem-male-cns/v1.0/segmentation/"
CHECKSUMS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "checksums.json")

H01_NEURONS = {"PYRAMIDAL", "SPINY_ATYPICAL", "SPINY_STELLATE", "INTERNEURON",
               "UNCLASSIFIED_NEURON"}
H01_LAYERS = ["Layer %d" % i for i in range(1, 7)]


def cache_dir():
    d = sys.argv[1] if len(sys.argv) > 1 else "cache"
    os.makedirs(d, exist_ok=True)
    return d


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _pinned():
    if not os.path.exists(CHECKSUMS):
        return {}
    with open(CHECKSUMS, encoding="utf-8") as f:
        return json.load(f)["files"]


def fetch(url, name=None):
    """Download url once into the cache (as name, default its last path part) and check its SHA-256."""
    name = name or url.rsplit("/", 1)[1]
    path = os.path.join(cache_dir(), name)
    if not os.path.exists(path):
        print("downloading", url, file=sys.stderr)
        urllib.request.urlretrieve(url, path + ".part")
        os.replace(path + ".part", path)
    pinned = _pinned().get(name)
    got = sha256(path)
    if pinned is None:
        print("note: no pinned checksum for %s (sha256 %s)" % (name, got), file=sys.stderr)
    elif got != pinned["sha256"]:
        sys.exit("checksum mismatch for %s: got %s, pinned %s (%s). The public file has changed "
                 "since the cards were counted; delete the cached copy only if you mean to recount."
                 % (name, got, pinned["sha256"], pinned["url"]))
    return path


def mcns_load(name):
    """Male CNS v1.0 segment properties <name>/info (cached as mcns_<name>.json): the "inline" block."""
    with open(fetch(MCNS + name + "/info", "mcns_" + name + ".json"), encoding="utf-8") as f:
        return json.load(f)["inline"]


def h01_somas():
    """List of dicts with keys soma_id, x, y, z, celltype, layer, ..."""
    with open(fetch(H01_SOMAS), newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def microns_cells():
    """List of dicts keyed by the official column names (all values are strings)."""
    with open(fetch(MICRONS + "aibs_cell_info_header.csv"), encoding="utf-8") as f:
        names = [line.split(",")[0] for line in f.read().splitlines() if line]
    rows = []
    with gzip.open(fetch(MICRONS + "aibs_cell_info.csv.gz"), "rb") as g:
        for row in csv.reader(io.TextIOWrapper(g, encoding="utf-8", newline="")):
            if len(row) != len(names):
                sys.exit("row has %d columns, header has %d" % (len(row), len(names)))
            rows.append(dict(zip(names, row)))
    return rows


def pct(a, b):
    return "%d of %d = %.1f%%" % (a, b, 100 * a / b)

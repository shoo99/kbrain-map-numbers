"""Shared helpers: download-once cache for public Male CNS release files.

All files come from the public bucket gs://flyem-male-cns (CC BY), via
https://storage.googleapis.com/flyem-male-cns/<path>. They are cached in
./data next to this script. Nothing larger than ~40 MB is fetched.
"""
import collections
import hashlib
import json
import os
import sys
import urllib.request

import arrow_lite

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
GCS = "https://storage.googleapis.com/flyem-male-cns/"

FILES = {
    # local name: bucket path
    "body-annotations-v1.0.feather":
        "v1.0/connectome-data/flat-connectome/body-annotations-male-cns-v1.0-minconf-0.5.feather",
    "body-annotations-v0.9.feather":
        "v0.9/connectome-data/flat-connectome/body-annotations-male-cns-v0.9-minconf-0.5.feather",
    "tags_property-v1.0.json": "v1.0/segmentation/tags_property/info",
    "comprehensive_properties-v1.0.json": "v1.0/segmentation/comprehensive_properties/info",
    "Neuprint_Meta_debug-v1.0.json": "v1.0/database/neuprint-inputs/Neuprint_Meta_debug.json",
}
DIMORPHISM_PAGE = ("dimorphism_overview.html",
                   "https://male-cns.janelia.org/build/dimorphism_overview/")


def fetch(name, url=None):
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, name)
    if not os.path.exists(path):
        url = url or GCS + FILES[name]
        print("downloading", url, file=sys.stderr)
        req = urllib.request.Request(url, headers={"User-Agent": "repro-audit"})
        with urllib.request.urlopen(req) as r, open(path + ".part", "wb") as f:
            f.write(r.read())
        os.replace(path + ".part", path)
    pins = os.path.join(HERE, "checksums.json")
    if os.path.exists(pins):
        with open(pins, encoding="utf-8") as f:
            pin = json.load(f)["files"].get(name)
        if pin:
            h = hashlib.sha256()
            with open(path, "rb") as f:
                for block in iter(lambda: f.read(1 << 20), b""):
                    h.update(block)
            if h.hexdigest() != pin["sha256"]:
                sys.exit("checksum mismatch for %s: the public file has changed since the counts were made" % name)
    return path


def annotations(version, columns=None):
    """Rows (dicts) of body-annotations-male-cns-<version>-minconf-0.5.feather."""
    n, cols = arrow_lite.read_feather(fetch("body-annotations-%s.feather" % version), columns)
    names = list(cols)
    return [dict(zip(names, v)) for v in zip(*cols.values())]


def json_file(name):
    with open(fetch(name), encoding="utf-8") as f:
        return json.load(f)


def types_of(rows):
    """type name -> list of rows, for bodies that have a superclass and a type."""
    t = collections.defaultdict(list)
    for r in rows:
        if r.get("superclass") and r.get("type"):
            t[r["type"]].append(r)
    return t

#!/usr/bin/env python3
"""Reproducibility check, H01: total and excitatory/inhibitory split of synapses.

Sums num_incoming_excitatory and num_incoming_inhibitory over every per-segment count table of the
public H01 release (gs://h01-release/data/20210601/c3/tables/segments/counts*.csv.gz, 452 files,
about 3.7 GB compressed, streamed, nothing is kept on disk) and compares with the paper.
Paper (Shapson-Coe et al. 2024, Science 384:eadk4858, published version; same numbers in the author
manuscript): 149,871,669 synapses, of which 111,272,315 classified excitatory and 38,599,354 inhibitory.
Usage: python h01_synapse_counts.py
"""
import gzip
import io
import json
import time
import urllib.request

BUCKET = "https://storage.googleapis.com/storage/v1/b/h01-release/o?prefix=data/20210601/c3/tables/segments/counts"
BASE = "https://storage.googleapis.com/h01-release/"
PAPER = {"total": 149871669, "exc": 111272315, "inh": 38599354}

names, token = [], None
while True:
    url = BUCKET + ("&pageToken=" + token if token else "")
    j = json.load(urllib.request.urlopen(url))
    names += [i["name"] for i in j.get("items", [])]
    token = j.get("nextPageToken")
    if not token:
        break
exc = inh = rows = 0
for k, n in enumerate(names, 1):
    for attempt in range(5):  # a stalled download is retried from the start of that file
        try:
            e = i = c = 0
            with urllib.request.urlopen(BASE + n, timeout=60) as r, gzip.GzipFile(fileobj=r) as g:
                f = io.TextIOWrapper(g, encoding="utf-8")
                head = f.readline().strip().split(",")
                ie, ii = head.index("num_incoming_excitatory"), head.index("num_incoming_inhibitory")
                for line in f:
                    p = line.split(",")
                    e += int(p[ie]); i += int(p[ii]); c += 1
            break
        except (OSError, EOFError) as err:
            print("retry %s (%s)" % (n, err), flush=True); time.sleep(5)
    else:
        raise SystemExit("failed: " + n)
    exc += e; inh += i; rows += c
    if k % 50 == 0:
        print("%d/%d files" % (k, len(names)), flush=True)
tot = exc + inh
print("files %d, segment rows %d" % (len(names), rows))
print("public:  total %d, excitatory %d (%.2f%%), inhibitory %d (%.2f%%)" % (tot, exc, 100 * exc / tot, inh, 100 * inh / tot))
pt = PAPER["total"]
print("paper:   total %d, excitatory %d (%.2f%%), inhibitory %d (%.2f%%)" % (pt, PAPER["exc"], 100 * PAPER["exc"] / pt, PAPER["inh"], 100 * PAPER["inh"] / pt))
print("difference: total %+d, excitatory %+d, inhibitory %+d" % (tot - pt, exc - PAPER["exc"], inh - PAPER["inh"]))

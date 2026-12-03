#!/usr/bin/env python3
"""Recount sex-specific / dimorphic / isomorphic cell types.

Paper claims checked (see results.md):
  Cell 2026 abstract: "8,069 isomorphic, 138 dimorphic, 289 male-specific, and 71 female-specific types"
  bioRxiv abstract:   "7,205 isomorphic, 114 dimorphic, 262 male-specific and 69 female-specific types"
  Janelia project page: "262 sex-specific and 114 sexually dimorphic cell types"

The release has a per-body `dimorphism` field with four values (male-specific,
potentially male-specific, sexually dimorphic, potentially sexually dimorphic)
and a per-body `flywireType` field. Female-specific types cannot exist in a male
dataset, so for those we only count the companion website's list.
We print several candidate definitions; none is claimed to be the paper's.
"brain" here = a type with at least one body whose superclass is not a VNC-only
superclass (vnc_*, ascending_neuron, sensory_ascending, efferent_ascending).
Usage: python recount_dimorphism.py
"""
import re

from mcns_common import DIMORPHISM_PAGE, annotations, fetch, types_of

VNC = ("ascending_neuron", "sensory_ascending", "efferent_ascending")
MS, PMS = "male-specific", "potentially male-specific"
SD, PSD = "sexually dimorphic", "potentially sexually dimorphic"


def is_brain(bodies):
    return any(not (b["superclass"].startswith("vnc") or b["superclass"] in VNC) for b in bodies)


def dims(bodies):
    return {b["dimorphism"] for b in bodies} - {None}


def show(label, T, pred):
    sel = [t for t, v in T.items() if pred(v)]
    print("  %-52s %5d   brain: %5d" % (label, len(sel), sum(1 for t in sel if is_brain(T[t]))))
    return sel


for ver in ("v1.0", "v0.9"):
    rows = annotations(ver, ["type", "superclass", "dimorphism", "flywireType"])
    T = types_of(rows)
    print("=== release", ver, "- distinct types:", len(T))
    show("types with any body 'male-specific'", T, lambda v: MS in dims(v))
    show("types with any body 'potentially male-specific'", T, lambda v: PMS in dims(v))
    show("types with male-specific OR potentially", T, lambda v: dims(v) & {MS, PMS})
    show("types with any body 'sexually dimorphic'", T, lambda v: SD in dims(v))
    show("types with any body 'potentially sexually dimorphic'", T, lambda v: PSD in dims(v))
    show("types with dimorphic OR potentially", T, lambda v: dims(v) & {SD, PSD})
    show("types with a flywireType on any body", T, lambda v: any(b["flywireType"] for b in v))
    show("  ... and no dimorphism value", T, lambda v: any(b["flywireType"] for b in v) and not dims(v))
    print("  types with more than one dimorphism value:", sum(1 for v in T.values() if len(dims(v)) > 1))
    print()

# Companion website (male-cns.janelia.org) Dimorphism Explorer, "By Terminal Type" tab
with open(fetch(*DIMORPHISM_PAGE), encoding="utf-8") as f:
    html = f.read()
seg = html[html.find('data-tabs="2:3"'):]
labels = re.findall(r'<label for="__tabbed_2_\d">([^<]+)</label>', seg)[:3]
seg = seg[seg.find('<div class="tabbed-content">'):]
blocks = re.split(r'<div class="tabbed-block">', seg)[1:4]
print("=== male-cns.janelia.org/build/dimorphism_overview/ (fetched 2026-12-04)")
T = types_of(annotations("v1.0", ["type", "superclass", "dimorphism"]))
for lab, b in zip(labels, blocks):
    names = re.findall(r'<a href="[^"]*">([^<]+)</a>', b[:b.find("</ul>")])
    u = set(names)
    print("  %-28s entries: %3d  unique: %3d  found as v1.0 type: %3d" %
          (lab, len(names), len(u), sum(1 for n in u if n in T)))

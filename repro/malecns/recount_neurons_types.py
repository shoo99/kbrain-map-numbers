#!/usr/bin/env python3
"""Recount neurons, cell types and fru/dsx neurons in the public Male CNS release.

Paper claims checked (see results.md):
  Cell 2026 abstract: "166,700 neurons", "11,710 neuron types"   -> release v1.0
  bioRxiv abstract:   "166,691 neurons", "11,691 types"           -> release v0.9
Also explains why the neuroglancer segment-property files (tags_property,
comprehensive_properties) hold only ~165k bodies.

Definitions used here (ours, not the paper's):
  neuron = a body whose `superclass` annotation is non-empty
  type   = a distinct non-empty `type` string on such a body
Usage: python recount_neurons_types.py
"""
import collections
import re

from mcns_common import annotations, json_file, types_of

C = collections.Counter
COLS = ["bodyId", "status", "statusLabel", "superclass", "type", "fruDsx"]

for ver in ("v1.0", "v0.9"):
    rows = annotations(ver, COLS)
    print("=== release", ver, "body-annotations rows:", len(rows))
    print("status:", C(r["status"] for r in rows).most_common())
    neu = [r for r in rows if r["superclass"]]
    print("bodies with a superclass (neurons):", len(neu))
    traced = [r for r in rows if r["status"] == "Traced"]
    print("bodies with status Traced:", len(traced),
          "| of these without superclass:", sum(1 for r in traced if not r["superclass"]))
    other = [r for r in neu if r["status"] != "Traced"]
    print("neurons whose status is not Traced:", len(other))
    print("   by (status, statusLabel):", C((r["status"], r["statusLabel"]) for r in other).most_common())
    print("   by type (top 5):", C(r["type"] for r in other).most_common(5))
    T = types_of(rows)
    print("distinct type names on neurons:", len(T))
    placeholder = [t for t in T if re.search(r"unclear|TBD", t)]
    print("   of which placeholder names containing 'unclear' or 'TBD':", len(placeholder))
    print("   distinct types without those placeholders:", len(T) - len(placeholder))
    print("   of which comma-joined names (e.g. 'A,B'):", sum(1 for t in T if "," in t))
    print("neurons without a type:", sum(1 for r in neu if not r["type"]))
    fd = C(r["fruDsx"] for r in neu if r["fruDsx"])
    print("neurons with a fruDsx annotation:", sum(fd.values()), dict(fd))
    print()

# Segment-property files used by neuroglancer (and by our earlier scripts)
print("=== v1.0 segment-property files")
cp = json_file("comprehensive_properties-v1.0.json")["inline"]
tp = json_file("tags_property-v1.0.json")["inline"]
for name, inl in (("comprehensive_properties", cp), ("tags_property", tp)):
    P = [p for p in inl["properties"] if p["id"] == "tags"][0]
    tags = P["tags"]
    sup = {i for i, t in enumerate(tags) if t.startswith("superclass:")}
    stat = C(tags[z] for v in P["values"] for z in v if tags[z].startswith("status:"))
    n_sup = sum(1 for v in P["values"] if sup & set(v))
    print(name, "ids:", len(inl["ids"]), "| with superclass tag:", n_sup,
          "| without:", len(inl["ids"]) - n_sup, "| status tags:", dict(stat))
rows = annotations("v1.0", COLS)
traced_ids = {r["bodyId"] for r in rows if r["status"] == "Traced"}
ids = {int(x) for x in cp["ids"]}
print("comprehensive_properties ids == Traced bodies in feather:", ids == traced_ids)
print("tags_property ids subset of those:", {int(x) for x in tp["ids"]} <= traced_ids)

# Counts stated by the release itself (neuPrint metadata)
meta = json_file("Neuprint_Meta_debug-v1.0.json")
desc = meta["description"]
print()
print("=== v1.0 neuPrint metadata")
print("description line:", [l for l in desc.splitlines() if "neurons" in l])
print("totalPreCount:", meta["totalPreCount"], "totalPostCount:", meta["totalPostCount"])

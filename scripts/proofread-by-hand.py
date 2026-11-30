#!/usr/bin/env python3
"""Card: proofread-by-hand (mouse part)

How many neurons of the MICrONS mouse map have a hand-proofread axon.

Usage:  python proofread-by-hand.py [cache_dir]

Python 3 standard library only. Downloads about 8 MB on first run and
keeps the files in cache_dir (default: ./cache).

MICrONS (MICrONS Consortium 2025, Nature 640:435)
  aibs_cell_info, materialization v1300. Column names come from
  aibs_cell_info_header.csv. Neurons = broad_type "excitatory" or
  "inhibitory". Columns axon_cleaned / dendrite_cleaned ("t" or "f") and
  axon_strategy / dendrite_strategy (text).

The human part of the card (104 proofread H01 neurons, median 223 minutes
each) comes from the H01 supplementary materials, p. 17, not from a table.
"""
import collections

from _tables import microns_cells


def main():
    n = 0
    clean = collections.Counter()
    strategy = collections.Counter()
    for row in microns_cells():
        if row["broad_type"] not in ("excitatory", "inhibitory"):
            continue
        n += 1
        clean[("axon", row["axon_cleaned"])] += 1
        clean[("dendrite", row["dendrite_cleaned"])] += 1
        if row["axon_cleaned"] == "t":
            strategy[row["axon_strategy"]] += 1
    print("Neurons: %d" % n)
    for part in ("axon", "dendrite"):
        t = clean[(part, "t")]
        print("%s_cleaned = t: %d (%.1f%%)" % (part, t, 100 * t / n))
    print("axon_strategy among axon_cleaned = t: %s"
          % ", ".join("%s %d" % (k or "(empty)", v) for k, v in strategy.most_common()))


if __name__ == "__main__":
    main()

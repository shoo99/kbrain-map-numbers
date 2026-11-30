#!/usr/bin/env python3
"""Card: not-all-v1

How many neurons of the MICrONS mouse map are labelled primary visual
cortex (V1), and how many sit in the neighbouring visual areas.

Usage:  python not-all-v1.py [cache_dir]

Python 3 standard library only. Downloads about 8 MB on first run and
keeps the files in cache_dir (default: ./cache).

MICrONS (MICrONS Consortium 2025, Nature 640:435)
  aibs_cell_info, materialization v1300. Column names come from
  aibs_cell_info_header.csv. Neurons = broad_type "excitatory" or
  "inhibitory". Area = column visual_area, as given in the table.
"""
import collections

from _tables import microns_cells


def shares(counter):
    total = sum(counter.values())
    return total, ", ".join("%s %d (%.1f%%)" % (k or "(empty)", n, 100 * n / total)
                            for k, n in counter.most_common())


def main():
    neurons = collections.Counter()
    cells = collections.Counter()
    for row in microns_cells():
        cells[row["visual_area"]] += 1
        if row["broad_type"] in ("excitatory", "inhibitory"):
            neurons[row["visual_area"]] += 1
    print("Neurons %d: %s" % shares(neurons))
    print("All cells %d: %s" % shares(cells))


if __name__ == "__main__":
    main()

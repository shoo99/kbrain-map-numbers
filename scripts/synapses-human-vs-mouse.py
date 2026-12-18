#!/usr/bin/env python3
"""Card: synapses-human-vs-mouse

Synapses in the H01 human cortex sample vs the MICrONS mouse visual cortex map, per block of
tissue and per neuron. Synapse totals are the papers' values; neuron counts are ours, from the
public cell tables.

Usage:  python synapses-human-vs-mouse.py [cache_dir]

Paper values (typed in below, with where they are written):
  H01 (Shapson-Coe et al. 2024, Science 384:eadk4858; published version, PDF marked "Corrected
  16 May 2024"): 111,272,315 excitatory + 38,599,354 inhibitory synapses found by the automated
  pipeline (Supplementary Materials); sample volume "just over 1 mm3" (main text p. 2).
  MICrONS (MICrONS Consortium 2025, Nature 640:435): "524 million synaptic clefts" in the whole
  volume (subvolume 35: 186 million, subvolume 65: 337 million) (Results); 337,312,429 rows in
  pni_synapses_v2, the subvolume-65 synapse table (Extended Data Table 3); "in vivo dimensions
  1.3 x 0.87 x 0.82 mm3" (Introduction).
Neuron counts (ours): H01 somas.csv neurons; MICrONS aibs_cell_info (v1300, subvolume 65 only)
  rows with broad_type excitatory or inhibitory.

Python 3 standard library only.
"""
from _tables import H01_NEURONS, h01_somas, microns_cells

H01_SYN = 111272315 + 38599354
MIC_SYN_ALL = 524e6
MIC_SYN_65 = 337312429
MIC_MM3 = 1.3 * 0.87 * 0.82

h_neu = sum(r["celltype"] in H01_NEURONS for r in h01_somas())
m_neu = sum(r["broad_type"] in ("excitatory", "inhibitory") for r in microns_cells())
print("Synapses, whole map (papers): human H01 %s, mouse MICrONS about 524 million; mouse / human = %.1f"
      % (format(H01_SYN, ","), MIC_SYN_ALL / H01_SYN))
print("Volumes (papers): H01 just over 1 mm3; MICrONS %.2f mm3 in vivo, so about %.0f million synapses per mm3"
      % (MIC_MM3, MIC_SYN_ALL / MIC_MM3 / 1e6))
print("Neurons (ours): H01 %d; MICrONS subvolume 65 %d" % (h_neu, m_neu))
print("Synapses per neuron in the map: human %d (%s / %d), mouse %d (%s / %d, subvolume 65); human / mouse = %.2f"
      % (H01_SYN / h_neu, format(H01_SYN, ","), h_neu, MIC_SYN_65 / m_neu, format(MIC_SYN_65, ","), m_neu,
         (H01_SYN / h_neu) / (MIC_SYN_65 / m_neu)))

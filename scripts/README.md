# Scripts

One script per card, named after the card `id`. Each script downloads or reads the public files it needs and prints the card's value, so anyone can check it.

15 scripts cover 16 cards (`layer1-few-neurons.py` also prints the counts behind `layer1-mostly-inhibitory`). Seven cards with a value of our own have no script here yet: `oligodendrocytes-vs-neurons`, `inhibition-near-soma` and `fly-dopamine-neurons` (scripts not yet standalone), and `neurons-near-vessels`, `whorled-axon`, `glia-on-neuron` and `fly-nerve-cord` (they need cell meshes or fly segment data). For these, the card's `method` field describes how the value was obtained.

To run every script and see each result under its card's value: `python run_all.py`.

Requirements: Python 3, standard library only. Run from any folder; downloads are kept in `./cache` (or the folder given as the first argument).

| Card | Script | Prints |
|---|---|---|
| glia-per-neuron-human-mouse | `glia-per-neuron-human-mouse.py` | 1.28 (H01) and 0.25 (MICrONS) glia per neuron |
| white-matter-oligodendrocytes | `white-matter-oligodendrocytes.py` | 77.4% of white-matter cells; 50.2% of oligodendrocytes |
| layer1-few-neurons | `layer1-few-neurons.py` | 18.0% (layer 1) vs 70.0% (layer 2) neurons |
| layer1-astrocytes | `layer1-astrocytes.py` | 36.7% of layer-1 cells; 30.8% of astrocytes |
| inhibitory-third | `inhibitory-third.py` | 30.8% (29.1% with unclassified) human vs 12.0% mouse |
| mouse-basket-cells | `mouse-basket-cells.py` | 37.4% BC (label sources listed); 33.9% PTC |
| mouse-nucleus-size | `mouse-nucleus-size.py` | 278 vs 73 µm³ median, 3.8× (3.9× hand-typed only) |
| fly-histamine-neurons | `fly-histamine-neurons.py` | 5,910 histamine-predicted bodies; 14 outside the optic lobes, 8 with a type name |
| fly-optic-lobes | `fly-optic-lobes.py` | 89,390 of 164,606 tagged neurons are ol_intrinsic (54.3%); cb_intrinsic 32,160 (19.5%) |
| not-all-v1 | `not-all-v1.py` | 49,168 of 75,405 neurons labelled V1 (65.2%); RL 23.0%, AL 11.3%, LM 0.5% |
| proofread-by-hand | `proofread-by-hand.py` | axon_cleaned true for 1,711 of 75,405 neurons (2.3%); 127 fully_extended (mouse part only) |
| white-matter-neurons | `white-matter-neurons.py` | 648 of 13,063 white-matter cells are neurons (5.0%); distance to the nearest layer 6 cell, median 139 um, 19% beyond 300 um |
| layer5-et-biggest-nuclei | `layer5-et-biggest-nuclei.py` | 437.7 (5P-ET) vs 295.9 (23P) µm³ median nucleus, 1.48× |
| most-common-glia | `most-common-glia.py` | human layers 1-6: oligodendrocytes 48.6%, astrocytes 24.4% of glia; mouse: astrocytes 40.9%, oligodendrocytes 36.7% |
| layer6-ct-minority | `layer6-ct-minority.py` | layer 6 pyramidal 18,591: 6P-CT 6,823 (36.7%) vs 6P-IT 11,740 (63.1%); hand-typed 143 of 363 CT (39.4%) |

`_tables.py` holds the shared download and table-reading code for the scripts above.

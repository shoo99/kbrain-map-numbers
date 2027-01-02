# Scripts

One script per card, named after the card `id`. Each script downloads or reads the public files it needs and prints the card's value, so anyone can check it.

48 scripts cover 49 cards (`layer1-few-neurons.py` also prints the counts behind `layer1-mostly-inhibitory`), every card with a value of our own. One value is not computed: the size of the whorled axon (`whorled-axon`, about 6 × 7 µm) was read by eye from a rendered view of the mesh; its script measures only the thickness. The card's `method` says so.

To run every script and see each result under its card's value: `python run_all.py`.

Requirements: Python 3. All scripts use the standard library only, except the four H01 mesh scripts `neurons-near-vessels.py`, `inhibition-near-soma.py`, `glia-on-neuron.py` and `whorled-axon.py`, which decode 3D meshes and need `pip install DracoPy numpy` (`run_all.py` reports them as skipped without these), and `two-way-connections.py` and `friend-of-a-friend.py`, which need `pip install numpy pyarrow` and download the same 3.5 GB (whole connection tables, fly 0.5 GB and mouse 3.0 GB; about 4 and 3 minutes), and `fly-six-steps.py`, `fly-eye-to-leg.py`, `fly-wiring-switched-on.py` and `fly-left-right-wiring.py`, which need `pip install "numpy>=2" pyarrow` and download the same 0.5 GB (`fly-six-steps.py`: a sample of starting neurons by default; `--all` for every pair). Run from any folder; downloads are kept in `./cache` (or the folder given as the first argument).

**Pinned inputs.** Every whole file the scripts download is checked against the SHA-256 in `checksums.json` (recorded 2026-12-11; each entry notes the earliest local copy we found with the same hash, so the file has not changed since that copy; for most files that copy is later than the card's first count). If a public file changes, the script stops instead of printing a number from different data. The H01 mesh and synapse shards are read by HTTP byte range; `_h01.py` records each object's generation and MD5 and stops if the generation changes. The fly annotation files used by `fly-neuron-pairs.py` are pinned in `../repro/malecns/checksums.json`.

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
| oligodendrocytes-vs-neurons | `oligodendrocytes-vs-neurons.py` | OLIGO 20,139 vs neurons 16,087 (whole volume; matches Table S5) |
| neurons-near-vessels | `neurons-near-vessels.py` | 10,223 of 10,441 neurons away from the edges within 50 µm of a vessel-mesh vertex (97.9%); median 22.9 µm, max 141 µm |
| inhibition-near-soma | `inhibition-near-soma.py` | cell 6644185383, inputs within 20 µm of the soma centre: 97.7% inhibitory (release 20210601), 96.5% (20210729) |
| glia-on-neuron | `glia-on-neuron.py` | 245 µm² of the glial cell's 3,067 µm² surface within 0.25 µm of the neuron (8%); 5.4% of the neuron's cell-body vertices, 5.0% of its cell-body surface as an area; 160 µm² (65%) of the contact within 16 µm of the neuron's centre |
| unlabelled-cells | `unlabelled-cells.py` | MICrONS 32.4% of 144,120 nuclei without broad_type; H01 692 UNKNOWN = 1.4% |
| layer4-not-most | `layer4-not-most.py` | MICrONS excitatory labels: 23P 19,744, layer 6 18,591, 4P 14,767 (3rd) |
| fly-acetylcholine | `fly-acetylcholine.py` | consensusNt acetylcholine 103,692 of 164,606 (63.0%) |
| fly-descending-few | `fly-descending-few.py` | descending_neuron 1,314 of 164,606 (0.80%) |
| fly-most-connected | `fly-most-connected.py` | CT1 body 10009: 271,220 connections = 82,705 in + 188,515 out (193x the median neuron, 1,408); raw records match and touch 888 optic columns, Mi1 5 to 7 |
| fly-neuron-pairs | `fly-neuron-pairs.py` | 5,246 of 11,751 types are exactly one left + one right neuron (45%); 6.4% of typed neurons |
| fly-synapse-fanout | `fly-synapse-fanout.py` | 294,758,663 receiving sites from 42,652,500 release sites = 6.91 per site; per-neuron median 7.04; MBON06 raw synapse records 9,692 from 1,406 sites (tbar_fanout matches all 1,406); reads the fly synapse annotations with the sharded-index reader in `_h01.py` (standard library) |
| fly-nerve-cord | `fly-nerve-cord.py` | vnc_* 20,350 + ascending 1,846 = 22,196 of 164,606 (13.5%) |
| fly-dopamine-neurons | `fly-dopamine-neurons.py` | 392 tagged dopamine, 390 without the 2 DPM neurons; 803,309 output synapses |
| fly-motor-neurons | `fly-motor-neurons.py` | vnc_motor 708 + cb_motor 107 = 815 of 164,606 (0.50%); with other efferent classes 925; motor neurons receive 2.47% of receiving sites, median 2,720 vs 368 per neuron |
| fly-six-steps | `fly-six-steps.py` | links of 5+ synapses, every ordered pair of 166,700 neurons (`--all`; output in `repro/malecns/fly-six-steps_all.txt`): a path for 92.8%, median 4 steps, 92.5% within six, longest 13; a sample of 2,048 starts also without the busiest 1% (92.0%, median 5) and with 1+ and 10+ synapses |
| fly-eye-to-leg | `fly-eye-to-leg.py` | links of 5+ synapses, all 2,320,671 pairs of 6,091 photoreceptors and 381 leg motor neurons: shortest 3 steps = two neurons in between (3,617 pairs, 119 motor neurons), median of the pairs with a path 5 steps; also with 1+, 3+, 10+ (shortest still 3, 88 pairs) and 20+ synapses, and from R1-R6 and R7/R8 apart |
| glia-next-to-neurons | `glia-next-to-neurons.py` | H01 layers 1 to 6: share of oligodendrocytes, astrocytes and microglia/OPCs with a neuron centre within 12 µm, vs 100 random draws from all cells of the same layer; other limits, a second version of chance, shaken z values, and the MICrONS mouse |
| c-shaped-cells-hug-neurons | `c-shaped-cells-hug-neurons.py` | H01: distance from each of the 166 C_SHAPED cells to the nearest neuron (median 10.0, farthest 20.4 µm), vs 1,000 draws of ordinary microglia/OPCs and of any cell from the same layers; shaken z values; type of the nearest neuron |
| fly-wiring-switched-on | `fly-wiring-switched-on.py` | a simulation, not a count: the 166,700 neurons of the male fly map as identical spiking units (rules of Shiu et al. 2024); sweet taste cells reach the proboscis motor neuron MN9 and looming cells the jump motor neuron TTMn in 20 of 20 runs, never with scrambled wiring; output in `repro/malecns/fly-wiring-switched-on.txt`, `--quick` for 3 runs per test |
| friend-of-a-friend | `friend-of-a-friend.py` | every chain A to B to C: does A connect to C (shortcut), does C connect back to A (circle)? Fly central brain 9.7% and 5.8%, 3.3 and 2.5 times chance; mouse neurons with a hand-checked axon 14.4% and 10.9%, no more than chance |
| fly-left-right-wiring | `fly-left-right-wiring.py` | 5,246 fly neuron types with one neuron per side: when two are connected (5+ synapses), are their twins on the other side connected, too? 90.4% (chance 6.8%); 81.7% for 5 to 9 synapses, 99.6% for 50 or more; same number of synapses 5.9% |
| two-way-connections | `two-way-connections.py` | fly central brain: 19.06% of 1,547,164 links of 5+ synapses are returned, chance 2.64% (7.2x); mouse, 1,711 neurons with hand-checked axons: 23.81% vs 16.78% (1.42x) |
| fly-80-20 | `fly-80-20.py` | the busiest 20% of 164,490 neurons hold 61.5% of all connections; 80% takes the top 42.2%; other slices 47.3% to 65.9%; busiest 1% hold 12.9% |
| fly-kenyon-cells | `fly-kenyon-cells.py` | class:Kenyon_Cell 4,064: left 2,019, right 2,045 (families by side); class:MBON 97 in 37 types, 41.9 Kenyon cells per output neuron |
| fly-left-right | `fly-left-right.py` | somaSide L 74,056, R 74,222, M 392 (R - L = 166, 0.22%); 79.3% of types equal on both sides; KCab-s 234 vs 423, four KCab types 885 vs 925 |
| fly-male-specific | `fly-male-specific.py` | 266 male-specific types (312 with potentially; paper 289); 1,258 neurons (0.76%); 82.4% with a fruDsx tag vs 3.0% of all neurons |
| mouse-types-by-model | `mouse-types-by-model.py` | 70,582 of 75,405 neuron types straight from the model (93.6%); hand-typed column 1,333 (1.8%); mtype names the same layer for 89.7% of excitatory neurons |
| mouse-neurons-closer | `mouse-neurons-closer.py` | nearest neuron, centre to centre, median: mouse 10.7 µm vs human 19.0 µm (ratio 1.78); human layer 2 only 15.7 µm; about 208,000 vs 27,000 neurons per mm³ within 50 µm |
| layer1-astrocytes-huddle | `layer1-astrocytes-huddle.py` | nearest other astrocyte, median: human layer 1 8.9 µm vs layer 5 35.7 µm; 21.3 µm at random layer 1 positions; mouse above layer 2/3 21.3 µm; largest layer 1 group 12 |
| microglia-keep-apart | `microglia-keep-apart.py` | mouse microglia with another within 30 µm: 25.7% vs 46.7% by chance (same number of random cell positions, 100 rounds), median 36.0 vs 31.0 µm; astrocytes 78.9% vs 82.1%; human microglia + OPCs 44.7% vs 60.2% |
| neurons-in-columns | `neurons-in-columns.py` | neurons in line 15 to 50 µm above or below, compared with chance: human pyramidal 1.35 (95% range 1.26 to 1.44; 1.17 to 1.25 with other fits of the depth axis), mouse excitatory 1.00 (0.96 to 1.04); 0.99 and 1.04 with the axis tilted by 60° |
| synapses-human-vs-mouse | `synapses-human-vs-mouse.py` | paper synapse totals with our neuron counts: mouse / human per map 3.5; per neuron human 9,316 vs mouse 4,473 (2.08) |
| whorled-axon | `whorled-axon.py` | thickness 1.62 µm (2-98% extent along the thinnest principal axis); the 6 × 7 µm size is read from a picture, not computed |

`_tables.py` holds the shared download (with the checksum check) and table-reading code; `_h01.py` reads the H01 precomputed meshes and synapse annotations (sharded index, Draco meshes).

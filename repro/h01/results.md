# H01: paper counts vs public files (2026-12-04)

Paper: Shapson-Coe et al. (2024) Science 384:eadk4858, published version (PDF marked "Corrected 16 May 2024") and its Supplementary Materials (SM). Public files: `gs://h01-release/data/20210601/c3/tables/somas.csv`; per-segment counts `.../tables/segments/counts*.csv.gz` (452 files). Scripts: kbrain-map-numbers `repro/h01_census.py`, `repro/h01_synapse_counts.py`.

| # | Paper number (location) | Public file / field | Our recount | Verdict | Note |
|---|---|---|---|---|---|
| 1 | Pyramidal 8,803; spiny 1,535; spiny stellate 193; interneurons 4,688; unclassified neurons 868 (Table S5) | somas.csv celltype | same five numbers | MATCH | |
| 2 | Astrocytes 5,474; oligodendrocytes 20,139; microglia/OPC 6,536; C-shaped 166 (Table S5) | somas.csv celltype | same four numbers | MATCH | |
| 3 | All neurons 16,087; all glia 32,315; all excitatory 10,531; blood vessel cells in cells 285 (Table S5; main text "32,315 versus 16,087") | somas.csv | same | MATCH | |
| 4 | Unclassified cells 678 (Table S5) | somas.csv celltype UNKNOWN | 692 | DIFFERS (+14) | somas.csv has 49,379 rows; Table S5 implies 49,080 + 285 = 49,365 |
| 5 | Fig. 4G legend: 6,702 cell bodies of microglia and OPCs | Table S5 6,536 + 166 C-shaped | 6,702 | MATCH (internal) | Explains why 6,702 differs from the SegCLR sum 2,517 + 1,626 + 2,102 = 6,245 (main text): 457 cells were not in the three SegCLR groups |
| 6 | 149,871,669 synapses (main text) | segments counts, sum of num_incoming_excitatory + num_incoming_inhibitory | 149,871,669 | MATCH | Full pass over all 452 files on 2026-10-18 (saved output `synapse_counts_output_2026-10-18.json`); `h01_synapse_counts.py` repeats it |
| 7 | 111,272,315 excitatory, 38,599,354 inhibitory (main text; 74.25% excitatory) | same tables | 109,214,941 / 40,656,728 (72.87%) | DIFFERS (2,057,374 synapses labelled inhibitory in the files, excitatory in the paper) | Same total; the split differs by 1.4% of all synapses. The SM describes two corrections before the paper's count: a spine-based override and a correction of outgoing synapses from known pyramidal cells and interneurons to their type. Which of these the released tables include is not stated |
| 8 | Glia per neuron by layer (Table S6, per mm³) | somas.csv by layer | layers 1 to 6 within about 7% (e.g. layer 1 4.59 vs 4.38, layer 2 0.41 vs 0.42); interneuron share differs in layer 1 (row 10) | MATCH (approx.) | Table S6 covers an analysed subvolume; somas.csv all cells |
| 9 | White matter: 65,552.7 glia vs 4,173.9 neurons per mm³ = 15.7 per neuron (Table S6) | somas.csv layer "White matter" | 12,164 glia, 648 neurons = 18.8 | DIFFERS | A compression correction cannot change a ratio |
| 10 | Layer 1: spiny neurons 0.0, interneurons 5,145.9, unclassified 125.5 per mm³ = 97.6% interneurons (Table S6) | somas.csv layer "Layer 1" | 586 interneurons of 827 neurons = 70.9%; 85 spiny (72 pyramidal) | DIFFERS | |
| 11 | Table S6 layer 3: spiny neurons 8,927.3 and oligodendrocytes 8,927.3 per mm³ (identical) | somas.csv layer 3 ratios | spiny/interneuron 1.73 (S6 1.74) but spiny/oligodendrocyte 1.12 (S6 1.00) | QUESTION (could one entry be a copying error?) | If the spiny value is right, somas.csv proportions imply about 7,988 oligodendrocytes per mm³ in layer 3 |
| 12 | Table S5: all blood vessel related cells 8,136 | Table S5 sub-rows | 4,604 + 3,549 + 46 = 8,199 (8,484 with the 285) | DIFFERS (internal) | |
| 13 | Main text: "8100 blood vessel–related cells (57,180 cells total)" vs Table S5 all cells 57,216 | paper only | 49,080 + 8,136 = 57,216 | DIFFERS (internal, rounding) | Main text rounds 8,136 to 8,100 and sums the rounded value |
| 14 | Main text: "49,080 neurons and glia" | Table S5 | 16,087 + 32,315 = 48,402; 49,080 includes 678 unclassified cells | WORDING | |

## Questions for the H01 team (drafts)

1. **Excitatory/inhibitory split.** The paper reports 111,272,315 excitatory and 38,599,354 inhibitory synapses (149,871,669 in total). Summing num_incoming_excitatory and num_incoming_inhibitory over the public per-segment count tables (c3, 20210601) gives the same total but 109,214,941 and 40,656,728. The Supplementary Materials describe two corrections applied before that count: synapses on spines were set to excitatory, and outgoing synapses from known pyramidal cells and interneurons were set to the corresponding type. Do the released tables include both corrections? If only the first, would the second account for the difference of about 2.06 million synapses?
2. **Table S6 vs somas.csv.** Table S6 gives about 98% interneurons in layer 1 and 15.7 glia per neuron in the white matter. Counting somas.csv by its layer and celltype columns gives 71% and 18.8. Do Table S6 and somas.csv use different layer assignments or different cell sets (Table S6 covers an analysed subvolume)?
3. **Table S6, layer 3.** The spiny-neuron and oligodendrocyte rows both give 8,927.3 cells per mm³ for layer 3. Ratios from somas.csv suggest the oligodendrocyte value would be about 8,000. Could one of the two be a transcription error?
4. **Small counts.** Table S5 lists 678 unclassified cells; somas.csv has 692 rows with celltype UNKNOWN. Table S5 lists 8,136 blood-vessel-related cells, while its sub-rows sum to 8,199. Which values are current?

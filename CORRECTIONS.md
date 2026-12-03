# Corrections

Every change to a published card that altered what it claims, and every error that reached a public page or video. Newest first. Dates are KST. Commit hashes refer to the website repository that serves https://kbrain-map.org/numbers (the cards are copied here unchanged); video IDs are YouTube IDs on the channel *Inside the Connectome*.

"Reached the public" means a wrong statement was visible on the website or in a published video before it was corrected.

| # | Date | Card | What was wrong | What we changed | Reached the public? |
|---|---|---|---|---|---|
| 9 | 2026-12-02 | fly histamine notes (case 1) and the allergy-pill post | The 2026-10-19 notes and one sentence of the post said antibody staining finds "about 20" histamine neurons in the fly brain. The cited paper, Pollack & Hofbauer 1991 (doi:10.1007/BF00318195), says about 12 in each brain hemisphere, about 24 in all. The "about 20" came from a later count we could not check against its source | Both video notes (MbxT05Dr4Go, LyThQaVfNo4) and the post sentence (English and Korean) now give about 12 per hemisphere with the source and a dated correction mark. Correction post `/blog/correction-fly-histamine-staining-count`. The card value (8) did not change | **Yes**: video notes from 2026-10-19, post sentence from its publication |
| 8 | 2026-12-01 | 8 H01 cards (see below) | Page numbers referred to the PMC author manuscript without saying so | Each card now says which version of the H01 paper its numbers come from. No value changed | No value was wrong |
| 7 | 2026-11-30 | `stop-synapses-corrected` | Gave about 39% inhibitory synapses after correction, from the PMC author manuscript (38.8%). The published *Science* article gives 32.9% | Card value ~33% with both versions named (5f4766f). Correction post `/blog/correction-inhibitory-synapses-33-not-39` (2026-12-01). Correction at the top of the video description and a correction comment (video -OzPSXhHCbI, 2026-12-01) | **Yes**: card from 2026-11-05 (2fbc75e), video from 2026-11-07, both until 2026-11-30 |
| 6 | 2026-11-30 | `layer1-mostly-inhibitory` | Did not say that the paper's Table S6 disagrees with our count (Table S6: no spiny neurons in layer 1, about 98% interneurons; our public-table count: 71%) | Caveat states the disagreement (e77ab56). Note added to the video description (TpDr2w-Smhs, 2026-12-01). Value unchanged | The omission was public from 2026-11-24 |
| 5 | 2026-11-24 | `layer1-mostly-inhibitory` | Caveat presented an observation from the video (pyramidal cells along the layer 2 border) as if measured | Caveat says it was seen in the video, not measured (debffa0) | No: changed 19 seconds after the card was first committed (255d796). Kept in this log because it led to a rule |
| 4 | 2026-11-15 | `mouse-basket-cells`, `glia-per-neuron-human-mouse` | The MICrONS table `aibs_cell_info` has no header row; we guessed that column 7 was the Baylor classifier's label. The official header file shows column 7 is `cell_type`, mostly from the AIBS metamodel. `mouse-basket-cells` called two labels from the same model family "independent methods" | Card texts fixed after reading `aibs_cell_info_header.csv` (5ca4793, cedba0a). A video built on the wrong claim was withdrawn before release and re-made (BaK3Y3xe5uM, 2026-11-15). The mistake is explained in video g2M_TiOwi7g (2026-11-24) | **Yes**: card texts, 2026-11-13 to 2026-11-15 (added in 97ffa58). The wrong video was not released |
| 2 | 2026-11-02 | `white-matter-myelin` | Said myelinated axons "fill about 31%" of the white matter. Table S4 of the H01 supplement counts only the inside of myelinated axons (sheaths excluded), as a share of the tissue the authors could classify (36.13% of voxels were not classified) | Card rewritten (691043b; card added in 0b1324f). Video description and pinned reply corrected the same day. Correction video iSfP2Mynbi0 (2026-11-06) | **Yes**: video PrOVrQ8U7jE from 2026-11-01 21:00 |
| 1 | 2026-10-19 | fly histamine videos (card `fly-histamine-neurons` was added later, on 2026-10-29) | Presented 8 named histamine neurons outside the fly's visual system without saying that staining studies report more | Dated note added to both video descriptions; one video (MbxT05Dr4Go) had been public since 2026-10-18 21:00, the other (LyThQaVfNo4) was corrected before its release on 2026-10-20. The card's caveat says the value is predicted from EM | **Yes**: video MbxT05Dr4Go, about one day |

## Open items

None at the moment. The fly histamine note listed here until 2026-12-02 is case 9.

## Cards in case 8

`synapses-per-mm3`, `strong-axon-inputs`, `not-a-cube`, `inputs-on-dendrites`, `bloodless-bridges`, `mirror-triangular-cells`, `slices-5019`, `spines-cut-off`. Checked against the *Science* article (PDF marked "Corrected 16 May 2024") and its Supplementary Materials. Two numbers appear only in the published Supplementary Materials, not in its main text: the 1,550 dendritic spines (`spines-cut-off`) and the 326 days of imaging (`slices-5019`).

## How errors were found

Cases 6, 7 and 9 were found by AI reviewers asked to check our paper draft (2026-11-30; case 9 was corrected on 2026-12-02). Case 4 was found when we read the dataset's header file before a scheduled video went out. For cases 1 and 2 our log records the correction but not how the error was first noticed. No case was reported by a viewer.

Case numbers are kept stable; number 3 is not used (a caveat sentence removed 12 seconds after the card was first committed, before it was live, is not counted).

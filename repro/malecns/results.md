# Male CNS connectome: do the public release files reproduce the paper's counts?

Audit date: 2026-12-04. Scripts: `recount_neurons_types.py`, `recount_dimorphism.py` (Python 3 standard library; `arrow_lite.py` reads the Feather files, `mcns_common.py` downloads and caches into `data/`).

## Sources

- **[C]** Cell 2026 abstract: Berg S. et al., "Sexual dimorphism in the complete Drosophila male central nervous system connectome", Cell 189(18):5504-5526.e15, doi:10.1016/j.cell.2026.08.015 (Europe PMC MED 42691995). The full text is paywalled and was not read.
- **[P]** bioRxiv preprint abstract, doi:10.1101/2025.10.09.680999 (v1 2025-10-09 and v2 2025-10-30 have identical abstracts; bioRxiv API and Europe PMC PPR1098763). The preprint full text could not be retrieved (bioRxiv HTTP 429, Europe PMC PDF link expired, fullTextXML HTTP 500), so only abstract numbers are used.
- **[J]** Janelia project page https://www.janelia.org/project-team/flyem/male-cns-connectome (fetched 2026-12-04).
- **[R]** Release metadata: `gs://flyem-male-cns/v1.0/database/neuprint-inputs/Neuprint_Meta_debug.json` (`description` field).
- **[W]** Companion site Dimorphism Explorer https://male-cns.janelia.org/build/dimorphism_overview/ ("By Terminal Type" tab, fetched 2026-12-04).
- https://male-cns.janelia.org/release/ states no counts (only "v1.0 (June 8, 2026) Minor proofreading changes, Refinement of neuron annotations"; "v0.9 (October 5, 2025) Initial release").

Public data used: `gs://flyem-male-cns/v1.0/connectome-data/flat-connectome/body-annotations-male-cns-v1.0-minconf-0.5.feather` (211,577 bodies) and the v0.9 equivalent (211,743 bodies), plus `v1.0/segmentation/{tags_property,comprehensive_properties}/info`. The Cell paper presumably uses v1.0 and the preprint v0.9 (v0.9 released 2025-10-03, preprint 2025-10-09); this pairing is our assumption.

Our definitions: **neuron** = body with a non-empty `superclass`; **type** = distinct non-empty `type` string on a neuron.

## Results

| # | Paper number (quote + source) | Public file / field | Our recount | Verdict | Note |
|---|---|---|---|---|---|
| 1 | "This contains 166,700 neurons" [C] | v1.0 body-annotations, `superclass` non-empty | **166,700** | MATCH | Exact. Explains our earlier 164,606 + 463: the segment-property files list only the 165,122 bodies with `status`=Traced (164,606 with superclass, 516 without; `tags_property` omits 53 of those 516, presumably because they carry no tags, leaving 463). The other 2,094 neurons are not "Traced": 1,991 have statusLabel "Out of scope" and no status (1,983 of them type R1-R6 photoreceptors), 60 Anchor, 32 Orphan, 11 no status/label. |
| 2 | "This contains 166,691 neurons" [P] | v0.9 body-annotations, `superclass` non-empty | 166,694 | DIFFERS (+3) | Same rule as row 1. Gap is 0.002 %; the preprint may have used a snapshot a few days off v0.9. |
| 3 | "Covers the brain and nerve cord; 167k neurons." [R] | v1.0 body-annotations | 166,700 | MATCH (release metadata, not the paper) | Rounded. Not counted in the tally. |
| 4 | "11,710 neuron types" [C] | v1.0 `type` | 11,751 | DIFFERS (+41) | Removing the 46 placeholder names containing "unclear"/"TBD" (e.g. `LO_unclear`, `aMe_TBD1`) gives 11,705; removing the 69 comma-joined names ("A,B") gives 11,682. No rule we tried gives 11,710. |
| 5 | "11,691 types" [P] | v0.9 `type` | 11,732 | DIFFERS (+41) | Same +41 gap as row 4 in both releases, which points to a fixed counting rule rather than data change. Without the 43 "unclear"/"TBD" names: 11,689. |
| 6 | "8,069 isomorphic ... types" [C]; "7,205 isomorphic" [P] | `flywireType` (no isomorphic field exists) | v1.0: 8,137 types with a flywireType, 7,981 of them with no `dimorphism` value; v0.9: 8,107 / 7,959 | CANNOT CHECK | No release field encodes "isomorphic". Note: these proxies change by about 30 between v0.9 and v1.0, while the paper's figure rose by 864 between preprint and journal, so the counting method probably changed during revision. |
| 7 | "138 dimorphic ... types" [C] | v1.0 `dimorphism` | 102 types with "sexually dimorphic"; 167 with "sexually dimorphic" or "potentially sexually dimorphic" (brain only: 95 / 141); [W] list: 135 unique (136 entries, `aSP10A_b` twice) | DIFFERS | "brain" = type with at least one body outside VNC-only superclasses. |
| 8 | "114 dimorphic" [P]; "262 sex-specific and 114 sexually dimorphic cell types" [J] | v0.9 `dimorphism` | 94; or 159 incl. "potentially" (brain only: 87 / 133) | DIFFERS | [J] repeats the preprint figures and says "sex-specific" where the abstract says "male-specific". |
| 9 | "289 male-specific ... types" [C] | v1.0 `dimorphism` | 266 types with "male-specific"; 312 with "male-specific" or "potentially male-specific" (brain only: 241 / 263); [W] list: 312 | DIFFERS | The website list (312) equals the release's "male-specific or potentially" set, and includes 49 VNC-only types. |
| 10 | "262 male-specific" [P] | v0.9 `dimorphism` | 268; or 314 incl. "potentially" (brain only: 243 / 265) | DIFFERS | |
| 11 | "71 female-specific types" [C] | [W] female-specific list | 71 | MATCH (website list, not the release) | Female-specific types are FlyWire types and cannot appear in male data; only 1 of the 71 names is also a male type name. Not reproducible from the GCS release itself. Not counted in the tally. |
| 12 | "69 female-specific" [P] | none | not available | CANNOT CHECK | No v0.9-era copy of the website list was examined. |
| 13 | "including fruitless/doublesex expression" [C] [P] (no number) | `fruDsx` | v1.0: 5,012 neurons; v0.9: 4,661 | NOT A PAPER NUMBER | No count stated in either abstract; figures given for reference only. Not counted in the tally. |
| 14 | Synapses: no number in either abstract | `Neuprint_Meta_debug.json` totalPreCount / totalPostCount | 45,656,140 / 311,833,243 | NOT A PAPER NUMBER | Release-stated totals. Not recomputed (size): synapse tables are 2.6 to 26 GB. Not counted in the tally. |
| 15 | "comprising 4.8% of the central brain" [J] | none | not computed | CANNOT CHECK (project page, not the paper) | Denominator ("central brain" neurons, types or cells) is not defined on the page. Not counted in the tally. |

## Questions for the FlyEM team

**Q1 (row 2).** The bioRxiv abstract reports 166,691 neurons. In the public v0.9 release (body-annotations-male-cns-v0.9-minconf-0.5.feather), 166,694 bodies carry a non-empty superclass, while in v1.0 the same rule gives exactly the 166,700 reported in Cell. Was the preprint figure taken from a snapshot other than the public v0.9 release, or does the neuron definition include an extra condition that removes three bodies?

**Q2 (rows 4-5).** Counting distinct non-empty `type` values among bodies with a superclass gives 11,751 in v1.0 and 11,732 in v0.9, which is 41 more than the 11,710 (Cell) and 11,691 (preprint) neuron types reported. The constant gap suggests a fixed exclusion rule. Which type names are left out of the published count (for example placeholder names such as `*_unclear` or `*_TBD*`, or comma-joined names such as `SNta22,SNta23`), and could that list be published with the release?

**Q3 (rows 7-10).** The release `dimorphism` field yields 266 types annotated "male-specific" and 312 when "potentially male-specific" is included (v1.0), and 102 or 167 types for "sexually dimorphic" with and without the "potentially" category. The Cell abstract reports 289 male-specific and 138 dimorphic types, and the preprint 262 and 114. Which bodies and categories enter these counts (brain-only types, treatment of "potentially" labels, types with mixed labels), and is the type-level table behind them available as part of the release?

**Optional (row 6).** The isomorphic count rose from 7,205 (preprint) to 8,069 (Cell) while the number of types carrying a `flywireType` changed by about 30 between v0.9 and v1.0. Could you describe how a type is classified as isomorphic, and whether that per-type classification is distributed with the data?

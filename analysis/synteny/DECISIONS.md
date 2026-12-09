# Decision log: synteny analysis

Decisions made while setting up the analysis of within-chromosome gene-order
scrambling (mesosynteny) across Mortierellales, Umbelopsidales and Mucorales.
Newest entries are added at the end. Literature behind the choices is in
[LITERATURE.md](LITERATURE.md).

## 2026-10-27

### D1. Synteny data source: OrthoFinder orthologues, not GENESPACE

- The project prefers the GENESPACE synteny data on NeLS. No Mucoromycota
  GENESPACE run exists under `Projects/NMBU_threeD_Sandve_2024/Mucor/data`
  (searched with `find` for `*genespace*`, `*synHits*`, `*synten*`,
  `*riparian*`, `*.anchors`). A GENESPACE run elsewhere in the NeLS project
  (`genomes/orthology/genespace`) is for salmonid fish and unrelated. The user
  confirmed the Mucor run may have been removed and asked to only use
  `Mucor/data`.
- Used instead: OrthoFinder 2.5.4 results already in the project
  (`data/orthofinder/results` -> `Results_May21_4`, 69 proteomes), pairwise
  orthologue tables (`Orthologues/Orthologues_<sp>/<sp>__v__<sp2>.tsv`), and
  the per-genome gene position tables (`data/genomes/<g>/<g>_genePosTbl.tsv`,
  `<g>_IDtbl.tsv`).
- Rationale: GENESPACE would add synteny-constrained orthology and MCScanX
  collinear blocks. Re-running it means re-running OrthoFinder/DIAMOND and
  MCScanX on ~60 genomes. Its block-based output is also designed around
  collinearity, which is exactly what breaks down under mesosynteny; the
  indices used here (D6) only need one-to-one orthologue positions, which is
  how odp (Schultz et al. 2023), macrosyntR and GenomicBreaks' orthologue
  indices are applied.
- If a GENESPACE run becomes available, its `syntenicHits` could replace the
  anchors in `build_anchors()`; the indices would not change.

### D2. Orthologue anchors: OrthoFinder pairwise one-to-one orthologues

- Anchors are rows of the pairwise orthologue tables with exactly one gene in
  each genome. These come from OrthoFinder gene trees, so one-to-one
  orthologues inside duplicated families are kept. That matters for
  Mucorales, where whole-genome duplication left many two-copy families that
  an orthogroup-level single-copy filter would drop.
- OrthoFinder separates genes with `", "` but public FASTA headers keep their
  descriptions, which can contain `", "`. Gene counts per cell therefore only
  count elements whose first word is a known ID of that genome.
- Orthologue IDs are mapped to coordinates via gene, protein or transcript
  ID (`*_IDtbl.tsv`). All included genomes map >= 98.8% of their OrthoFinder
  genes (results/tables/genome_qc.tsv).

### D3. Genome set

- All 61 Mucoromycota genomes in `data/genomes` with gene tables
  (Mortierellales 13, Umbelopsidales 6, Mucorales 42). The Dikarya,
  *Conidiobolus* and Glomeromycotina outgroups are not used.
- Excluded: *Mucor lusitanicus* `MucCirc3`. OrthoFinder used JGI protein IDs
  (`jgi|Muccir1_3| <proteinId> |...`) that do not occur in
  `MucCirc3_IDtbl.tsv` (which uses GFF `gene_N`/`mRNA_N` IDs). Mapping would
  need the GFF3 `proteinId` attribute and a special-case parser for one of
  42 Mucorales genomes. Recorded in `genomes.tsv` (`include = no`).
- Assembly contiguity is high for all genomes: 78-100% of genes sit on
  sequences carrying >= 100 genes (lowest: `gzMucFlav4` 78%, `PhaArti` 87%).
  No contiguity filter. All within-chromosome indices are computed per
  homologous sequence pair, so fragmentation mostly reduces the number of
  anchors per pair rather than creating apparent scrambling.
- Public genomes (annotation source "Other") and EBP-Nor genomes (one
  annotation pipeline) are mixed in the main analysis to get enough
  phylogenetically independent pairs in Mortierellales and Umbelopsidales.
  Sensitivity analysis: EBP-Nor pairs only.

### D4. Genome pairs

- All pairs within each order (Mortierellales 78, Umbelopsidales 15,
  Mucorales 820 after excluding MucCirc3) plus all EBP-Nor pairs across
  orders (for completeness; not used in the tests). 1,158 pairs in total.
- One orthologue table per pair (first genome in `genomes.tsv` order vs the
  second); indices are symmetrised (D6).

### D5. Divergence measure

- Primary: patristic distance on the maximum-likelihood tree of concatenated
  single-copy orthologue CDS (`data/phylogeny/sco_cds_withOutgroups_b500.treefile`,
  substitutions/site). This is the "genetic distance" the hypothesis is
  framed in.
- Sensitivity: protein distance on the OrthoFinder species tree; time as
  2 x the relative node age of the MRCA on the dated tree
  (`sco_cds_b500.date.nwk`, root age scaled to 1).
- The preliminary figure's distances (e.g. *M. fragilis* vs *M. plumbeus*
  0.050) do not match the current tree: in the CDS tree that pair is 0.318
  subs/site and *M. zonata* vs *L. hyalina* is 0.040. The preliminary
  figure used an older tree with different taxa (e.g. *A. rouxii*,
  *D. globulifera* inside *Mucor*). Matched-divergence comparisons are
  redone with the current tree; the closest *Mucor* pairs at the same
  distance as *M. zonata* vs *L. hyalina* are strains of *M. circinelloides*
  (0.026) and *M. fragilis* (0.071).

### D6. Indices of gene order (what "scrambling" is measured with)

All indices are re-implementations for orthologue anchors of published
indices (GenomicBreaks; Plessy et al. 2024; Rocha 2003; odp/macrosyntR).
GenomicBreaks was not installed: it is a GitHub-only package built for
whole-genome alignment objects, and the definitions are short enough to
re-implement transparently. `R/test_functions.R` checks each index on
synthetic genomes (collinear, one inversion, one translocation, fully
scrambled). Gene order is the rank of an anchor among anchors on the same
sequence.

| Scale | Index | Definition |
|---|---|---|
| macro | neighbour on same chromosome | fraction of adjacent anchor pairs (target) whose orthologues are on the same query sequence (1 - inter-chromosomal breaks) |
| macro | synteny index | anchors on the best-matching query sequence, summed over target sequences / all anchors |
| macro | macrosynteny fraction | anchors on sequence pairs with Bonferroni-significant one-sided Fisher test (odp, macrosyntR) |
| meso | strand randomisation index | per target sequence and its best query sequence, `|n_same - n_opposite| / n` of relative gene orientation, weighted mean |
| meso | correlation index | `|Pearson r|` of anchor positions on target sequence vs best query sequence, weighted mean |
| meso | Kendall's tau index | `|Kendall tau|` of anchor ranks, as above |
| micro | GOC | fraction of adjacencies whose orthologues are within 4 anchors on the query (Rocha 2003; GenomicBreaks default vicinity) |
| micro | conserved adjacency | as GOC with vicinity 1 |
| micro | genes per collinear block | mean length of runs of anchors adjacent in both genomes with consistent orientation |

- Indices are computed in both directions and averaged.
- Deviation from GenomicBreaks: correlation and strand indices are computed
  per pair of homologous sequences (target sequence and its best-matching
  query sequence) and use absolute values, because sequence orientation in
  an assembly is arbitrary.
- Random expectation: anchor positions are shuffled within each query
  sequence (chromosome content kept) and relative orientation is
  randomised; 20 permutations. Within-chromosome indices are normalised as
  `(observed - random) / (1 - random)`: 1 = conserved order, 0 = as random
  as chromosome content allows.

### D7. Primary index chosen after a pilot (disclosed)

- The initial plan was GOC as primary index, because it is the standard
  orthologue-based gene-order index and links to breakpoint-rate studies.
- A pilot on six pairs (before any rate comparison was run) showed that GOC
  measures local neighbourhoods, which stay intact in all clades, while the
  dot-plot pattern in the hypothesis (dots spread within chromosome boxes)
  is a loss of order and orientation at the scale of whole chromosomes:

  | pair | d | GOC intra (norm.) | strand index | correlation index |
  |---|---|---|---|---|
  | M. zonata vs L. hyalina | 0.040 | 0.99 | 0.96 | 1.00 |
  | M. circinelloides strains | 0.026 | 0.98 | 0.29 | 0.87 |
  | M. fragilis strains | 0.071 | 0.96 | 0.18 | 0.69 |
  | U. isabellina strains | 0.124 | 1.00 | 0.89 | 1.00 |
  | M. fragilis vs M. plumbeus | 0.318 | 0.87 | 0.12 | 0.24 |

- Primary index: the strand randomisation index. Plessy et al. (2024)
  designed it for genomes "where gene order changed a lot but genes stayed
  on the same chromosome", i.e. mesosynteny, and Hane et al. (2011) define
  mesosynteny by randomised order *and orientation*. It also has a simple
  expectation under random inversions: the fraction of genes with
  conserved relative orientation decays as `exp(-2 mu)`, `mu` being the
  number of inversions covering a gene. Secondary meso-scale indices:
  Kendall's tau and correlation index. Micro (GOC) and macro (same
  chromosome) indices are reported as well, so the conclusion can be checked
  at every scale.
- Risk: choosing the index after seeing a few values can favour the
  hypothesis. Mitigation: all indices are reported with the same tests, the
  pilot table above is kept, and the six pilot pairs are only a small part
  of the 913 within-order pairs.

### D8. Statistical model and test

- Decay model per index: `I(d) = c * exp(-lambda * d)`, with the ceiling
  `c` (annotation/assembly noise) estimated as the median index of
  near-identical pairs (`d <= 0.01` subs/site; 14 pairs, mostly *M.
  plumbeus* strains). Per-pair rate `lambda_ij = -log(I_ij / c) / d_ij`;
  normalised values below 0.01 are set to 0.01 and counted as saturated
  (rate is then a lower bound).
- Pairs used for rates: within-order, `0.01 < d <= 0.65` subs/site. 0.65
  is just above the deepest split in Mortierellales (0.63) and
  Umbelopsidales (0.59), so all clades are compared over the same range;
  Mucorales pairs beyond 0.65 are shown in figures but not tested.
- Non-independence: pairs share branches. Tests use random maximal sets of
  phylogenetically independent pairs (paths in the ML tree share no
  branch; Maddison 2000), drawn by random-order greedy selection within each
  clade; 1,000 draws. In each draw, per-pair rates are compared with
  one-sided Wilcoxon rank-sum tests: Mucorales > Mortierellales,
  Umbelopsidales > Mortierellales, Mucorales > Umbelopsidales. Reported:
  median p over draws and the fraction of draws with p < 0.05, and the
  per-clade median rate (median and 95% range over draws).
- Descriptive curves: non-linear least squares fit of the decay model with
  clade-specific `lambda` on all pairs in range (standard errors ignore
  non-independence and are not used for inference).
- The primary test is pre-specified as: strand index, CDS distance, all
  genomes, Mucorales > Mortierellales and Umbelopsidales > Mortierellales.

### D9. Output locations

- The task allowed creating files only in `analysis/synteny/` (plus
  downloads into `data/`). All outputs therefore go to
  `analysis/synteny/results/` (`tables/`, `figures/`) rather than
  `data/synteny/`; per-pair caches go to `results/cache/`, which is
  git-ignored.

### D10. Download script

- `download_data.sh` builds its file list from `genomes.tsv`: gene tables
  for included genomes and one orthologue table per analysed pair (1,330
  files, ~0.7 GB). It still calls only `scripts/download_files.sh`.
- `RSYNC_RSH` is set to reuse one SSH connection (ControlMaster) for all
  files; this cut the download from roughly one SSH login per file to one
  in total. The control socket is in a short `mktemp -d /tmp/cm.XXXXXX`
  directory because Unix socket paths are limited to ~104 characters. It
  does not reference NeLS and is ignored by a non-SSH downloader.

### D11. Interim look at partial results (disclosed)

- While indices were being computed, clade medians for ~260 finished pairs
  were inspected (after D7 fixed the primary index, before any test was
  run). They showed that (i) relative gene orientation randomises in both
  Mortierellales and Mucorales by d ~ 0.4 subs/site, faster in Mucorales,
  whereas (ii) global order (Kendall's tau) stays at ~0.5-0.6 in deep
  Mortierellales pairs but drops to ~0.1 in Mucorales, and (iii) the strand
  index does not decay at a constant exponential rate in Mortierellales.
- The primary index was not changed. Kendall's tau is reported as the main
  secondary index because it corresponds most directly to the dot-plot
  pattern (positions, not orientation). The decay model form is revisited
  in D12 on the full data, using the shape of the decay only (not the clade
  difference).

### D12. Decay model: stretched exponential with a shared shape

- D8 assumed plain exponential decay. The interim look (D11) showed the
  strand index decaying slowly at first and then quickly in Mortierellales
  (0.96 at d = 0.04, ~0.7 at d ~ 0.15, ~0.05 at d ~ 0.45), which a constant
  rate cannot fit; per-pair rates would then depend on d, and clades with
  different divergence ranges among their pairs would not be comparable.
- Model changed to `I(d) = c * exp(-(lambda * d)^beta)`: clade-specific rate
  `lambda`, one shape `beta` shared by all clades, estimated per index and
  divergence measure by non-linear least squares on all pairs in range.
  `beta = 1` is the exponential model; `beta > 1` describes decay that
  accelerates, as expected when an index first tolerates rearrangements
  (e.g. small inversions that leave chromosome-scale order intact) and then
  breaks down. A shared shape cannot by itself create a difference between
  clades. Per-pair rates: `lambda_ij = (-log(I_ij / c))^(1 / beta) / d_ij`.
- The fitted curves are drawn over the data in the figures so the fit can be
  judged per clade.
- Implementation note: `directional_indices()` was rewritten in base R for
  speed (about 2x faster per pair single-threaded) after the first full run
  was started;
  `R/test_functions.R` checks that it reproduces the dplyr reference
  implementation exactly on synthetic genomes and on *M. zonata* vs
  *L. hyalina*. All pairs were recomputed with the new code.

### D13. Independent-pair selection: shortest paths first

- D8 drew independent pairs by greedy selection in uniformly random order.
  The first run showed that this gives few pairs per draw (median 4
  Mortierellales, 1-2 Umbelopsidales, 9 Mucorales), because a deep pair
  picked early blocks many branches. With 2 Umbelopsidales pairs a one-sided
  Wilcoxon test against 4 Mortierellales pairs cannot reach p < 0.05
  (minimum p = 1/15), so the Umbelopsidales comparisons were untestable.
- Changed to greedy selection of the shortest paths (fewest branches) first,
  ties broken at random, which approximates the maximal number of
  independent pairs that Maddison (2000) recommends. Pairs per draw (all
  genomes): 6 Mortierellales, 3 Umbelopsidales, 11-12 Mucorales (the maximum
  possible is 6 and 3 for the first two). Shortest-first favours closely
  related pairs; divergence is accounted for by the per-pair rate.
- Effect on the primary test (strand index, CDS distance, all genomes):
  Mucorales > Mortierellales median p 0.025 -> 0.0004; Umbelopsidales >
  Mortierellales median p 0.88 -> 0.74 (no evidence either way of the
  change). The direction of every comparison was the same under both
  selection rules. This change was made after seeing the first results and
  is disclosed here for that reason.
- Also fixed: the 95% range of per-clade median rates was computed after
  the median had overwritten the column (`summarise()` evaluates
  sequentially), which collapsed the interval to a point.

### D14. Model-free matched-divergence test and descriptive smoothers

- After the first figures, the shared-shape decay model visibly misfits
  parts of the data (Mucorales strand index levels off at ~0.05-0.15 instead
  of 0, because genes move in blocks that keep their orientation; the
  Mortierellales tau index stays ~1 among close pairs). To avoid relying on
  the model, a model-free test was added: raw normalised index values of
  phylogenetically independent pairs with 0.01 < d <= 0.15 (all three clades
  have pairs there; nothing is saturated), one-sided Wilcoxon tests, 1,000
  draws (shortest paths first, as in D13).
- The plain exponential model specified first (D8) is reported as a
  sensitivity analysis next to the stretched model.
- Main-figure curves are descriptive LOESS smoothers (degree 1, span 1)
  instead of the model fits; the model fits are in Supplementary Figure S5.
- Result: same conclusions as the rate-based tests (strand index, tau,
  correlation: Mucorales vs Mortierellales p = 0.004; Umbelopsidales vs
  Mortierellales p = 0.76; the same-chromosome index shows no
  Mucorales-Mortierellales difference, p = 0.60).

### D15. Genome table generated from the phylogeny; one rsync call per download

- `genomes.tsv` was first assembled by a one-off script that was not kept in
  the repo. It is now written by `R/00_genome_table.R` from the dated tree
  (`sco_cds_b500.date.nwk`, whose 61 tips are exactly the Mucoromycota
  genomes):
  - order = all tips below a node given as the MRCA of two tips
    (Mortierellales: gzPodHuml1 + ggMorZona1; Umbelopsidales: gzUmbIsab1 +
    gzUmbRama1; Mucorales: SynRace + gzMucPlum1);
  - CENP-A absent below MRCA(gzUmbIsab1, gzMucPlum1), CENP-C absent below
    the Mucorales node (the losses as described for this project; not read
    from a gene presence/absence table);
  - excluded genomes listed by name with the reason (MucCirc3, D3);
  - species, family and source joined from `genome_metadata_master.csv`;
    OrthoFinder species name matched in the `Orthogroups.tsv` header.
  The script checks that every tip gets an order, that the tree-derived
  order agrees with the metadata, and that every genome has an OrthoFinder
  name. The regenerated file is byte-identical to the earlier one, so pair
  directions and all results are unchanged.
- The pair rule (within-order pairs plus EBP-Nor pairs across orders) now
  lives in one function, `analysis_pairs()`, used both for the download list
  and by `01_pairs_and_qc.R` (previously duplicated in awk and R).
- `scripts/download_files.sh` now passes all paths to a single
  `rsync --files-from` call instead of one rsync per file. `-k` makes
  symlinked directories on NeLS (`data/orthofinder/results`) arrive as real
  directories. This replaces the SSH connection-reuse workaround in D10.
  Checking all 1,287 files takes ~4 s when they are already present.

### D16. Sensitivity: Mucor versus the other Mucorales genera (post hoc)

- Prompted by the data: in the decay plots, the few Mucorales pairs from
  genera other than *Mucor* (*Absidia*, *Cunninghamella*, *Lichtheimia*) lie
  above the Mucorales trend, and 66 of the 71 Mucorales pairs with
  d_min_rate < d <= 0.3 are *Mucor* pairs. The question was whether the
  Mucorales result is a *Mucor* effect rather than a Mucorales one.
- *Mucor* is defined as all tips below MRCA(gzMucPlum1, gzMucHiem1). This
  clade holds exactly the 20 included *Mucor* genomes (plus the excluded
  MucCirc3) in both the ML and the dated tree, so *Mucor* is monophyletic
  here. Mucorales pairs are split into *Mucor* pairs and pairs within the
  other genera (21 genomes); the 14 pairs between the two groups in the
  rate range are dropped.
- The rate tests (stretched and exponential models, CDS distance, all
  genomes) and the matched-divergence tests are repeated with the two groups
  in place of Mucorales, with their own independent-pair draws. Comparisons:
  each group vs Mortierellales, other Mucorales vs Umbelopsidales, and
  *Mucor* > other Mucorales (direction chosen after seeing the plot).
  Umbelopsidales vs Mortierellales is repeated within these draws so that
  all p-values in the split figure come from the same draws.
  The split (`split_mucor()`, group "Other Mucorales") is defined once in
  `functions.R` and used by `03_statistics.R` and `04_figures.R`.
  Per-pair rates are those of the main analysis (same shared beta and
  ceiling). Outputs: `mucor_split_by_group.tsv`, `mucor_split_tests.tsv`.
  The draws for the main analysis come first from the seeded RNG stream, so
  all earlier tables are unchanged (checked byte for byte).
- Result (strand index, stretched model): the other Mucorales genera are
  faster than Mortierellales (median rate 6.7 vs 1.7, p = 0.004, all
  draws p < 0.05; tau and correlation p = 0.011). At matched divergence
  (3 vs 4 independent pairs) their strand index is 0.35 vs 0.90, p = 0.026,
  the smallest attainable. GOC and conserved adjacency are weaker
  (p = 0.06-0.09); same chromosome shows no difference. *Mucor* is faster
  than the other genera (rate 12.2 vs 6.7, p = 0.037, 84% of draws). The
  Mucorales-Mortierellales conclusion does not depend on *Mucor*; rates
  vary within Mucorales.
- Supplementary Figure S8 (`figS_decay_mucor_split`) repeats Figure 1B with
  the two groups, with p for each group against Mortierellales in the
  matched panel. *Mucor* keeps the Mucorales colour and square marker; other
  Mucorales are teal `#2A9D8F` with diamonds. With the three clade colours
  this passes the palette validator (all-pairs CVD ΔE >= 13.5, normal-vision
  ΔE >= 16.4, contrast >= 3:1); purple, pink and light-red candidates failed.

### D17. Exploration: why the strand index falls while Kendall's tau barely moves

- Prompted by close *Mucor* pairs (gzMucPlum2 vs other *M. plumbeus*
  strains, d = 0.011) with strand index 0.69-0.83 but tau 0.96-0.99.
  `R/explore_strand_vs_tau.R` (not part of `run_all.sh`) draws dot plots and
  counts runs of consecutive genes in the minority orientation of their
  chromosome pair for eight pairs. Outputs:
  `results/figures/explore_strand_tau_{dotplots,runs}`,
  `results/tables/explore_inverted_runs.tsv`.
- Why the indices differ: per chromosome pair the raw strand index is
  1 - 2 x (fraction of genes in the minority orientation), so every inverted
  gene counts the same whatever the inversion size. Tau counts reversed gene
  pairs: a clean inversion of k of n genes lowers it by about 2 (k/n)^2.
  Inversions that are small relative to the chromosome lower the strand
  index but hardly change tau; tau falls when genes move far relative to each
  other (large or overlapping inversions, transpositions).
- Findings (raw indices, direction a -> b):
  - gzMucPlum2 vs gzMucPlum3: 639 inverted genes (7.6%) in 111 runs, largest
    38 genes, 98% contiguous in both genomes (simple inversions). Strand
    0.85; tau if every run were a clean inversion 0.997, observed 0.993.
  - gzMucPlum3 vs gzMucPlum5 (d = 0.001): 788 inverted genes in only 32 runs,
    one of 280 genes. A few large inversions between near-identical strains:
    real polymorphic inversions or scaffold orientation errors in one
    assembly (not distinguishable with gene positions alone).
  - gzMucFrag2 vs gzMucFrag3 (d = 0.021): 36% of genes inverted, runs up to
    315 genes, 70% contiguous; observed tau 0.75 vs 0.91 expected from the
    inversions alone, so blocks have also moved along chromosomes.
  - Mortierellales at similar or larger divergence: MorAlpi3 vs gzMorAlpi1
    (d = 0.014) 3 single inverted genes; ggMorZona1 vs gzLinHyal1
    (d = 0.040) 194 genes in 39 runs.
- Conclusion: in close *Mucor* pairs the strand index drops because of many
  small, in-place inversions; Mortierellales pairs at similar divergence have
  almost none. No change to the analysis.
- `R/plot_functions.R` now holds the plot theme, figure export and dot-plot
  code (moved out of `04_figures.R` unchanged, so both scripts can use it).
  `04_figures.R` now sets the seed so jittered panels are reproducible; two
  consecutive runs give byte-identical PNGs.

### D18. Rearrangement counts from signed conserved adjacencies (post hoc)

- Prompted by D17: the strand index counts inverted genes, not events (one
  inversion of 49% of a chromosome gives the same value as many small ones
  covering the same genes), and tau weights events by roughly the square of
  their size. Neither estimates how many rearrangements happened.
- A scratch simulation (random inversions on 1,000 genes, three size
  distributions, 20 replicates) gave Spearman correlations with the true
  number of inversions, sizes pooled, of -0.69 (strand), -0.34 (tau),
  -0.99 (unsigned conserved adjacency) and 0.99 (signed breakpoints). The
  unsigned adjacency misses single-gene inversions. Correcting the signed
  count for repeated breaks, k = log(1 - b / (n - 1)) / log(1 - 2 / n),
  recovered 487-508 of 500 inversions for every size distribution.
- Added to `directional_indices()`: `sadj` and `sadj_intra`, the fraction of
  (intra-chromosomal) adjacencies whose genes are also adjacent in the other
  genome in the same order and orientation (the adjacencies inside collinear
  blocks). Normalised and averaged over directions like the other indices,
  and added to the tested indices (micro scale). New checks in
  `test_functions.R`: an inversion and a single-gene inversion each give two
  signed breakpoints; 500 random inversions of 5, 50 or 500 genes on 5,000
  genes are recovered within 10%; the reference implementation includes the
  new index.
- Event counts: `rearrangements_per_100()` converts the index into
  rearrangements per 100 anchors, -50 * log(I / c). It assumes that each
  event breaks two adjacencies at random positions (random breakage,
  Nadeau & Taylor 1984; the logic of the IEBP estimator, Wang & Warnow
  2001). Under the exponential model, 5 x lambda is the number of
  rearrangements per 100 anchors per 0.1 subs/site. Counts are per anchor
  (gene with a one-to-one orthologue: 59-85% of genes per pair), not per
  gene.
- Genes inverted per rearrangement, log(S / c_S) / log(I / c_I) (strand
  index S falls as exp(-2 k L / n)), for pairs with d <= 0.15 and at least
  0.5 rearrangements per 100 anchors. Descriptive only: the independent-pair
  draws pick the closest Mortierellales pairs, which have too few
  rearrangements (0-0.6 per 100 anchors, at the noise level) for an estimate,
  so a test was not possible.
- `02_pair_indices.R` now recomputes cached pairs that lack an index. All
  1,158 pairs were recomputed (16 min); every previously existing column of
  `pair_indices.tsv` and every previously existing row of the statistics
  tables is byte-identical (checked against a copy).
- Outputs: `rearrangements_by_pair.tsv`, `rearrangement_rates.tsv`,
  `inversion_size_by_clade.tsv`; Supplementary Figure S9
  (`figS_rearrangements`); signed adjacency added to Supplementary Figures
  S2, S4 and S5.
- Results (signed conserved adjacency, CDS distance, all genomes):
  - Independent pairs (mostly close pairs): Mucorales accumulate about 4.7x
    more rearrangements per unit divergence than Mortierellales (3.96 vs
    0.84 per 100 anchors per 0.1 subs/site; Umbelopsidales 0.10). Rate test
    Mucorales > Mortierellales p = 0.008 (both models; protein distance and
    time p = 0.014; EBP-Nor only p = 0.18). Matched window (d <= 0.15): median
    1.65 vs 0.44 rearrangements per 100 anchors, p = 0.017.
  - *Mucor* drives most of the excess in event counts: *Mucor* 4.36 vs
    other Mucorales 1.94 per 100 anchors per 0.1 (Mucor > other p = 0.026;
    other Mucorales > Mortierellales p = 0.06, matched p = 0.11). For the
    strand index the other genera did differ from Mortierellales (D16).
  - Close pairs: Mucorales rearrangements invert more genes. Median genes
    inverted per rearrangement 21.5 (IQR 14-28, 26 pairs) vs 6.3 (4-10,
    13 pairs) in Mortierellales.
  - Deep pairs do not follow the shallow pattern. At d 0.45-0.65,
    Mortierellales pairs have more breakpoints than Mucorales pairs (median
    24.4 vs 18.8 per 100 anchors; about 14 vs 12 per 100 genes). The rate per unit
    divergence within Mortierellales rises from ~1.9 per 0.1 within
    *Linnemannia* to 3.5-6.1 between genera (medians by genus pair),
    similar for all genomes. All
    deep Mortierellales pairs share the basal branches of the order, so
    this is effectively few independent contrasts. Fitted to all pairs, the
    decay of the signed adjacency is exponential (shared beta = 1.04) with
    lambda 0.89 (Mortierellales) vs 0.71 (Mucorales); the independent-pair
    rates, dominated by close pairs, give the reverse order.
  - Interpretation: at shallow divergence Mucorales have both more and
    larger rearrangements. Over the deep Mortierellales branches the
    number of rearrangements is as high or higher, but they are local:
    the chromosome-scale order (tau about 0.5) is kept, whereas in
    Mucorales it is lost. The Mucorales excess in strand and tau at depth
    therefore reflects what the rearrangements do, not how many there are.
  - Possible artefacts that inflate deep counts: breakpoint reuse
    (fragile regions; Biller et al. 2016) makes counts underestimates, not
    overestimates; orthology and annotation errors rise with divergence and
    would add breakpoints in both clades; anchor density (59% of genes in
    deep Mortierellales pairs vs 69% in Mucorales) was checked above.

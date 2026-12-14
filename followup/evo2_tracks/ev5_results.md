# ev5 — Evo 2 sequence scoring of the two DECIPHER patient deletions: RESULTS

Pre-registration: [ev5_preregistration.md]({{artifact:5a4d9e89-9329-4c53-a55c-d59b8b4ba82c}}), saved 2026-11-30T17:37:07Z,
before any Evo 2 request. Scoring ran 2026-11-30T17:37:47Z to 2026-12-01T03:52:01Z. Every number below is read from
[ev5_results.csv]({{artifact:58835249-a61b-4cd3-8b95-196ad949cd78}}) (analysis level; same content in
[ev5_results.parquet]({{artifact:bdcab46a-ccfc-4b03-a0c6-942bfae397e5}})) or
[ev5_elements.csv]({{artifact:28b474f0-2213-4764-b35a-f8801f6edd99}}) (one row per element x interval reading; also
[ev5_elements.parquet]({{artifact:08fa9ee5-1792-483f-829b-fae374a3d4ec}})).

## 1. PRIMARY VERDICT: NOT SUPPORTED

| quantity | value |
|---|---|
| universe | scorable genes (canonical exon union >= 200 bp) of chr5 GRCh37 reading, GRCh38 chr5:125,950,710-136,766,557 |
| N | 244 |
| FBN2 normalised constraint score S (mean per-base z over 10,927 exonic bp) | 2.133 |
| R = genes with S >= S_FBN2 | **20** |
| one-sided rank p = R / N | **0.082** |
| pre-registered threshold | R <= 12 (p <= 0.05) |
| assessability | all four checks passed: FBN2 scorable; N >= 20; 550 of 550 background windows scored on both strands; 100% of interval bases scored on both strands |

**FBN2 does not stand out** by Evo 2 sequence predictability among the genes of patient 260667's deletion. It is in
the top decile (rank 20 of 244) but not in the pre-registered top 5%. This mirrors M1, where FBN2 was rank 4 of 65
against a top-5% target of rank <= 3, also unmet.

![ev5 figure: (a) the repeat confound before and after normalisation on 550 background windows; (b) primary ranking of the 244 scorable genes, FBN2 circled, dashed line = top 5%; (c) mean per-base z in 50-kb bins along the primary interval with both readings' breakpoints; (d) Evo 2 score vs M1 network diffusion z over the 65 genes both methods scored]({{artifact:107daffc-9e11-42e7-843d-72d76f350f0d}})

Figure: [ev5_figure.png]({{artifact:107daffc-9e11-42e7-843d-72d76f350f0d}}) / [ev5_figure.pdf]({{artifact:a30fa260-7b5e-4c31-aaba-917860f18b58}}).

## 2. Secondary analyses (pre-registered, all uncorrected, descriptive)

**S6 build sensitivity (GRCh38 reading of chr5).** FBN2 rank 20 of 236, p = 0.085. Same conclusion under both builds.

**S7 alternative scores (primary reading).**

| score / universe | FBN2 R / N | p |
|---|---|---|
| entropy score (-mean zH), exons | 28 / 244 | 0.115 |
| raw unnormalised mean log-likelihood, exons | 21 / 244 | 0.086 |
| protein-coding genes only | 14 / 84 | 0.167 |
| minimum 500 bp | 19 / 190 | 0.100 |
| gene body | 119 / 244 | 0.488 |
| CDS only (protein-coding) | 38 / 84 | 0.452 |

No variant puts FBN2 in the top 5%. Normalisation barely moved FBN2 (raw rank 21, normalised rank 20).

**S10 named genes (primary universe, rank of 244, S).** FBN2 20 (2.133); LMNB1 18 (2.139); TGFBI 54 (1.620);
MEGF10 78 (1.259); SMAD5 91 (1.040); P4HA2 92 (1.034); PITX1 102 (0.857). M1's composite leaders SMAD5 and P4HA2 sit
mid-ranking here. MEGF10 and PITX1, the blueprint's epistasis partners, are unremarkable, as they were in M1.

**S2, the 19 protein-coding genes M1 could not score.** Median rank 48. Four are in the top 5% and five rank above
FBN2. The four top-5% genes (ranks 1, 2, 7, 8: ENSG00000273345, ENSG00000272772, ENSG00000273217, ENSG00000310592)
are all Ensembl "novel protein / novel transcript" loci whose canonical exons overlap the exons of other genes:
CDKL3/PPP2CA, PPP2CA/SKP1/MIR3661, FNIP1/RAPGEF6 and C5orf24/DDX46 (post-hoc Ensembl lookup,
[ev5_raw.tar.gz]({{artifact:487ccb30-9464-4f74-8613-3c5ee474ca32}}) `results/ev5_posthoc_unnamed_pc_genes.csv`). Their
scores re-use exon sequence of neighbouring genes, so they are not independent elements. The fifth gene above FBN2 is
C5orf63 (rank 15).

**S3, the 196 non-coding genes.** 160 reach 200 scored bp. Six rank above FBN2: five mitochondrial pseudogene
fragments (MTND4P12 rank 3, MTND6P4 5, MTND4LP30 6, MTND5P11 12, MTCYBP18 14) and the unitary pseudogene FBXL21P (11).
By biotype, the median S is 1.508 for processed pseudogenes (n = 33) and -0.190 for lncRNA (n = 111).
Protein-coding vs non-coding median S is 1.477 vs -0.127 (Mann-Whitney p = 1.5e-20). The mitochondrial fragments
(nuclear copies of mtDNA) are the multi-copy confound anticipated in the pre-registration (section 8). The model has
seen mtDNA in very many genomes, so high predictability here does not indicate constraint at this locus.

**S5, agreement with M1 (65 genes both methods scored).** Spearman rho of S with M1's leave-locus-out diffusion z =
0.107 (p = 0.40); with M1's composite = 0.297 (p = 0.016); with -LOEUF = 0.235 (p = 0.060). Evo 2 sequence
predictability is unrelated to network proximity. Its weak agreement with the composite plausibly runs through the
composite's gnomAD constraint component (inference, not tested).

**S11 promoters.** The FBN2 promoter (canonical TSS -1,000/+500) ranks 271 of 280 promoters (S = -0.401). FBN2 exons
score high, its gene body is at background level (S = -0.001), and its CDS is S = 2.336.

**S4 breakpoints (+-10 kb, 20 x 1-kb bins vs 3,300 background 1-kb blocks).** All four chr5 breakpoint regions are
**below** background (mean z -0.084, -0.165 for the primary reading; -0.200, -0.225 for the GRCh38 reading; upper-tail
percentiles 0.87-0.9998), and no chr5 bin is in the background top 5%. The chrX breakpoint regions are above background
(GRCh38 reading 0.246 and 0.286; GRCh37 reading 0.219 and 0.013). That elevation follows chrX's repeat content (see S1)
and uses a null that treats 1-kb blocks as independent. DECIPHER breakpoints are array-resolution, so the true junctions
are unknown.

**S12 intergenic.** The 1,912,019 intergenic bases of the primary interval have mean z = -0.058 (50-kb profile in
panel c; table `results/ev5_intergenic_bins.csv` in the raw archive).

**S1, chrX ZC4H2 deletion (first analysis of patient 262492 in this project).** Main reading GRCh38
(chrX:64,954,439-65,187,584, the only reading that overlaps ZC4H2):
- The deletion contains ZC4H2's promoter and 5' end only: 126 bp of canonical exon, **below the 200-bp minimum**,
  reported flagged. These 126 bp score S = 2.568 (CDS part, 53 bp: 2.654); 2.4% of chr5 protein-coding exon scores
  are as high.
- ZC4H2 promoter (1,500 bp, all inside): S = 0.362. 20.4% of chr5 interval promoters score as high; length-matched
  background upper-tail percentile 0.117. Not exceptional.
- ZC3H12B in-interval exons (513 bp): S = 0.723; 86.9% of chr5 protein-coding exons score as high.
- Whole interval: S = 0.161 over 233,146 bases. The pre-registered length-matched percentile is 0.0005, but this
  null is anti-conservative for long regions (independent windows). A post-hoc repeat-matched check shows the
  elevation is the residual repeat confound: the interval is 84% soft-masked, and the 87 background windows with
  >= 79% masking have median z 0.159, 48% of them >= 0.161.
- GRCh37 reading (MSN region, sensitivity): MSN exons (2,977 bp) S = 1.314 (59.5% of chr5 protein-coding exons as
  high). Whole interval S = 0.200, against a median of 0.098 in the 150 background windows of similar masking (28.7%
  >= 0.200).
- Conclusion: Evo 2 likelihood gives no locus-specific signal at the ZC4H2 deletion beyond what repeat content predicts.

**S9, the GC / repeat confound and what the normalisation did.** On the 550 background windows, raw mean
log-likelihood tracks repeat-masked fraction (Spearman 0.772) and GC (0.154). After the per-base cell normalisation
(local GC x repeat-mask x CpG, 44 cells, >= 2,013 background bases each, 3,379,200 bases), these fall to 0.336 and
-0.082. Repeat-masked bases are far more predictable than unmasked ones (cell-weighted mean -0.685 vs -1.215 nats).
The normalisation removes most but not all of the repeat effect, because it codes repeat status as yes/no and
young repeats are more predictable than old ones. Across the 244 primary-universe genes it **over-corrects**: S
correlates negatively with exonic repeat fraction (rho -0.408) and GC (rho -0.273), compared with -0.144 and -0.095
for the raw score. FBN2's exons are 2.3% repeat-masked, so this residual does not drive its rank (raw rank 21).

## 3. Post-hoc analyses (NOT pre-registered; none can change the verdict)
- **Removing non-independent and multi-copy elements.** Excluding the four "novel" readthrough genes: FBN2 16 / 240
  (p = 0.067). Excluding all pseudogenes: 14 / 207 (p = 0.068). Excluding both: **10 / 203 (p = 0.049)**, just
  inside 5%. Protein-coding genes without the readthrough genes: 10 / 80 (p = 0.125). The one variant under 0.05
  combines two exclusions chosen after seeing the ranking; that is the forking path the pre-registration exists to
  block. It is reported for transparency, not as evidence. Against the other protein-coding genes, the biologically
  relevant comparison, FBN2 is not in the top 5% under any variant. The nine named protein-coding genes above it are
  C5orf63, LMNB1, GRAMD2B, CHSY3, RAPGEF6, AFF4, VDAC1, CDKL3 and MACROH2A1.
- Ensembl lookup of the four novel genes (S2 above) and the repeat-matched chrX check (S1 above).
- **Strand agreement (requested by the lead after evA's finding that the hosted endpoint is not strictly causal).**
  Forward- vs reverse-strand log-likelihood of the same bases
  ([ev5_qc_strand_agreement.csv]({{artifact:9f59acea-2cdf-4e5e-8759-dbd8a3db03de}})):

  | set | base | 100-bp block | 1-kb block | window / element |
  |---|---|---|---|---|
  | background, 550 windows (Spearman) | 0.684 | 0.930 | 0.984 | 0.993 (6,144-bp windows) |
  | chr5 primary interval (Spearman) | 0.684 | 0.940 | 0.986 | 0.957 (244 genes, raw exon means) |

  Element-level scores are stable across strands. Mean log-likelihood does not change with context length between
  1,024 and 7,168 bp (forward, per 1-kb context bin: -0.919 to -0.940 nats).

## 4. What this cannot show
- **n = 1 patient per deletion.** Nothing here establishes that FBN2, ZC4H2 or any co-deleted gene causes either
  patient's phenotype. Whether the epistatic model holds (FBN2 + neighbours) cannot be addressed by a per-element
  sequence score.
- **An Evo 2 likelihood is a prior over DNA sequence, not a phenotype, dosage or haploinsufficiency model.** High
  predictability can reflect conservation, generic coding-sequence statistics (protein-coding exons outscore
  non-coding exons by ~1.6 SD), or multi-copy sequence the model has memorised (mitochondrial pseudogenes, readthrough
  loci, unmasked repeats). "Constraint" is shorthand here; the score was never calibrated against measured constraint.
- **GC / repeat confound.** It was addressed by covariate-cell normalisation against a GC- and gene-density-matched
  genome-wide background of identical window geometry. It is reduced, not removed (S9), and between elements the
  normalisation over-corrects for repeat content.
- **Causality of the hosted model.** evA (a sibling track) found that changing one base shifts log-probabilities at
  earlier positions (median 0.267 nats), so the hosted forward pass is not strictly left-to-right. The design assumes
  that each scored base has >= 1,024 bp of left context only, and that the burn-in removes start-of-window effects.
  That assumption rests on a clean autoregressive pass, which this endpoint may not provide. Reference-only scoring
  has no ref/alt contrast to corrupt, and the strand agreement above is high, but the per-base score may include some
  right-context information.
- **Null approximations.** The length-matched (S8) and breakpoint (S4) nulls draw independent background windows or
  blocks, which ignores regional correlation. Percentiles for long regions (whole chrX intervals, +-10-kb breakpoint
  regions) are anti-conservative.
- **Build ambiguity.** DECIPHER coordinates have no stated build (M10 inferred GRCh38 for patient 262492). Both
  readings were run, and the primary conclusion is identical under both (R = 20 in each).
- **Reproducibility.** Scores come from the NVIDIA-hosted Evo 2 40B endpoint, whose weights version is not reported.
  Reproduction needs the open Evo 2 40B weights and the logged request bodies in
  [ev5_requests.jsonl]({{artifact:18d14e9a-a1f0-480c-ac11-524f4c86c219}}).

## 5. Deviations (with magnitude)
1. **Pacing changed** (pre-registered: one request at a time, >= 6 s between starts, <= 10/min). The endpoint hung
   intermittently (300-714 s per request at times; 231 client timeouts, 3 HTTP 502 and 1 HTTP 504, all retried):
   - 17:38Z: 1 lane.
   - 21:22Z: 2 lanes at >= 12 s each; read timeout cut from 420 s to 150 s, with timed-out jobs re-queued.
   - 22:38Z: 3 lanes at >= 18 s (still <= 10/min).
   - After the lead raised the ceiling (other tracks finished): 6 lanes at <= 30/min from 00:06Z, 10 lanes at
     <= 30/min from 00:23Z.

   Scores are unaffected: the endpoint is deterministic (pilot: identical output sha256 on a repeat call), each job is
   stored once (0 jobs scored twice), and the bodies are identical.
2. **Queue order changed** at 22:56Z: jobs covering exons and promoters first, then chrX, then the rest. Order only;
   no job was dropped, and all 4,454 jobs completed.
3. **Request log name.** The worker wrote `logs/evo2_requests.jsonl` and `logs/ensembl_requests.jsonl` (both in the raw
   archive). As the pre-registration names it, they are merged into
   [ev5_requests.jsonl]({{artifact:18d14e9a-a1f0-480c-ac11-524f4c86c219}}): 5,453 records, comprising 762 Ensembl
   requests and 4,691 Evo 2 requests, each with its exact 8,192-bp body and a response summary.
4. **Extra requests outside the design:** 2 pilot Evo 2 calls (technical check only) and 4 post-hoc Ensembl gene
   lookups.
5. **Brief vs design.** The brief estimated ~1,320 windows per strand for chr5; the design ran 1,605 per strand. It
   needs stride 7,168 and covers the union of both readings plus 10-kb flanks. That is more coverage, not less.
6. **"Matched on length."** Background intervals are matched to the interval tiles by identical window geometry,
   GC and gene density. Element-length matching enters only through the S8 null, as pre-registered.
7. **Post-hoc analyses added** (section 3), all labelled. The chrX secondary relies on the ZC4H2 promoter, because
   only 126 bp of its exon lie inside the deletion (pre-specified flag).
8. Nothing was subsampled, capped or substituted: 550 of 550 background windows, 100% of bases in all four interval
   readings scored on both strands.

## 6. Files
- [ev5_preregistration.md]({{artifact:5a4d9e89-9329-4c53-a55c-d59b8b4ba82c}}): design, saved before any model call.
- [ev5_results.csv]({{artifact:58835249-a61b-4cd3-8b95-196ad949cd78}}) /
  [.parquet]({{artifact:bdcab46a-ccfc-4b03-a0c6-942bfae397e5}}): every analysis-level number (status column:
  primary / secondary / post hoc / QC), including request accounting.
- [ev5_elements.csv]({{artifact:28b474f0-2213-4764-b35a-f8801f6edd99}}) /
  [.parquet]({{artifact:08fa9ee5-1792-483f-829b-fae374a3d4ec}}): per element (exons, gene body, promoter, CDS) x
  interval reading: S, entropy score, raw log-likelihood, GC, repeat fraction, length-matched background percentile,
  ranks, M1 columns.
- [ev5_breakpoint_bins.csv]({{artifact:595a71c3-6486-49f3-85bd-16d136bcec76}}): S4 1-kb bins.
- [ev5_qc_strand_agreement.csv]({{artifact:9f59acea-2cdf-4e5e-8759-dbd8a3db03de}}): strand QC.
- [ev5_requests.jsonl]({{artifact:18d14e9a-a1f0-480c-ac11-524f4c86c219}}): every request body and response summary.
- [ev5_raw.tar.gz]({{artifact:487ccb30-9464-4f74-8613-3c5ee474ca32}}) (855 MB, sha256 4bca0b18...): Ensembl sequences
  and annotation cache, every Evo 2 output (per window and strand, log-probabilities of A/C/G/T over the full
  vocabulary), per-base assembled scores, code (`src/`, `tests/` with 8 passing unit tests), logs. Re-run offline
  with `python src/run_analysis.py`.

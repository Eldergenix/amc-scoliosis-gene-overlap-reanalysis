# ev5 — Evo 2 sequence scoring of the two DECIPHER patient deletions: PRE-REGISTRATION

**Written and saved (UTC): 2026-11-30T17:37:07Z**

State at the time of writing: **no Evo 2 request has been sent** (not even the pilot). Fetched so far, all from
Ensembl REST release 116 (GRCh38.p14, rest.ensembl.org): soft-masked reference sequence of the intervals, gene /
transcript / exon / CDS annotation of the intervals, the genome-wide protein-coding gene table (20,033 genes, for gene
density), and the sequence of 6,000 random background candidate windows (GC, soft-mask fraction and gene density only).
No likelihood, entropy or other model output exists. M1's diffusion scores exist (published in M1) and are used only
in secondary S5.

## 1. Question
Inside DECIPHER patient 260667's chr5 deletion, does FBN2 stand out from the other annotated genes of the interval by
an Evo 2 sequence-constraint score that is normalised for GC, repeat and CpG composition against a matched genome-wide
background?

## 2. Coordinates, build, annotation (read from the restored repository, not from the brief)
Source: `results/m10/m10_summary.json` (loci table) and `results/m1/chr5_summary.json`; gene lists
`results/m1/chr5_interval_gene_content.csv` (285 rows) and `results/m10/chrX_interval_gene_content.csv` (11 rows).
All work is in GRCh38 with Ensembl 116, as in M1.

| interval | reading | GRCh38 coordinates (1-based, inclusive) | role |
|---|---|---|---|
| chr5, patient 260667 | DECIPHER coordinates read as GRCh37, lifted (M1/M10) | chr5:125,950,710-136,766,557 | **PRIMARY** |
| chr5, patient 260667 | read as GRCh38 | chr5:125,286,403-136,102,246 | sensitivity S6 |
| chrX, patient 262492 | read as GRCh38 (only reading that overlaps ZC4H2; M10 finding) | chrX:64,954,439-65,187,584 | secondary S1 (main chrX reading) |
| chrX, patient 262492 | read as GRCh37, lifted | chrX:65,734,577-65,967,742 | secondary S1 sensitivity |

Reproduced from annotation: 280 Ensembl genes overlap the primary chr5 interval (84 protein-coding), identical to M1's
list; 268 (81) under the GRCh38 reading. Each gene's elements come from its **Ensembl canonical transcript**.

## 3. Scoring procedure (fixed before any model call)
- **Model:** Evo 2 40B, NVIDIA hosted `arc/evo2-40b/forward`, body `{"sequence": <8,192 bp, upper case>,
  "output_layers": ["unembed"]}`. The output (1, 8192, 512) is next-token logits over the byte vocabulary.
- **Tiling:** windows of 8,192 bp, stride 7,168 bp, over each interval +-10 kb (chr5: the union of both readings, one
  tiling: 1,605 windows; chrX: 36 windows per reading). Each window is also sent as its reverse complement (a separate
  request). The forward request scores positions [w+1,024, w+8,192); the reverse request scores [w, w+7,168) (the
  first 1,024 bp of each request are burn-in and discarded). Every base of each interval +-10 kb therefore gets exactly
  one forward and one reverse score, each with >= 1,024 bp of left context on its own strand. Windows containing N are
  not sent (none in the intervals).
- **Per-base log-likelihood:** log-softmax over the full 512-symbol vocabulary, taken at the codes of A, C, G, T and
  renormalised over those four. Output row i is taken as the prediction for position i+1. **Pilot check (technical,
  one background window, sent twice):** the alignment (row i -> i+1 versus row i -> i) with the higher mean
  log-likelihood of the observed base is used; identical-output determinism of the two calls is recorded. The pilot
  window is a background window, not an interval window; nothing else from it is used for any decision.
- Forward score f_j = log P(b_j | upstream sequence); reverse score r_j = log P(complement(b_j) | downstream sequence,
  read on the minus strand). **Combined per-base score c_j = (f_j + r_j) / 2.** Per-base entropy H_j = mean over the
  two strands of the entropy (nats) of the renormalised 4-base predictive distribution.
- A base is **scored** only if both strands returned a score. Failed requests are retried (backoff on 429/5xx);
  permanently failed windows leave their bases unscored and are reported.
- **Pacing:** one request at a time, >= 6.0 s + U(0, 1) s between request starts (<= 10 requests/min). Every request
  body (including the sequence) and a response summary are logged to ev5_requests.jsonl. Planned total: 4,454 requests
  (background 1,100; chr5 3,210; chrX 144), about 8 h.

## 4. Background and normalisation (the GC / repeat confound)
- **Background:** 550 genomic windows of the same 8,192-bp geometry (target >= 500 scored), drawn with seed 20261130
  uniformly over GRCh38 chr1-22 and X (probability proportional to length; no N; excluding the chr5 tiling region
  +-1 Mb and the chrX tiling region +-1 Mb), stratified to match the 1,510 primary-interval tiles on **GC content**
  (quintiles of the interval tiles: edges 0.3634, 0.3853, 0.4118, 0.4550) **x protein-coding gene density**
  (genes overlapping +-500 kb of the window centre; tertiles of the interval tiles: edges 5, 10), 15 strata, counts
  proportional to the interval's tiles (no stratum shortfall). **Length matching:** identical window geometry.
  Achieved medians: GC 0.397 (interval tiles 0.399), gene density 7 (7), soft-masked fraction 0.517 (0.522).
- Background bases = positions [w+1,024, w+7,168) of each background window (6,144 per window), where both strands are
  scored.
- **Per-base covariate cell k(j):** local GC of the 101-bp window centred on the base, binned in steps of 0.05
  (bins with < 2,000 background bases in a repeat x CpG stratum are merged inward towards the central bins; interval
  bases outside the background range go to the nearest bin) x repeat status (base lower case in Ensembl's soft-masked
  sequence: RepeatMasker + TRF + Dust) x CpG status (base belongs to a CG dinucleotide on the forward strand).
- **Per-base z:** z_j = (c_j - mu_k) / sigma_k, mu_k and sigma_k = mean and SD of c over background bases in cell k.
  Likewise zH_j for entropy.
- **Element score (normalised constraint score):** S_e = mean of z_j over the element's scored bases. It is a
  per-base effect size in background-SD units (not a significance value), so it does not grow with element length.
  Higher S_e = Evo 2 predicts the reference sequence better than background sequence of the same GC / repeat / CpG
  composition. This is called "constraint" for brevity; section 8 says why it is not the same thing.

## 5. Elements
- **Gene element (primary):** the union of the canonical transcript's exons, restricted to bases inside the interval
  reading being analysed.
- **Scorable:** >= 200 scored bases inside the interval. From annotation, 244 of the 280 primary-reading genes reach
  200 exonic bp (all 84 protein-coding; excluded: snRNA 8, miRNA 8, misc_RNA 8, processed pseudogene 5,
  unprocessed pseudogene 2, rRNA pseudogene 2, snoRNA 1, vault RNA 1, lncRNA 1); GRCh38 reading 236 of 268.
  FBN2: 65 exons, 10,927 exonic bp, all inside both readings.
- **Promoter (secondary):** [TSS-1,000, TSS+500) on the canonical transcript's strand, clipped to the interval.
- **Gene body (secondary):** gene span clipped to the interval. **CDS (secondary):** canonical CDS, protein-coding only.
- **Unannotated (intergenic) sequence** is not an element and does not enter the primary universe; it is summarised
  descriptively (S12).

## 6. PRIMARY TEST (the only primary of this track)
- **Universe:** scorable genes (any biotype) of the primary chr5 interval (expected N = 244).
- **Outcome / statistic:** R = number of universe genes with S_e >= S_FBN2 (FBN2 counts itself; ties count against
  FBN2). One-sided rank p = R / N.
- **Predictor:** identity "is FBN2" (the M1 single-gene hypothesis).
- **Null:** FBN2 is an exchangeable random draw from the universe, so R is uniform on 1..N and P(R <= r) = r / N.
- **Decision rule:** **supported** (FBN2 stands out) if p <= 0.05, i.e. R <= floor(0.05 N) (= 12 if N = 244);
  otherwise **not supported**. The smallest attainable p is 1/N.
- **Minimum-n / assessability:** FBN2 scorable; N >= 20; >= 500 background windows scored on both strands;
  >= 95 % of primary-interval bases scored on both strands. If any fails, the primary is **not assessable**.
- No other score definition, universe or threshold will replace this one after results are seen.

## 7. Secondary analyses (all uncorrected, descriptive; none can rescue the primary)
- S1 chrX: GRCh38 reading (main): S_e of the ZC4H2 promoter (1,500 bp inside), ZC4H2's in-interval exons (126 bp,
  below the 200-bp minimum, reported flagged), ZC3H12B and the pseudogene; percentiles against the chr5
  primary-interval promoters / genes and against the length-matched background (S8); whole-interval mean z vs the
  background. GRCh37 reading (MSN region) as sensitivity, same summaries.
- S2: the 19 protein-coding genes M1 could not score: S_e and rank in the primary universe.
- S3: the 196 non-coding genes: S_e by biotype, top 10.
- S4: breakpoints (chr5: 125,950,710 and 136,766,557 primary; 125,286,403 and 136,102,246 GRCh38 reading; chrX both
  readings): mean z in 1-kb bins over +-10 kb, each bin's percentile against the 3,300 background 1-kb blocks; region
  mean vs means of 20 random background blocks. DECIPHER breakpoints are array-resolution.
- S5: Spearman rho of S_e with M1's diffusion score (rwr_z_leave_locus_out) over the 65 genes both methods scored;
  also with M1's composite and with -LOEUF. Two-sided p.
- S6: GRCh38 reading of chr5: FBN2's R / N with the same rule.
- S7: alternative scores: entropy (-mean zH), gene body, CDS only, protein-coding-only universe, minimum 500 bp, raw
  unnormalised mean c_j.
- S8: length-matched background percentile per element: 2,000 seeded null draws of contiguous stretches of n bases
  from random background windows (elements > 6,144 bp: several windows, lengths summing to n); percentile
  (1 + #null >= S_e)/2,001 and z_len = (S_e - mean_null)/sd_null.
- S9: confound check: Spearman of raw element mean c and of S_e with element GC and soft-masked fraction; same for
  background windows.
- S10: ranks of MEGF10, PITX1 (blueprint epistasis genes) and SMAD5, P4HA2, TGFBI, LMNB1 (M1 composite leaders).
- S11: promoter ranking within the interval; FBN2 promoter rank.
- S12: intergenic profile along the interval (50-kb bins).

## 8. What this design cannot show (stated in advance)
- n = 1 patient per deletion: nothing here establishes that any gene causes the phenotype.
- An Evo 2 likelihood is a prior over DNA sequence learned from many genomes, not a phenotype or dosage model. High
  likelihood can come from conservation, but also from multi-copy sequence the model has seen many times (processed
  pseudogenes, unmasked repeats, small-RNA families) and from generic coding-sequence statistics. The normalisation
  removes GC, repeat-mask and CpG composition effects only.
- Haploinsufficiency is not scored; the score does not say whether one copy is enough.
- Epistasis (FBN2 + neighbours) cannot be tested by a per-element sequence score.
- The hosted endpoint is used for convenience; reproduction must use the open Evo 2 40B weights with the logged bodies.

## 9. Deviation policy
Any change to the above (failed windows, a different alignment from the pilot, fewer than 550 background windows,
any capped or skipped input) is recorded with its magnitude in ev5_results.md under "Deviations".

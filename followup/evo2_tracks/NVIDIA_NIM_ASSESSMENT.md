# NVIDIA BioNeMo endpoints: what they can and cannot add to AMC-SC MechanoGenomics

**Date:** 2026-11-30. **Status:** assessment and proposal. Nothing below has been run as an analysis;
the only calls made were capability probes on public test molecules (ubiquitin 1UBQ, mavacamten,
UniProt reference sequences). No project data and no patient data left the sandbox.

## 1. Verified endpoint status (your key, 2026-11-30)

Measured, not quoted from documentation. Full table: `nvidia_endpoint_status_2026-11-30.csv`.

| Endpoint | Status | Observed |
|---|---|---|
| `colabfold/msa-search` | live | 35.6 s; ubiquitin a3m, 226 merged sequences across Uniref30/envdb/PDB70 |
| `mit/boltz2` | live | 2.6 s monomer; 14.7 s with affinity head; **48.9 s for a 5-chain 2,489-residue complex** |
| `ipd/proteinmpnn` | live | 1.5 s on 1UBQ; returns per-residue probabilities, 0.54 sequence recovery at T=0.1 |
| `arc/evo2-40b` forward | live | **3.6 s per 8,192 bp window**, logits (1, 8192, 512) float64, 1.22 MB |
| `arc/evo2-7b` forward | unreliable | 200 on 15 bp, HTTP 504 after 300 s on 42 bp — use the 40b endpoint |
| `ipd/rfd4-proteina` | live, reachable | validates input (needs a complete mmCIF with `pdbx_PDB_model_num`) |
| `openfold/openfold3` | live, reachable | validates input; redundant with Boltz-2, which also returns affinity |
| `mit/diffdock` | failing | upstream HTTP 500 on 3 attempts with 2 payload variants |
| `deepmind/alphafold2`, `alphafold2-multimer`, `meta/esm2-650m` | retired | HTTP 410 end-of-life |

Practical constraints: the free tier is rate-limited (~40 requests/min, account-wide) rather than
credit-metered, and NVIDIA's trial terms cover testing and evaluation, not production. Three of these
endpoints have already been retired with HTTP 410, so any analysis that enters the manuscript must be
reproducible from the open weights (Evo 2 on Hugging Face, Boltz-2 open source) and must not depend on
a hosted endpoint continuing to exist.

## 2. The decision that matters

These five models are of two kinds, and only one kind changes anything here.

**Protein structure and design** (msa-search, ProteinMPNN, DiffDock, RFD4-Proteina, and the folding
part of Boltz-2) operate on the layer this project has already tested three times and found null:

- M3: the pre-specified 3D clustering of scoliosis-positive vs contracture-only ClinVar alleles was
  **not assessable** — under the HPO disease-level rule no hub had a contracture-only allele class
  (237 scoliosis-positive, 0 contracture-only of 448 variants).
- M12: the MYH3 vertebral-fusion vs distal-arthrogryposis contrast gave T = +0.19 A, permutation
  p = 0.409, on **7 vs 11 residue positions**.
- M11: complex enrichment adjusted OR 0.96, p = 0.83; the participation-coefficient primary was
  p = 0.106.

Those are label and power failures, not score failures. Every human AMC protein monomer is already in
AlphaFold DB. A better structure predictor or a better per-residue score does not create the missing
allele classes and does not turn n = 18 into a test. **Re-running the structure layer with these tools
would produce a fourth null for the same reason as the first three.**

**Sequence-level modelling** (Evo 2) is different in kind. Every result in this project so far is
derived from a curated database — HGNC, STRING, ClinVar, HPO, MGI/IMPC/ZFIN, GTEx, cell atlases. Evo 2
computes its score from DNA. It is the only model in this set that supplies a signal no curator
produced, and it is the only one that can score the parts of the data the project has never been able
to reach.

Two Boltz-2 uses survive this filter, because they are not "fold the AMC proteins": they are the two
places where the paper makes a mechanistic claim that is currently annotation-derived and where the
needed object (a pentamer; a paralog affinity contrast) does not exist in AlphaFold DB at all.

## 3. Recommended work, ranked

### R1 — Evo 2 completes the chr5 deletion (highest value, lowest risk)

**The gap.** Patient 1's deletion holds 280 genes (84 protein-coding) under the primary GRCh37 reading.
M1 scored **65 of 84**: 19 protein-coding genes had no network data and 196 non-coding genes were never
assessed. The published single-gene (FBN2) vs epistatic conclusion therefore rests on 23% of the
interval. The chrX ZC4H2 deletion (DECIPHER #262492) has never been analysed at all.

**The method.** One Evo 2 forward pass per 8 kb window returns the model's log-probability for every
base in the window, so a single pass yields a per-base sensitivity profile — no per-variant looping
needed. The 10.8 Mb interval is ~1,320 windows at 3.6 s each: about 80 minutes of wall-clock inside
the rate limit. Network membership is irrelevant; only sequence is needed.

**What it can prove.** Whether FBN2 is the most sequence-constrained element in the deleted interval,
or whether elements M1 could not score — including non-coding genes and the two breakpoints — rank
above it. It converts "FBN2 ranks 4 of 65 scorable genes" into a statement over 100% of the deletion.

**What it cannot prove.** Causality. n = 1 patient stays n = 1, and a language-model likelihood is a
prior over sequence, not a phenotype model. Requires a pre-registered design, a matched-interval null
and a genome-wide background before any gene is read out.

### R2 — Evo 2 re-opens M9, which failed on link availability rather than on biology

**The gap.** M9's primary test returned adjusted OR 1.42 (0.28-7.15), p = 0.688 because ENCODE-rE2G
linked exactly **1 of 393** AMC genes to an AIS GWAS locus. That is a catalogue-coverage null.

**The method.** Score AIS-associated variants directly: reference vs alternate log-likelihood over a
fixed window, two calls per variant. The project's own 1000G EAS/EUR LD panel supplies
frequency- and LD-matched control variants. Target loci are the four genes in both the Latypova lists
and genome-wide-significant AIS loci: ADGRG6, BNC2, LBX1, CDH13.

**What it can prove.** Whether the common-variant signal at the shared loci looks sequence-functional
relative to matched controls — a direct test of the allelic-series hypothesis (rare coding variants
give AMC, common regulatory variants give AIS) that does not depend on an enhancer catalogue.

**What it cannot prove.** Which gene a variant acts on, or direction of effect. Common variants are
weakly constrained by construction, so power is the live risk — compute it before running, and be
prepared for "not assessable" as the honest outcome.

### R3 — Boltz-2 gives the fetal-to-adult AChR switch a structure

**The gap.** The week-33 CHRNG-to-CHRNE switch, and M5's rule rejecting curarizing agents on CHRNG
loss-of-function, are currently annotation statements (Latypova 2021 and OMIM *100730). AlphaFold DB
has the five subunits as monomers and no pentamer.

**The method.** Verified feasible: the full fetal pentamer (2x CHRNA1 + CHRNB1 + CHRND + CHRNG,
2,489 residues) folded in 48.9 s. Co-fold fetal vs adult (CHRNE) pentamer, then use the affinity head
on acetylcholine and a non-depolarizing blocker (e.g. rocuronium) at the alpha-gamma vs alpha-epsilon
interface.

**What it can prove.** Whether the fetal-specific subunit interface differs structurally and
pharmacologically from the adult one — turning the week-33 window from a curation statement into a
structural prediction with a number attached, which is what the sign filter currently lacks.

**Caveats.** Experimental human adult AChR cryo-EM structures exist, so part of this is a benchmark
rather than a discovery — useful, because it gives a positive control. The quick feasibility run gave
ipTM 0.49 with full-length subunits (the disordered M3-M4 cytoplasmic loop hurts); a production run
needs trimmed ECD+TM constructs, MSA input from msa-search, and more recycling steps.

### R4 — Boltz-2 affinity turns the MYH3 lead into a falsifiable prediction

**The gap.** M4's optimal intervention for MYH3-type hypercontractile buckling is a front-loaded
myosin inhibitor, and M5 could not score the MYH3 target at all (MYH3 has no outgoing signed edge, so
the reversal score is undefined on database graphs). The M5 output is 70 sign-consistent pairs whose
ranking is explicitly unvalidated.

**The method.** The affinity head returns pIC50 per protein-ligand pair in ~15 s. Score the myosin
inhibitor series against embryonic MYH3 and the adult paralogs MYH2, MYH7, MYH8, calibrated against
measured potencies from ChEMBL.

**Feasibility run (not a result).** Mavacamten scored pIC50 6.80 on MYH7 (its actual clinical target)
vs 6.63 on MYH3 — correct direction for the positive control, but a 0.17 log-unit margin is inside
noise, binding probability was ~0.27 for both, and structure confidence was 0.31 because I truncated
at residue 800 with no MSA. This shows the machinery works, nothing more.

**What it can prove.** A ranked, frozen selectivity prediction — which compound is predicted to inhibit
embryonic myosin over the adult paralogs — testable by any lab with an actin-activated ATPase assay.
That fits the validation model already in use here: publish predictions, let others test them.

**What it cannot prove.** Efficacy, safety, or fetal exposure. Known compound-target pairs are likely
represented in the affinity training data, so the **paralog contrast**, not the absolute pIC50, is the
readout, and memorisation has to be bounded with compounds held out of the calibration set.

## 4. What not to do

- **Do not fold the AMC gene set and look for patterns.** AlphaFold DB covers the monomers; the
  structure layer has returned three nulls for want of labels and power, not for want of coordinates.
- **Do not retry M12 with ProteinMPNN.** Per-residue design probabilities would be a fourth score on
  the same 7 vs 11 positions. A better score cannot fix a power problem.
- **Do not use RFD4-Proteina for this paper.** It is live and it works. But its output is a designed
  molecule whose only evaluation is a wet-lab assay, and there is no lab. It would add a figure no
  reviewer can check and on which no result depends. (It is the right tool for a different, design-led
  project.)
- **Do not block on DiffDock.** It is returning upstream 500s, and it predicts geometry, not affinity;
  Boltz-2's affinity head covers the drug question better.
- **msa-search is infrastructure**, an input to R3, not a finding.

## 5. Governance

- Every track follows the project's standing rule: the design artifact is saved before any
  outcome-predictor join.
- Only public reference sequence is sent to the hosted API. No patient-level data, no
  identifiers.
- Hosted-endpoint results are a convenience; anything entering the manuscript must be reproducible from
  open weights, since three endpoints in this same catalogue are already HTTP 410.

---

# Addendum: RFD4-Proteina assessed in detail (2026-11-30)

Requested specifically. I ran the endpoint rather than judging it from the model card.

## What it actually exposes

`POST /v1/biology/ipd/rfd4-proteina/generative`. The `task` field accepts **seven** values, recovered from
the endpoint's own validation error:

`generation`, `motif_scaffolding`, `enzyme_design`, `small_molecule_binder`, `antibody_design`,
`partial_diffusion`, `inverse_folding`

Confirmed running on a public test structure (1UBQ, protein atoms only): `generation` returned a design in
4.0 s and `inverse_folding` in 8.3 s. `partial_diffusion` is live but needs an extra `partial` block
specifying where the trajectory starts. Model reported: `rfd4-proteina` v1.1.0, checkpoint
`rfd4_proteina_flow-ema.ckpt`, bfloat16 on CUDA. Each design returns a sequence, a full mmCIF structure,
diagnostics, and `search_reward` / `oracle` fields — i.e. reward-guided search over the diffusion
trajectory is exposed, not just plain sampling.

Input handling is strict and worth recording: the structure must be a complete mmCIF whose `_atom_site`
loop carries the full column set including `pdbx_PDB_model_num`, `pdbx_PDB_ins_code`, `label_alt_id` and the
`auth_*` columns, and **waters and other non-polymer records must be stripped** or the bond-graph validator
rejects the file (`index_group_molecule_must_be_connected`). A trimmed 4-column backbone CIF is not enough.

One observation worth a caveat if anyone uses the inverse-folding mode: on 1UBQ it returned the native
ubiquitin sequence exactly (76/76), where ProteinMPNN on the same backbone gave 54% recovery at T = 0.1.
That most likely means the request did not mask the input sequence — the task needs an explicit design
specification saying which positions to redesign. Do not read 100% recovery as model quality.

## Assessment for this paper

Five of the seven tasks (`generation`, `motif_scaffolding`, `enzyme_design`, `small_molecule_binder`,
`antibody_design`) produce a **designed molecule**. A designed molecule has exactly one evaluation: an
experiment. There is no wet lab on this project. These five cannot produce a finding here, regardless of how
good the model is — and it is a strong model.

Two tasks are analysis-shaped rather than design-shaped, and deserve a real answer rather than a dismissal:

- **`inverse_folding`** yields a structure-conditioned measure of which residues a fold tolerates.
- **`partial_diffusion`** re-diffuses from a noised native structure, which could be read as a
  conformational-plasticity proxy — superficially attractive for a project themed on mechanotransduction.

Both land on the same wall. The project's structure layer has failed four times, and never once for want of
a score: M3 was **not assessable** (0 contracture-only alleles of 448), M12 gave p = 0.409 on **7 vs 11
residue positions**, M11's complex enrichment gave OR 0.96, p = 0.83 and its participation primary
p = 0.106. Those are missing-label and sample-size failures. An RFD4-Proteina tolerance score would be a
fifth score computed on the same 18 labelled positions. It cannot fix a power problem, and a
generative-model plasticity score has nothing in this project to calibrate it against.

**Verdict: do not use it for this paper's results.** Not because it is weak — because its output is of a kind
this project has no way to evaluate.

## The one thing it is genuinely good for here

Not a result — an enabling resource, and worth naming because the project already maintains a
collaborator-outreach shortlist.

If the Boltz-2 track (R3) shows that the fetal alpha-gamma subunit interface is structurally distinct from
the adult alpha-epsilon interface, then `motif_scaffolding` or `antibody_design` against that interface would
produce a **binder selective for the fetal acetylcholine receptor** — precisely the reagent an outside lab
would need to test the week-33 switch hypothesis experimentally. That converts a hypothesis this project can
only assert into something a collaborator could act on.

It should be offered as exactly that, and never presented as evidence: a designed, untested sequence with a
predicted structure, contributed as a starting point for a lab. Its correct place in the manuscript is a
future-work sentence, not a figure. It also depends on R3 returning a real structural difference first, so it
is not actionable yet.

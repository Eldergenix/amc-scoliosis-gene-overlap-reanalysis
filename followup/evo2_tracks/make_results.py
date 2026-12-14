"""Build evA_results.md and evA_results.csv (long-format: every number quoted in the report) from saved files."""
from __future__ import annotations

import json, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import evalib as E

R = E.ROOT


def build(prereg_marker: str, now_utc: str, deviations: list[str], n_requests: dict) -> None:
    pw = pd.read_csv(R / "raw/design/evA_power_simulation.csv")
    size = pd.read_csv(R / "raw/design/evA_test_size_simulation.csv")
    li = pd.read_csv(R / "raw/design/evA_primary_locus_info.csv")
    s1 = pd.read_csv(R / "raw/design/evA_s1_locus_info.csv")
    bal = pd.read_csv(R / "raw/design/evA_covariate_balance.csv")
    s5 = pd.read_csv(R / "raw/design/evA_s5_cross_study_leads.csv")
    summ = pd.read_csv(R / "results/evA_s2_locus_summary.csv")
    s3 = pd.read_csv(R / "results/evA_s3_re2g_comparison.csv")
    qc = json.load(open(R / "results/evA_qc.json"))
    tab = pd.read_parquet(R / "results/evA_variant_scores.parquet")
    det = json.load(open(R / "results/evA_determinism.json"))
    mde = json.load(open(R / "raw/design/evA_min_detectable.json"))
    dd = np.abs(tab.llr_fwd - tab.llr_fwd_from_perbase)
    lp4q = {"q50": float(dd.quantile(0.5)), "q95": float(dd.quantile(0.95)), "max": float(dd.max())}
    P = pw.set_index(["scenario", "A", "rho"])
    long = []

    def add(section, item, value, note=""):
        long.append({"section": section, "item": item, "value": value, "note": note})

    for _, r in pw.iterrows():
        add("power", f"{r.scenario}|A={r.A}|rho={r.rho}|valid_rule", r.power_conservative, "pre-registered simulation")
        add("power", f"{r.scenario}|A={r.A}|rho={r.rho}|independence_rule", r.power_liberal, "invalid under LD; reference only")
    for _, r in size.iterrows():
        add("test_size", f"rho={r.rho}|valid_rule", r.size_conservative); add("test_size", f"rho={r.rho}|independence_rule", r.size_liberal)
    for _, r in li.iterrows():
        for c in ["gwas_sig_in_window", "panel_matched_sig", "dropped_defective", "lead_p", "n_cases", "n_sig_r2_lt_thr"]:
            add("case_sets", f"{r.gene}|{c}", r[c])
    add("S1", "n_loci_with_amc_gene", len(s1)); add("S1", "n_loci_with_cases", int((s1.n_cases > 0).sum()))
    add("S1", "n_case_variants", int(s1.n_cases.sum()))
    for _, r in bal.iterrows():
        for c in bal.columns[1:]:
            add("balance", f"{r.gene}|{c}", r[c])
    for _, r in summ.iterrows():
        for c in ["n_case", "n_control", "case_median", "control_median", "case_pct_median", "case_pct_mean",
                  "n_case_above_ctrl_q95", "expected_above_q95", "spearman_score_vs_mlog10p"]:
            add("S2", f"{r.gene}|{r.score}|{c}", r[c])
        add("S2", f"{r.gene}|{r.score}|top3_cases", r.top3_cases)
    for _, r in s3.iterrows():
        add("S3", f"{r.score}|in_re2g={r.in_re2g}|n", r.n); add("S3", f"{r.score}|in_re2g={r.in_re2g}|pct_median", r.pct_median)
    for k, v in qc.items():
        add("QC", k, v)
    for k, v in det.items():
        add("QC_determinism", k, v)
    for k, v in mde.items():
        add("power_summary", k, json.dumps(v) if isinstance(v, list) else v)
    for k, v in lp4q.items():
        add("QC", f"llr_ref_vs_alt_pass_discrepancy_{k}", v)
    for k, v in n_requests.items():
        add("requests", k, v)
    for _, r in s5.iterrows():
        add("S5", f"{r.study}|{r.gene}|p_value", r.p_value, str(r.variant_id))
    pd.DataFrame(long).to_csv(R / "evA_results.csv", index=False)

    # ---------------- markdown
    def pc(s, A, rho, col="power_conservative"):
        return f"{P.loc[(s, A, rho), col]:.3f}"

    ca = tab[tab.role == "case"]
    L = []
    L.append("# evA results — Evo 2 scoring of AIS-associated variants at ADGRG6, BNC2, LBX1, CDH13\n")
    L.append(f"Track prefix evA_ · report built {now_utc} (UTC) · pre-registration {prereg_marker} "
             "(design frozen 2026-11-30T17:21:30Z; addendum A1 17:27:37Z, before any control was scored).\n")
    L.append("## Deviations and reductions (declared)\n")
    for i, d in enumerate(deviations, 1):
        L.append(f"{i}. {d}")
    L.append("")
    L.append("## 1. PRIMARY — NOT ASSESSABLE (pre-registered verdict, decided on power before any score existed)\n")
    L.append("Primary: AIS-associated variants (GCST008789, p < 5e-8, EAS r² ≥ 0.8 with the locus lead) at the four "
             "shared loci vs 9 matched non-associated controls each, |Δ mean log-likelihood| over an 8,192-bp window, "
             "locus-weighted mean matched-set percentile, one-sided Irwin–Hall null.\n")
    L.append("| Case-set design | AUROC 0.58 | AUROC 0.66 | AUROC 0.75 | AUROC 0.85 | AUROC 0.95 |\n|---|---|---|---|---|---|")
    L.append("| Actual case sets (m = 38, 28, 1, 29), valid rule, rho = 0 | " + " | ".join(pc("actual_4_loci", a, 0.0) for a in [0.58, 0.66, 0.75, 0.85, 0.95]) + " |")
    L.append("| Actual case sets, valid rule, rho = 0.5 | " + " | ".join(pc("actual_4_loci", a, 0.5) for a in [0.58, 0.66, 0.75, 0.85, 0.95]) + " |")
    L.append("| Oracle: causal variant known at each locus (m = 1 × 4) | " + " | ".join(pc("oracle_4_loci", a, 0.0) for a in [0.58, 0.66, 0.75, 0.85, 0.95]) + " |")
    L.append("")
    L.append(f"Plausible effect for Evo 2 on causal regulatory variants: AUROC 0.58–0.66 (published caQTL/dsQTL "
             f"AUROC; TraitGym complex-trait AUPRC 0.139 ≈ AUROC 0.60, since AUROC 0.60 gives AUPRC "
             f"{mde['auprc_at_auroc_0.60_prev_0.1']} at 10% prevalence under a binormal model). Power at AUROC 0.66 is "
             f"{pc('actual_4_loci', 0.66, 0.0)}–{pc('actual_4_loci', 0.66, 0.5)} with the actual case sets and "
             f"{pc('oracle_4_loci', 0.66, 0.0)} even with perfect fine-mapping; the minimum detectable AUROC at 80% power is {mde['mda_oracle_valid']} "
             f"(oracle, valid rule; {mde['mda_oracle_independence']} under the independence rule) and is not reached up to 0.95 with the actual case sets. "
             "Four independent loci cap any test on "
             "these genes. **The primary statistic was not computed. This is not a null result: the design cannot "
             "detect a plausible effect.**\n")
    L.append("Scope restriction found while designing: only **ADGRG6** is an AMC gene in the project partition; BNC2, LBX1 "
             "and CDH13 are scoliosis-list-only genes. Even a positive result could have bearing on an AMC/AIS allelic "
             "series only through ADGRG6.\n")
    L.append("## 2. Secondary analyses (uncorrected; descriptive; none is a test of the hypothesis)\n")
    L.append(f"**S1 — all AMC genes at suggestive loci: NOT ASSESSABLE, not run.** {len(s1)} suggestive loci of GCST008789 "
             f"lie within 500 kb of an AMC gene; {int((s1.n_cases > 0).sum())} have panel case variants "
             f"({int(s1.n_cases.sum())} variants). Power at AUROC 0.58 / 0.66 = {pc('S1_19_loci', 0.58, 0.0)} / "
             f"{pc('S1_19_loci', 0.66, 0.0)} even if every suggestive locus were real (minimum detectable AUROC {mde['mda_S1_valid']}); "
             f"{mde['requests_needed_S1_k9']:,} Evo 2 requests would be needed at k = 9.\n")
    L.append("**S2 — per-locus breakdown** (case percentile within the locus pool of matched controls; 0.5 = no "
             "difference; no p-values by design):\n")
    L.append("| Locus | Score | cases | controls | median case percentile | mean case percentile | cases above control 95th pct (expected) | Spearman(score, −log10 p) |\n|---|---|---|---|---|---|---|---|")
    lab = {"abs_s": "|s| window Δ (pre-registered)", "abs_llr": "|LLR| at variant (S2b)", "abs_s_local": "|s_local| 100 bp (S2c, post hoc)"}
    for _, r in summ.iterrows():
        sp = "" if pd.isna(r.spearman_score_vs_mlog10p) else f"{r.spearman_score_vs_mlog10p:.2f}"
        L.append(f"| {r.gene} | {lab[r.score]} | {r.n_case} | {r.n_control} | {r.case_pct_median:.2f} | {r.case_pct_mean:.2f} | "
                 f"{r.n_case_above_ctrl_q95} ({r.expected_above_q95:.1f}) | {sp} |")
    L.append("")
    ad = summ[(summ.gene == "ADGRG6") & (summ.score == "abs_s")].iloc[0]
    L.append(f"Reading the table: at ADGRG6, the only AMC gene, the {int(ad.n_case)} cases scored *below* their matched controls "
             f"(median percentile {ad.case_pct_median:.2f}; {int(ad.n_case_above_ctrl_q95)} above the controls' 95th percentile vs "
             f"{ad.expected_above_q95:.1f} expected). BNC2 and CDH13 median case percentiles span "
             f"{summ[summ.gene.isin(['BNC2', 'CDH13'])].case_pct_median.min():.2f}–{summ[summ.gene.isin(['BNC2', 'CDH13'])].case_pct_median.max():.2f} across the three scores. The proxies in a locus are in LD and share sequence "
             "context, so each locus is one correlated observation; none of these numbers is evidence for or against the hypothesis.\n")
    L.append("Highest-scoring case variants per locus (|LLR|, S2b; candidates for follow-up, not causal calls):\n")
    for gene in ["ADGRG6", "BNC2", "LBX1", "CDH13"]:
        r = summ[(summ.gene == gene) & (summ.score == "abs_llr")]
        if len(r):
            L.append(f"- {gene}: {r.top3_cases.iloc[0]}")
    lb = tab[tab.id == "10:102979207:T:C"].iloc[0]
    ctl = tab[tab.role == "control"].abs_llr
    L.append("")
    L.append(f"*LBX1 note (post hoc, descriptive, one variant):* the LBX1 lead rs11190870 (10:102979207 T>C) has |LLR| "
             f"{lb.abs_llr:.2f} nats (+ strand {lb.llr_fwd:.2f}, − strand {lb.llr_rev:.2f}) and a 100-bp local |Δ| of {lb.abs_s_local:.1f} nats, "
             f"above all {int(((tab.role == 'control') & (tab.gene == 'LBX1')).sum())} of its matched controls, and rank "
             f"{int((tab.abs_llr > lb.abs_llr).sum()) + 1} of {len(tab)} scored variants (largest control |LLR| {ctl.max():.2f}; control 95th pct "
             f"{ctl.quantile(0.95):.2f}). The window is repeat-free ({lb.repeat_frac:.3f} masked) and the model gives the reference T a "
             f"probability of about {np.exp(lb.lp_ref_fwd):.3f}, i.e. Evo 2 reads this as a constrained base. Being top of 21 controls has a chance "
             "probability of about 1 in 22 under exchangeability, and this locus was not singled out in advance, so it is an observation, not "
             "evidence. It agrees with published work placing rs11190870 in a conserved enhancer downstream of LBX1 "
             "(doi 10.1093/hmg/ddae011; doi 10.1371/journal.pgen.1005802). There the T allele is the AIS risk allele with higher "
             "reporter activity, which is the allele Evo 2 expects: the Evo 2 preference says nothing about the direction of effect.")
    L.append("")
    L.append("**S3 — comparison with M9 (ENCODE-rE2G).** Evo 2 scored "
             f"{int(qc['n_case_scored'])} of 96 case variants (coverage set only by the panel and the sequence). "
             f"{int(ca.in_re2g.sum())} of {len(ca)} cases lie in an M9 tissue-set rE2G element ("
             + ", ".join(f"{g_} {int(ca[ca.gene == g_].in_re2g.sum())}/{int((ca.gene == g_).sum())}" for g_ in ["ADGRG6", "BNC2", "LBX1", "CDH13"])
             + "). M9's gene-level result linked 1 of 393 AMC genes (ADGRG6). Median case percentile, rE2G-overlapping vs not:\n")
    L.append("| Score | in rE2G element: n, median pct | not in element: n, median pct |\n|---|---|---|")
    for score in ["abs_s", "abs_llr", "abs_s_local"]:
        a = s3[(s3.score == score) & (s3.in_re2g)]; b = s3[(s3.score == score) & (~s3.in_re2g)]
        L.append(f"| {lab[score]} | {int(a.n.iloc[0])}, {a.pct_median.iloc[0]:.2f} | {int(b.n.iloc[0])}, {b.pct_median.iloc[0]:.2f} |")
    L.append("")
    L.append("**S5 — cross-study context at the four EAS leads (lookup):**\n")
    L.append("| Locus | lead | GCST008789 (Japanese) p | GCST90179478 (European) p | GCST006902 (EAS+EUR) p |\n|---|---|---|---|---|")
    for gene in ["ADGRG6", "BNC2", "LBX1", "CDH13"]:
        x = s5[s5.gene == gene].set_index("study")
        f = lambda s: ("not in file" if not bool(x.loc[s, "found"]) else f"{x.loc[s, 'p_value']:.3g}")
        rs = x.loc["GCST006902", "variant_id"] if bool(x.loc["GCST006902", "found"]) else ""
        L.append(f"| {gene} | {x.loc['GCST008789', 'variant_id']} ({rs}) | {f('GCST008789')} | {f('GCST90179478')} | {f('GCST006902')} |")
    L.append("")
    L.append("## 3. Quality control (S4, S4b)\n")
    L.append(f"- Scored: {qc['n_case_scored']} cases + {qc['n_control_scored']} controls; REF mismatches 0; windows with N 0; "
             f"requests: {n_requests['successful']} successful, {n_requests['failed_attempts']} failed attempts (retried).")
    orr = json.load(open(R / "results/evA_offline_rerun.json"))
    L.append(f"- Offline reproducibility: re-running the analysis from the extracted raw archive reproduced all {orr['n_variants']} per-variant "
             f"score rows (max |diff| {orr['max_abs_diff_numeric']}) and the S2 summary table exactly.")
    L.append(f"- Determinism: identical windows re-sent reproduce per-base log-probs to max |diff| "
             f"{det['max_abs_diff_repeat_1']:.2e} and {det['max_abs_diff_repeat_2']:.2e}.")
    L.append(f"- **Numerical non-causality:** the prefix sum (positions before the variant; exactly 0 in exact arithmetic) has "
             f"median |value| {qc['abs_prefix_mean_median']:.3f} nats (95th pct {qc['abs_prefix_mean_q95']:.3f}) against a median "
             f"|suffix sum| of {qc['abs_suffix_mean_median']:.3f}; only {qc['frac_abs_suffix_above_prefix_q95_all']:.3f} of variants "
             f"(cases {qc['frac_abs_suffix_above_prefix_q95_case']:.3f}, controls {qc['frac_abs_suffix_above_prefix_q95_control']:.3f}) "
             f"have a suffix change beyond the 95th percentile of this noise (median |prefix|/|suffix| ratio "
             f"{qc['median_abs_prefix_over_abs_suffix']:.2f}). The whole-window score therefore carries a noise term of about one fifth "
             "of the typical change, and for about four in ten variants the change cannot be told apart from it. The single-position "
             f"LLR differs between the reference and alternate pass by a median {lp4q['q50']:.4f} nats (95th pct {lp4q['q95']:.4f}, "
             f"max {lp4q['max']:.3f}) — the same noise at one position.")
    L.append(f"- Strand concordance (Spearman, + vs − strand): window Δ {qc['strand_spearman_delta']:.2f}; single-position LLR "
             f"{qc['strand_spearman_llr']:.2f}; 100-bp local Δ {qc['strand_spearman_local']:.2f}. Agreement between scores: "
             f"|s| vs |LLR| {qc['spearman_abs_s_vs_abs_llr']:.2f}; |s| vs |s_local| {qc['spearman_abs_s_vs_abs_local']:.2f}.")
    L.append("- Covariate balance (case vs control means): " + "; ".join(
        f"{r.gene} MAF {r.maf_case:.3f}/{r.maf_ctrl:.3f}, LD score {r.l2_case:.1f}/{r.l2_ctrl:.1f}, log10 TSS {r.log10tss_case:.2f}/{r.log10tss_ctrl:.2f}, GC {r.gc_case:.3f}/{r.gc_ctrl:.3f}"
        for _, r in bal.iterrows()) + ".\n")
    L.append("## 4. What this cannot show\n")
    L.append("- **Nothing about the allelic-series hypothesis either way.** The primary is not assessable; the S2 "
             "summaries are descriptive and have no error control.")
    L.append("- Evo 2 gives **no direction of effect** (|Δ| and |LLR| were used; sign is not interpretable as gain or "
             "loss of regulatory function), and it does **not identify the target gene** of a regulatory variant. A "
             "high-scoring variant near BNC2 or ADGRG6 need not act on that gene.")
    L.append("- GWAS lead variants are **tag variants**, not necessarily causal; the cases are the lead plus r² ≥ 0.8 proxies, "
             "and the causal variant may be absent (GCST008789 is filtered to MAF ≥ 0.05; the panel holds SNVs with "
             "MAF ≥ 0.01; indels are not scored). At LBX1 the case set is the lead alone.")
    L.append("- **Ancestry:** GCST008789 is Japanese; LD was taken from the pan-East-Asian 1000G EAS panel (504 samples, "
             "five populations), not a Japanese-only panel. The European study was used only as a lookup; GCST006902 "
             "is trans-ancestry and has no single matching panel.")
    L.append("- Three of the four genes are not AMC genes in the project lists; the scoliosis-list membership of BNC2, "
             "LBX1 and CDH13 may itself come from AIS GWAS (circularity).")
    L.append("- Scores come from the hosted NVIDIA endpoint, which is deterministic but not numerically causal; they have "
             "not been reproduced with the open Evo 2 weights (needs a GPU). Request bodies are logged for that purpose.")
    open(R / "evA_results.md", "w").write("\n".join(L) + "\n")

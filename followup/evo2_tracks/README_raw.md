# evA raw bundle (offline redo)

Built 2026-11-30T22:20:19Z (UTC). Track evA_ (Evo 2 scoring of AIS variants at ADGRG6/BNC2/LBX1/CDH13).

- raw/evo2/<chr_pos_ref_alt>.npz — per variant: float32 per-base log P(x_i | x_<i) (i = 1..8191, log-softmax over the
  512-symbol vocabulary) for ref_fwd, alt_fwd, ref_rev, alt_rev; lp4_ref_fwd / lp4_ref_rev = log-probs of A,C,G,T at the
  variant position from the reference passes; window_sha256 of the + strand reference window (upper case).
  qc_repeat_*.npy — the two determinism re-requests.
- raw/windows/evA_ref_windows_GRCh37.fa — the 307 soft-masked 8,192-bp reference windows (variant at 0-based index 4096);
  alt and reverse-complement sequences are derived exactly as in scripts/score_evo2.py.
- raw/design/ — case sets (primary and S1), locus info, power and test-size simulations, minimum detectable effects,
  matched control queue (evA_scoring_queue.csv), covariate balance, control-pool counts, S3 rE2G overlap, S5 lookups.
- raw/gwas/ — GCST008789 rows for chromosomes 6, 9, 10, 16 (chr, pos, A1, A2, P, OR); publisher md5sum files and the
  download log (all three studies MD5-verified). Full files: GWAS Catalog FTP (URLs in download_log.json).
- raw/ref/ — Ensembl GRCh37 download log and checksum verification (FASTA dna_sm chr 6/9/10/16 and GRCh37.87 GTF are
  NOT bundled, size; all five matched Ensembl's published BSD checksums).
- results/ — per-variant scores (csv/parquet), S2 locus summaries, S3 comparison, QC json, determinism json.
- scripts/ — evalib.py, build_cases.py, match_controls.py, power.py, score_evo2.py, analyze.py, make_results.py,
  fetch_gwas_ranged.py, fetch_ref.py.

Offline recomputation of every score: `python scripts/analyze.py` (reads raw/design/evA_scoring_queue.csv and raw/evo2/).
Every request body sent to the endpoint is in the separate artifact evA_requests.jsonl.

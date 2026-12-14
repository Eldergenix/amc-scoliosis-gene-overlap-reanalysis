"""LX scoring: frozen test-set extraction outputs against Phenopacket Store truth. Usage: python lx_score.py <patient_level_records.csv>"""
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n))/d; h = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n))/d; return p, c-h, c+h
te = pd.read_json('lx_test_outputs.jsonl.txt', orient='records', lines=True, dtype={'pm': str})
t = pd.read_csv(sys.argv[1], usecols=['pmid', 'hgnc_id', 'scoliosis'], dtype=str); t['pm'] = t.pmid.str.replace(r'\D', '', regex=True)
tr = t[t.pm.isin(set(te.pm))].groupby(['pm', 'hgnc_id']).agg(n=('scoliosis', 'size'), k_obs=('scoliosis', lambda s: int((s == 'observed').sum())),
                                                             k_exc=('scoliosis', lambda s: int((s == 'excluded').sum()))).reset_index()
M = te.merge(tr, on=['pm', 'hgnc_id'], how='left'); assert len(M) == 74 and M.n.notna().all()
M['truth_pos'] = M.k_obs >= 1; M['abs_m'] = M.n_scoliosis_absent.fillna(0).astype(int); kk = M.n_scoliosis_present.fillna(0)
rows = []
def conf(call, lab, truth=None):
    tp_ = M.truth_pos if truth is None else truth
    tp = int((tp_ & M[call]).sum()); fn = int((tp_ & ~M[call]).sum()); fp = int((~tp_ & M[call]).sum()); tn = int((~tp_ & ~M[call]).sum())
    se = wilson(tp, tp+fn); sp = wilson(tn, tn+fp)
    rows.append(dict(analysis=lab, tp=tp, fn=fn, fp=fp, tn=tn, sensitivity=se[0], sens_lo=se[1], sens_hi=se[2], specificity=sp[0], spec_lo=sp[1], spec_hi=sp[2]))
conf('call_present_verified', 'PRIMARY: any scoliosis, verified calls vs curated truth (raw)')
conf('call_present_raw', 'S5: any scoliosis, calls without the quote requirement')
adj = M.truth_pos | M.pm.isin(['28331220', '28966590'])   # S1: both raw false positives adjudicated as curation gaps (paper text states scoliosis)
conf('call_present_verified', 'S1: adjudicated truth (2 curation gaps reclassified; analyst, not blind)', adj)
def s2(D, lab):
    k = D.n_scoliosis_present.fillna(0)
    rows.append(dict(analysis=lab, pairs=len(D), n_exact=int((D.n_individuals == D.n).sum()), n_model_more=int((D.n_individuals > D.n).sum()), n_model_fewer=int((D.n_individuals < D.n).sum()),
                     rho_n=spearmanr(D.n_individuals, D.n)[0], k_exact=int((k == D.k_obs).sum()), rho_k=spearmanr(k, D.k_obs)[0], k_mae=float((k - D.k_obs).abs().mean()),
                     sum_n_model=int(D.n_individuals.sum()), sum_n_truth=int(D.n.sum()), sum_k_model=int(k.sum()), sum_k_truth=int(D.k_obs.sum())))
s2(M, 'S2: counts, all test pairs'); s2(M[M.n <= 100], 'S2: counts, without cohorts above 100 individuals')
V = M[M.call_absent_verified]
rows.append(dict(analysis='S3: explicit absences', pairs=len(M), truth_pairs_with_exclusion=int((M.k_exc >= 1).sum()), truth_excluded_individuals=int(M.k_exc.sum()),
                 model_pairs_verified_absent=len(V), model_pairs_unverified_absent=int((M.call_absent_raw & ~M.call_absent_verified).sum()),
                 both=int(((M.k_exc >= 1) & M.call_absent_verified).sum()), model_only=int(((M.k_exc == 0) & M.call_absent_verified).sum()), truth_only=int(((M.k_exc >= 1) & ~M.call_absent_verified).sum()),
                 curated_exclusions_recovered=int(sum(min(a, b) for a, b in zip(V.abs_m, V.k_exc))), model_absent_individuals_verified=int(V.abs_m.sum())))
rows.append(dict(analysis='S4: quotes and coverage', pairs=len(M), quotes=int(M.n_quotes.sum()), quotes_verified=int(M.n_quotes_verified.sum()),
                 flagged_supplement_or_image_only=int(M.patient_data_only_in_supplement_or_image.sum())))
R = pd.DataFrame(rows); R.to_csv('lx_results.csv', index=False)
cols = ['pm', 'symbol', 'hgnc_id', 'n', 'k_obs', 'k_exc', 'n_individuals', 'n_scoliosis_present', 'n_scoliosis_absent', 'n_not_stated', 'any_scoliosis_present', 'call_present_verified',
        'call_absent_verified', 'present_quotes_verified', 'absent_quotes_verified', 'curve_details', 'age_at_recognition', 'spinal_surgery', 'patient_data_only_in_supplement_or_image', 'notes']
M[cols].rename(columns={'pm': 'pmid', 'n': 'curated_n', 'k_obs': 'curated_scoliosis_observed', 'k_exc': 'curated_scoliosis_excluded'}).to_csv('lx_test_scored.csv', index=False)
print(R.iloc[:3][['analysis', 'tp', 'fn', 'fp', 'tn', 'sensitivity', 'sens_lo', 'specificity', 'spec_lo']].round(3).to_string())
print(json.dumps({k: v for k, v in rows[5].items()}, default=int)); print(json.dumps(rows[6], default=int)); print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in rows[3].items()}, default=int))

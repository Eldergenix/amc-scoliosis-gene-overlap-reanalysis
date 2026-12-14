"""LX2 scoring: frozen fresh-run outputs (machine-extracted) against sealed Phenopacket Store truth.
Usage: python lx2_score.py            (writes lx2_fresh_scored.csv, lx2_results.csv, lx2_adjudication_todo.csv)
Adjudication classes, when lx2_adjudication.csv exists, are added as secondary rows; they never replace raw results."""
import os, re, json, hashlib, numpy as np, pandas as pd
from scipy.stats import spearmanr
from lx2_extract import norm

SEED = 20261201
SENS_MIN, SPEC_MIN, MIN_CLASS = 0.75, 0.85, 20          # primary thresholds (fixed in the design)
K1_SENS_MIN, K1_SPEC_MIN = 0.85, 0.85
SPINE_WORDS = ('scolio', 'spine', 'spinal', 'curvature', 'vertebral column')


def wilson(k, n, z=1.959964):
    if n == 0: return (float('nan'),) * 3
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def confusion(call, truth):
    call = np.asarray(call, bool); truth = np.asarray(truth, bool)
    return dict(tp=int((call & truth).sum()), fn=int((~call & truth).sum()), fp=int((call & ~truth).sum()), tn=int((~call & ~truth).sum()))


def verdict(c, sens_min=SENS_MIN, spec_min=SPEC_MIN, min_class=MIN_CLASS):
    npos, nneg = c['tp'] + c['fn'], c['tn'] + c['fp']
    if npos < min_class or nneg < min_class: return 'not assessable'
    se, sp = c['tp'] / npos, c['tn'] / nneg
    return 'supported' if (se >= sens_min and sp >= spec_min) else 'not supported'


def conf_row(label, call, truth, w=None, **kw):
    c = confusion(call, truth); se = wilson(c['tp'], c['tp'] + c['fn']); sp = wilson(c['tn'], c['tn'] + c['fp'])
    r = dict(analysis=label, **c, sensitivity=se[0], sens_lo=se[1], sens_hi=se[2], specificity=sp[0], spec_lo=sp[1], spec_hi=sp[2], **kw)
    if w is not None:   # pool-weighted point estimates
        call = np.asarray(call, bool); truth = np.asarray(truth, bool); w = np.asarray(w, float)
        r['sensitivity_weighted'] = float((w * (call & truth)).sum() / (w * truth).sum()) if (w * truth).sum() else float('nan')
        r['specificity_weighted'] = float((w * (~call & ~truth)).sum() / (w * ~truth).sum()) if (w * ~truth).sum() else float('nan')
    return r


def has_spine_word(quotes):
    return any(any(k in norm(q) for k in SPINE_WORDS) for q in (quotes or []))


def count_row(label, D):
    r = dict(analysis=label, pairs=len(D))
    for name, m, t in [('n', 'n_individuals', 'n_curated'), ('present', 'n_present_verified', 'k_obs'), ('absent', 'absent_atlas_verified', 'k_exc')]:
        x = D[m].fillna(0).astype(float); y = D[t].astype(float)
        r[f'{name}_exact'] = int((x == y).sum()); r[f'{name}_model_more'] = int((x > y).sum()); r[f'{name}_model_fewer'] = int((x < y).sum())
        r[f'{name}_rho'] = float(spearmanr(x, y)[0]) if len(D) > 2 and x.nunique() > 1 and y.nunique() > 1 else float('nan')
        r[f'{name}_mae'] = float((x - y).abs().mean()); r[f'{name}_sum_model'] = int(x.sum()); r[f'{name}_sum_truth'] = int(y.sum())
    return r


def load(out_path='lx2_fresh_outputs.jsonl.txt', truth_path='sealed/lx2_fresh_truth_SEALED.csv'):
    O = pd.read_json(out_path, orient='records', lines=True, dtype={'pm': str})
    T = pd.read_csv(truth_path, dtype={'pm': str})
    M = O.merge(T[['pm', 'hgnc_id', 'stratum', 'n_curated', 'k_obs', 'k_exc', 'k_not_recorded']], on=['pm', 'hgnc_id'], how='left', validate='one_to_one')
    assert len(M) == len(O) and M.n_curated.notna().all()
    for c in ['call_present_verified', 'call_present_raw', 'call_absent_verified', 'call_absent_raw', 'call_absent_with_general_verified']:
        M[c] = M[c].fillna(False).astype(bool)          # failed calls = extraction-negative
    for c in ['abs_explicit_verified', 'abs_frequency_verified', 'abs_general_verified', 'abs_explicit_raw', 'abs_frequency_raw', 'abs_general_raw',
              'absent_atlas_verified', 'n_present_verified']:
        M[c] = M[c].fillna(0).astype(int)
    M['truth_abs'] = M.k_exc >= 1; M['truth_pres'] = M.k_obs >= 1
    M['explicit_strict'] = [e if (e >= 1 and has_spine_word(q)) else 0 for e, q in zip(M.abs_explicit_verified, M.absent_explicit_quotes_verified)]
    M['call_absent_strict'] = (M.explicit_strict + M.abs_frequency_verified) >= 1
    return M


def score(M, pool_counts, k9=None, adj=None):
    rows = []
    n_samp = M.stratum.value_counts(); w = M.stratum.map(lambda s: pool_counts[s] / n_samp[s]).values
    p = conf_row('PRIMARY: any scoliosis absent (explicit + from-frequency, verified) vs curated k_exc>=1', M.call_absent_verified, M.truth_abs, w=w)
    p['verdict'] = verdict(confusion(M.call_absent_verified, M.truth_abs)); rows.append(p)
    k1 = conf_row('K1: any scoliosis present (verified) vs curated k_obs>=1', M.call_present_verified, M.truth_pres, w=w)
    c1 = confusion(M.call_present_verified, M.truth_pres)
    k1['verdict'] = verdict(c1, K1_SENS_MIN, K1_SPEC_MIN, 10); rows.append(k1)
    V = M[M.call_absent_verified]
    rows.append(dict(analysis='K2: individual-level recovery of curated exclusions', pairs=len(M), truth_pairs_with_exclusion=int(M.truth_abs.sum()),
                     truth_excluded_individuals=int(M.k_exc.sum()), curated_exclusions_recovered=int(np.minimum(M.absent_atlas_verified, M.k_exc).sum()),
                     recovered_explicit_only=int(np.minimum(M.abs_explicit_verified, M.k_exc).sum()), recovered_frequency_only=int(np.minimum(M.abs_frequency_verified, M.k_exc).sum()),
                     model_absent_individuals_verified=int(M.absent_atlas_verified.sum()), model_absent_explicit=int(M.abs_explicit_verified.sum()),
                     model_absent_frequency=int(M.abs_frequency_verified.sum()), model_pairs_verified_absent=len(V)))
    rows.append(count_row('K3: counts, all fresh pairs', M)); rows.append(count_row('K3: counts, pairs with <=100 curated individuals', M[M.n_curated <= 100]))
    q = {}
    for f in ['present_quotes', 'absent_explicit_quotes', 'frequency_quotes', 'general_negative_quotes']:
        q[f + '_n'] = int(M[f].map(len).sum()); q[f + '_verified'] = int(M[f + '_verified'].map(len).sum())
    eq = [x for l in M.absent_explicit_quotes_verified for x in l]
    rows.append(dict(analysis='K5: quotes and general-negative field', pairs=len(M), quotes=int(M.n_quotes.sum()), quotes_verified=int(M.n_quotes_verified.sum()), **q,
                     general_pairs_raw=int((M.abs_general_raw >= 1).sum()), general_pairs_verified=int((M.abs_general_verified >= 1).sum()),
                     general_individuals_verified=int(M.abs_general_verified.sum()), explicit_quotes_verified=len(eq),
                     explicit_quotes_with_spine_word=int(sum(has_spine_word([x]) for x in eq)),
                     explicit_pairs_verified=int((M.abs_explicit_verified >= 1).sum()), explicit_pairs_with_spine_word_quote=int((M.explicit_strict >= 1).sum()),
                     frequency_pairs_verified=int((M.abs_frequency_verified >= 1).sum()),
                     flagged_supplement_or_image_only=int(M.patient_data_only_in_supplement_or_image.fillna(False).sum()),
                     categories_sum_ok=int(M.categories_sum_ok.fillna(False).sum()), failed_calls=int(M.get('failed', pd.Series(False, index=M.index)).fillna(False).sum())))
    rows.append(conf_row('K6: absent with general negatives counted (sensitivity analysis)', M.call_absent_with_general_verified, M.truth_abs))
    for s, lab in [('S1_observed', 'S1'), ('S2_excluded_only', 'S2'), ('S3_neither', 'S3')]:
        D = M[M.stratum == s]
        rows.append(conf_row(f'K7: primary within stratum {lab} (n={len(D)})', D.call_absent_verified, D.truth_abs, stratum=s, pool_pairs=int(pool_counts[s])))
    rows.append(conf_row('K8: primary without quote requirement', M.call_absent_raw, M.truth_abs))
    rows.append(conf_row('K8: K1 without quote requirement', M.call_present_raw, M.truth_pres))
    rows.append(conf_row('K10: primary, explicit count kept only with a scoliosis/spine word in a verified quote', M.call_absent_strict, M.truth_abs))
    if adj is not None:
        rows.extend(adj_rows(M, adj))
    if k9 is not None:
        rows.extend(k9_rows(M, k9))
    rows.extend(flag_rows(M))
    led = 'lx2_token_ledger.jsonl'
    if os.path.exists(led):
        L = pd.read_json(led, lines=True); F = L[L.tag == 'fresh_frozen_run']
        rows.append(dict(analysis='COST: tokens', fresh_calls=len(F), fresh_in_total=int(F.in_tok.sum()), fresh_out_total=int(F.out_tok.sum()),
                         fresh_in_mean=float(F.in_tok.mean()), fresh_in_median=float(F.in_tok.median()), fresh_in_max=int(F.in_tok.max()), fresh_out_mean=float(F.out_tok.mean()),
                         dev_tokens=int(L[L.tag.str.startswith('dev')][['in_tok', 'out_tok']].sum().sum()),
                         k9_tokens=int(L[L.tag == 'k9_supplement_rerun'][['in_tok', 'out_tok']].sum().sum()), session_total=int(L[['in_tok', 'out_tok']].sum().sum()),
                         candidate_papers=1462, open_access_with_pmcid=556, open_access_share=556 / 1462))
    return pd.DataFrame(rows)


def adj_rows(M, A):
    """A: pm, hgnc_id, test ('primary'|'K1'), adjudication ('extraction error'|'curation gap or curator inference'|'ambiguous')."""
    rows = []
    for test, call, truth in [('primary', 'call_absent_verified', 'truth_abs'), ('K1', 'call_present_verified', 'truth_pres')]:
        a = A[A.test == test]
        d = M[M[call] != M[truth]]; ks = set(zip(a.pm, a.hgnc_id))
        cnt = a.adjudication.value_counts().to_dict()
        r = dict(analysis=f'K4: adjudication of {test} disagreements (analyst, not blind)', disagreements=len(d), read=len(a),
                 extraction_error=cnt.get('extraction error', 0), curation_gap_or_inference=cnt.get('curation gap or curator inference', 0), ambiguous=cnt.get('ambiguous', 0),
                 not_in_supplied_text_POST_HOC_CLASS=cnt.get('not in supplied text (supplement or image)', 0))
        rows.append(r)
        if test == 'K1' and len(a) == len(d):   # all read: adjudicated truth = flip curation gaps
            flip = set(zip(a[a.adjudication == 'curation gap or curator inference'].pm, a[a.adjudication == 'curation gap or curator inference'].hgnc_id))
            t2 = [(not t) if (pm, hg) in flip else t for pm, hg, t in zip(M.pm, M.hgnc_id, M[truth])]
            rows.append(conf_row('K4: K1 against adjudicated truth (curation gaps reclassified; analyst, not blind)', M[call], t2))
    return rows


def k9_rows(M, K):
    """K: frozen re-run outputs with supplements appended (pm, hgnc_id + output fields)."""
    B = M.set_index(['pm', 'hgnc_id']); rows = []
    ch = dict(pairs_rerun=len(K), present_call_changed=0, absent_call_changed=0, absent_count_changed=0, present_count_changed=0,
              absent_call_new_agree=0, absent_call_new_disagree=0, present_call_new_agree=0, present_call_new_disagree=0)
    for r in K.itertuples():
        b = B.loc[(r.pm, r.hgnc_id)]
        if bool(r.call_present_verified) != bool(b.call_present_verified):
            ch['present_call_changed'] += 1; ch['present_call_new_agree' if bool(r.call_present_verified) == bool(b.truth_pres) else 'present_call_new_disagree'] += 1
        if bool(r.call_absent_verified) != bool(b.call_absent_verified):
            ch['absent_call_changed'] += 1; ch['absent_call_new_agree' if bool(r.call_absent_verified) == bool(b.truth_abs) else 'absent_call_new_disagree'] += 1
        ch['absent_count_changed'] += int(int(r.absent_atlas_verified) != int(b.absent_atlas_verified))
        ch['present_count_changed'] += int(int(r.n_present_verified) != int(b.n_present_verified))
    rows.append(dict(analysis='K9: supplementary tables appended, frozen extraction re-run (exploratory)', **ch))
    # POST HOC: primary and K1 over all 70 pairs with the re-run outputs substituted for the re-run pairs
    sub = K.set_index(['pm', 'hgnc_id'])
    ca = [bool(sub.loc[k, 'call_absent_verified']) if k in sub.index else bool(v) for k, v in zip(zip(M.pm, M.hgnc_id), M.call_absent_verified)]
    cp = [bool(sub.loc[k, 'call_present_verified']) if k in sub.index else bool(v) for k, v in zip(zip(M.pm, M.hgnc_id), M.call_present_verified)]
    rows.append(conf_row('POST HOC: primary with K9 supplement re-run outputs substituted (exploratory)', ca, M.truth_abs))
    rows.append(conf_row('POST HOC: K1 with K9 supplement re-run outputs substituted (exploratory)', cp, M.truth_pres))
    return rows


def flag_rows(M):
    """POST HOC: restrict to pairs the frozen extraction did NOT flag as having patient data only in supplements/images
    (an extraction-side field, applied to all pairs, not chosen from disagreements)."""
    f = M.patient_data_only_in_supplement_or_image.fillna(False).astype(bool); D = M[~f]
    return [conf_row(f'POST HOC: primary, pairs not flagged supplement/image-only (n={len(D)})', D.call_absent_verified, D.truth_abs),
            conf_row(f'POST HOC: K1, pairs not flagged supplement/image-only (n={len(D)})', D.call_present_verified, D.truth_pres),
            conf_row(f'POST HOC: primary, pairs flagged supplement/image-only (n={int(f.sum())})', M[f].call_absent_verified, M[f].truth_abs),
            conf_row(f'POST HOC: K1, pairs flagged supplement/image-only (n={int(f.sum())})', M[f].call_present_verified, M[f].truth_pres)]


def adjudication_todo(M):
    d1 = M[M.call_present_verified != M.truth_pres].assign(test='K1')
    d0 = M[M.call_absent_verified != M.truth_abs]
    rng = np.random.default_rng(SEED); d0 = d0.sort_values(['pm']).reset_index(drop=True)
    d0s = d0.iloc[np.sort(rng.choice(len(d0), min(20, len(d0)), replace=False))] if len(d0) else d0
    return pd.concat([d1, d0s.assign(test='primary')])[['test', 'pair_id', 'pm', 'hgnc_id', 'symbol']], len(d0)


SCORED_COLS = ['pair_id', 'pm', 'pmcid', 'symbol', 'hgnc_id', 'stratum', 'n_curated', 'k_obs', 'k_exc', 'k_not_recorded', 'n_individuals', 'n_scoliosis_present',
               'n_present_verified', 'abs_explicit_verified', 'abs_frequency_verified', 'abs_general_verified', 'absent_atlas_verified', 'explicit_strict', 'n_not_stated',
               'any_scoliosis_present', 'call_present_verified', 'call_absent_verified', 'call_absent_with_general_verified', 'call_absent_strict',
               'present_quotes_verified', 'absent_explicit_quotes_verified', 'frequency_quotes_verified', 'general_negative_quotes_verified',
               'curve_details', 'age_at_recognition', 'spinal_surgery', 'patient_data_only_in_supplement_or_image', 'categories_sum_ok', 'notes', 'in_tok', 'out_tok']


def main():
    M = load()
    pc = pd.read_csv('sealed/lx2_pool_strata_counts.csv', index_col=0).iloc[:, 0].to_dict()
    S = pd.read_csv('lx2_fresh_sample.csv', dtype={'pm': str})[['pm', 'pmcid']]; M = M.merge(S, on='pm', how='left')
    adj = pd.read_csv('lx2_adjudication.csv', dtype={'pm': str}) if os.path.exists('lx2_adjudication.csv') else None
    k9 = pd.read_json('lx2_k9_outputs.jsonl.txt', orient='records', lines=True, dtype={'pm': str}) if os.path.exists('lx2_k9_outputs.jsonl.txt') else None
    R = score(M, pc, k9=k9, adj=adj); R.to_csv('lx2_results.csv', index=False)
    out = M[SCORED_COLS].rename(columns={'pm': 'pmid', 'n_curated': 'curated_n', 'k_obs': 'curated_scoliosis_observed', 'k_exc': 'curated_scoliosis_excluded',
                                         'k_not_recorded': 'curated_scoliosis_not_recorded'})
    for c in [c for c in out.columns if c.endswith('_verified') and out[c].dtype == object]: out[c] = out[c].map(lambda l: json.dumps(l, ensure_ascii=False))
    out.sort_values('pair_id').to_csv('lx2_fresh_scored.csv', index=False)
    todo, n_d0 = adjudication_todo(M); todo.to_csv('lx2_adjudication_todo.csv', index=False)
    show = ['analysis', 'tp', 'fn', 'fp', 'tn', 'sensitivity', 'sens_lo', 'sens_hi', 'specificity', 'spec_lo', 'spec_hi', 'verdict']
    print(R[R.analysis.str.startswith(('PRIMARY', 'K1', 'K6', 'K7', 'K8', 'K10'))][[c for c in show if c in R.columns]].round(3).to_string())
    print('primary disagreements', n_d0, '| adjudication list', len(todo))


if __name__ == '__main__':
    main()

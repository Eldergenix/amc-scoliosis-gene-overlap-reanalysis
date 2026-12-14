"""LX2 invariants. Run from lx2/work: python -m pytest -q test_lx2.py
Synthetic fixtures below are labelled SYNTHETIC; they test code logic only and are not data."""
import os, sys, json, hashlib, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lx_kit'))
import numpy as np, pandas as pd, pytest
import lx2_truth as T, lx2_extract as E, lx2_score as S, lx_extract as E1

K = '../lx_kit/'
ZIP = K + 'phenopacket_store/all_phenopackets.zip'
sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()


@pytest.fixture(scope='module')
def terms():
    return T.hpo_descendants(K + 'phenopacket_store/hp.obo', T.SCOLIOSIS_ROOT)


def test_input_hashes():
    assert sha(ZIP) == 'd0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a'
    assert sha(K + 'phenopacket_store/hp.obo') == '93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22'


def test_scoliosis_term_set(terms):
    assert len(terms) == 11 and 'HP:0002650' in terms and 'HP:0002751' in terms   # kyphoscoliosis is a descendant
    assert 'HP:0002808' not in terms                                                 # kyphosis is not


def test_status_rules_synthetic(terms):
    # SYNTHETIC packets
    mk = lambda feats: {'phenotypicFeatures': [{'type': {'id': i}, **({'excluded': True} if ex else {})} for i, ex in feats]}
    assert T.scoliosis_status(mk([('HP:0002650', True), ('HP:0002751', False)]), terms) == 'observed'
    assert T.scoliosis_status(mk([('HP:0002650', True)]), terms) == 'excluded'
    assert T.scoliosis_status(mk([('HP:0002808', False)]), terms) == 'not_recorded'
    assert T.scoliosis_status({}, terms) == 'not_recorded'


def test_handling_check_reproduces_1807(terms):
    P = pd.read_csv(K + 'patient_level_records.csv', usecols=['phenopacket_id', 'pmid', 'hgnc_id', 'scoliosis'], dtype=str)
    ids = dict(zip(P.phenopacket_id, zip(P.pmid, P.hgnc_id, P.scoliosis))); got = {}
    for n, pp in T.iter_packets(ZIP):
        if pp.get('id') in ids:
            got[pp['id']] = ((T._pmids(pp) or [None])[0], T._genes(pp)[0][0], T.scoliosis_status(pp, terms))
    assert len(got) == 1807 and all(got[i] == ids[i] for i in ids)
    vc = P.scoliosis.value_counts().to_dict(); assert vc == {'not_recorded': 1081, 'excluded': 518, 'observed': 208}


def test_wilson():
    p, lo, hi = S.wilson(13, 13); assert p == 1 and abs(lo - 0.7719) < 1e-3 and hi == 1
    for k, n in [(0, 5), (3, 7), (20, 20), (1, 70)]:
        p, lo, hi = S.wilson(k, n); assert 0 <= lo <= p <= hi <= 1
    assert all(np.isnan(S.wilson(0, 0)))


def test_verdict_thresholds():
    assert S.verdict(dict(tp=15, fn=5, tn=17, fp=3)) == 'supported'          # 0.75 and 0.85 exactly
    assert S.verdict(dict(tp=14, fn=6, tn=30, fp=0)) == 'not supported'
    assert S.verdict(dict(tp=19, fn=0, tn=40, fp=0)) == 'not assessable'
    assert S.verdict(dict(tp=30, fn=0, tn=19, fp=0)) == 'not assessable'
    c = S.confusion([1, 0, 1, 0], [1, 1, 0, 0]); assert c == dict(tp=1, fn=1, fp=1, tn=1)


def test_quote_check_same_as_v1():
    txt = 'The patient had  mild thoracic Scoliosis (Cobb 20\u00b0); no kyphosis \u2013 none.'
    for q in ['mild thoracic scoliosis', 'Scoliosis (Cobb 20', 'no kyphosis - none', 'scoliosis', 'abc', 'severe scoliosis']:
        assert E.norm(q) == E1.norm(q) and E.quote_found(q, E.norm(txt)) == E1.quote_found(q, E1.norm(txt))
    assert not E.quote_found('abc', E.norm(txt))


def test_postprocess_rules_synthetic():
    # SYNTHETIC model output
    text = 'Scoliosis was absent in patient 2. Scoliosis | 3/10. No skeletal abnormalities were seen.'
    out = dict(n_individuals=12, n_scoliosis_present=3, n_absent_explicit=1, n_absent_from_frequency=7, n_absent_general_negative=1, n_not_stated=0,
               any_scoliosis_present='yes', present_quotes=['not in the text at all'], absent_explicit_quotes=['Scoliosis was absent in patient 2'],
               frequency_quotes=['Scoliosis | 3/10'], general_negative_quotes=['No skeletal abnormalities were seen'])
    o = E.postprocess(out, text)
    assert o['call_present_raw'] and not o['call_present_verified'] and o['n_present_verified'] == 0
    assert o['absent_atlas_verified'] == 8 and o['abs_general_verified'] == 1 and o['call_absent_verified']
    assert o['categories_sum_ok']
    out2 = dict(out, absent_explicit_quotes=['invented quote text'], frequency_quotes=[], n_absent_from_frequency=0)
    o2 = E.postprocess(out2, text)
    assert o2['absent_atlas_verified'] == 0 and not o2['call_absent_verified'] and o2['call_absent_with_general_verified']


def test_spine_word_filter():
    assert S.has_spine_word(['Scoliosis | - | +']) and S.has_spine_word(['normal spine']) and not S.has_spine_word(['skeletal system | - | -'])


def test_sample_file_has_no_truth_and_is_fresh():
    F = pd.read_csv('lx2_fresh_sample.csv', dtype=str)
    assert not ({'stratum', 'k_obs', 'k_exc', 'n_curated', 'k_not_recorded', 'scoliosis'} & set(F.columns))
    assert len(F) == 70 and F.pm.is_unique
    v1 = set(pd.read_csv(K + 'lx_epmc_lookup.csv', dtype=str).pmid); amc79 = set(pd.read_csv(K + 'patient_level_records.csv', usecols=['hgnc_id'], dtype=str).hgnc_id)
    assert not (set(F.pm) & v1) and not (set(F.hgnc_id) & amc79)
    L = pd.read_csv('lx2_epmc_lookup_pool.csv', dtype=str).set_index('pmid')
    assert (L.loc[F.pm, 'isOpenAccess'] == 'Y').all() and (L.loc[F.pm, 'pmcid'].values == F.pmcid.values).all()
    for r in F.itertuples():
        assert hashlib.sha256(open(f'texts_fresh/{r.pm}.txt').read().encode()).hexdigest() == r.text_sha256


def test_sealed_truth_matches_sample_and_strata():
    F = pd.read_csv('lx2_fresh_sample.csv', dtype=str); Tt = pd.read_csv('sealed/lx2_fresh_truth_SEALED.csv', dtype=str)
    assert set(zip(F.pm, F.hgnc_id)) == set(zip(Tt.pm, Tt.hgnc_id))
    assert Tt.stratum.value_counts().to_dict() == {'S1_observed': 30, 'S3_neither': 30, 'S2_excluded_only': 10}
    pc = pd.read_csv('sealed/lx2_pool_strata_counts.csv', index_col=0).iloc[:, 0].to_dict()
    assert pc == {'S1_observed': 80, 'S2_excluded_only': 10, 'S3_neither': 466}
    Tt[['k_obs', 'k_exc', 'k_not_recorded', 'n_curated']] = Tt[['k_obs', 'k_exc', 'k_not_recorded', 'n_curated']].astype(int)
    assert ((Tt.k_obs + Tt.k_exc + Tt.k_not_recorded) == Tt.n_curated).all()
    s1 = Tt.stratum == 'S1_observed'; s2 = Tt.stratum == 'S2_excluded_only'
    assert (Tt[s1].k_obs >= 1).all() and ((Tt[s2].k_obs == 0) & (Tt[s2].k_exc >= 1)).all() and ((Tt[~s1 & ~s2].k_obs + Tt[~s1 & ~s2].k_exc) == 0).all()
    I = pd.read_csv('sealed/lx2_fresh_truth_individuals_SEALED.csv', dtype=str)
    g = I.groupby(['pm', 'hgnc_id']).size(); assert all(g[(a, b)] == n for a, b, n in zip(Tt.pm, Tt.hgnc_id, Tt.n_curated))


def test_frozen_code_and_outputs():
    fz = open('LX2_frozen_config.md').read()
    assert sha('lx2_extract.py') in fz and E.config_sha256() in fz
    assert sha('lx2_fresh_outputs.jsonl.txt') == '4a4abb1928a876d653de10bc349ac35ff325f6b7218d3c3933fc773a72f1abfa'
    O = pd.read_json('lx2_fresh_outputs.jsonl.txt', lines=True, dtype={'pm': str})
    assert len(O) == 70 and (O.prompt_version == 'v2a').all() and O.get('failed', pd.Series(dtype=bool)).isna().all() and (O.model == 'claude-sonnet-5').all()


def test_scored_table_reproduces_primary():
    D = pd.read_csv('lx2_fresh_scored.csv', dtype={'pmid': str}); R = pd.read_csv('lx2_results.csv')
    c = S.confusion(D.call_absent_verified, D.curated_scoliosis_excluded >= 1); p = R[R.analysis.str.startswith('PRIMARY')].iloc[0]
    assert (c['tp'], c['fn'], c['fp'], c['tn']) == (p.tp, p.fn, p.fp, p.tn) and len(D) == 70
    c1 = S.confusion(D.call_present_verified, D.curated_scoliosis_observed >= 1); k1 = R[R.analysis.str.startswith('K1')].iloc[0]
    assert (c1['tp'], c1['fn'], c1['fp'], c1['tn']) == (k1.tp, k1.fn, k1.fp, k1.tn)
    assert ((D.abs_explicit_verified + D.abs_frequency_verified) == D.absent_atlas_verified).all()
    assert (D.call_absent_verified == (D.absent_atlas_verified >= 1)).all()

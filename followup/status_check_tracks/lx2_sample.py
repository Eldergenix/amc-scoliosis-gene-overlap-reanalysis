"""LX2 fresh sample (run once, after LX2_preregistration.md was saved).
Computes curated truth for the candidate pool INSIDE this script, stratifies with seed 20261201, fetches Europe PMC full text
(lx_fulltext.py unchanged) with the pre-set replacement rule, writes
  lx2_fresh_sample.csv           (NO truth columns, rows sorted by PMID)
  sealed/lx2_fresh_truth_SEALED.csv, sealed/lx2_fresh_truth_individuals_SEALED.csv, sealed/lx2_sampling_log_SEALED.csv
and prints only pool sizes, stratum sizes, sample counts, fetch counts and text length totals."""
import os, sys, hashlib, numpy as np, pandas as pd
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, '.'); sys.path.insert(0, '../lx_kit')
import lx2_truth as T, lx_fulltext as F
SEED = 20261201; PER_STRATUM = 30
STRATA = ['S1_observed', 'S2_excluded_only', 'S3_neither']
K = '../lx_kit/'; ZIP = K + 'phenopacket_store/all_phenopackets.zip'


def main():
    terms = T.hpo_descendants(K + 'phenopacket_store/hp.obo', T.SCOLIOSIS_ROOT); assert len(terms) == 11
    R = pd.DataFrame(T.records(ZIP)); R = R[R.hgnc_id.notna()].copy(); R['pm'] = R.pmid.str.replace('PMID:', '', regex=False)
    P = pd.read_csv(K + 'patient_level_records.csv', usecols=['phenopacket_id', 'pmid', 'hgnc_id'], dtype=str)
    amc79 = set(P.hgnc_id); v1_pm = set(pd.read_csv(K + 'lx_epmc_lookup.csv', dtype=str).pmid)
    pool = R[~R.hgnc_id.isin(amc79) & ~R.pm.isin(v1_pm)]
    L = pd.read_csv('lx2_epmc_lookup_pool.csv', dtype=str)
    oa = L[(L.isOpenAccess == 'Y') & L.pmcid.notna()].set_index('pmid')
    print('pool: packets', len(pool), 'papers', pool.pm.nunique(), 'pairs', pool.groupby(['pm', 'hgnc_id']).ngroups, '| open access with PMCID:', len(oa))
    # one pair per paper; gene chosen with the fixed seed (independent of any phenotype)
    rg = np.random.default_rng(SEED); chosen = []
    for pm in sorted(set(pool.pm) & set(oa.index), key=int):
        g = sorted(pool[pool.pm == pm].hgnc_id.unique(), key=lambda h: int(h.split(':')[1]))
        j = int(rg.integers(len(g))) if len(g) > 1 else 0
        chosen.append(dict(pm=pm, hgnc_id=g[j], n_genes_in_paper=len(g)))
    C = pd.DataFrame(chosen); C['pmcid'] = C.pm.map(oa.pmcid)
    C['symbol'] = [pool[(pool.pm == a) & (pool.hgnc_id == b)].symbol.iloc[0] for a, b in zip(C.pm, C.hgnc_id)]
    print('candidate pairs (one per open-access paper):', len(C), '| papers with >1 gene:', int((C.n_genes_in_paper > 1).sum()))
    # truth (computed here; not printed)
    want = set(zip(C.pm, C.hgnc_id)); ind = []
    for n, pp in T.iter_packets(ZIP):
        pm = (T._pmids(pp) or [''])[0].replace('PMID:', '')
        for hg, sym in T._genes(pp):
            if (pm, hg) in want:
                ind.append(dict(phenopacket_id=pp.get('id'), pm=pm, hgnc_id=hg, scoliosis=T.scoliosis_status(pp, terms)))
    I = pd.DataFrame(ind)
    tr = I.groupby(['pm', 'hgnc_id']).scoliosis.agg(n_curated='size', k_obs=lambda s: int((s == 'observed').sum()),
                                                    k_exc=lambda s: int((s == 'excluded').sum()),
                                                    k_not_recorded=lambda s: int((s == 'not_recorded').sum())).reset_index()
    C = C.merge(tr, on=['pm', 'hgnc_id'], how='left'); assert C.n_curated.notna().all()
    C['stratum'] = np.where(C.k_obs >= 1, STRATA[0], np.where(C.k_exc >= 1, STRATA[1], STRATA[2]))
    avail = C.stratum.value_counts().reindex(STRATA).fillna(0).astype(int)
    print('available pairs per stratum:', avail.to_dict())
    rs = np.random.default_rng(SEED); order = {}
    for s in STRATA:
        D = C[C.stratum == s].copy(); D = D.iloc[np.argsort(D.pm.astype(int).values, kind='stable')]
        order[s] = D.iloc[rs.permutation(len(D))].reset_index(drop=True)
    for d in ['cache/xml', 'texts_fresh', 'sealed']: os.makedirs(d, exist_ok=True)

    def get(row):
        st = F.fetch_xml(row['pmcid'], f'cache/xml/{row["pm"]}.xml')
        if st not in ('ok', 'have'): return row['pm'], st, None
        try: txt = F.jats_to_text(f'cache/xml/{row["pm"]}.xml')
        except Exception as e: return row['pm'], 'convert_fail ' + str(e)[:60], None
        open(f'texts_fresh/{row["pm"]}.txt', 'w').write(txt); return row['pm'], 'ok', txt

    log = []; picked = {s: [] for s in STRATA}; ptr = {s: 0 for s in STRATA}
    with ThreadPoolExecutor(8) as ex:
        while True:
            batch = []
            for s in STRATA:
                D = order[s]; need = PER_STRATUM - len(picked[s])
                while need > 0 and ptr[s] < len(D):
                    batch.append((s, D.iloc[ptr[s]].to_dict())); ptr[s] += 1; need -= 1
            if not batch: break
            for (s, row), (pm, st, txt) in zip(batch, ex.map(lambda b: get(b[1]), batch)):
                log.append(dict(stratum=s, pm=pm, status=st))
                if txt is not None: picked[s].append(row)
    print('sampled per stratum:', {s: len(v) for s, v in picked.items()}, '| fetch attempts', len(log),
          '| fetch failures', sum(1 for x in log if x['status'] != 'ok'))
    S = pd.DataFrame([r for s in STRATA for r in picked[s]])
    S.to_csv('sealed/lx2_fresh_truth_SEALED.csv', index=False,
             columns=['pm', 'pmcid', 'hgnc_id', 'symbol', 'stratum', 'n_curated', 'k_obs', 'k_exc', 'k_not_recorded'])
    keys = set(zip(S.pm, S.hgnc_id))
    I[[k in keys for k in zip(I.pm, I.hgnc_id)]].to_csv('sealed/lx2_fresh_truth_individuals_SEALED.csv', index=False)
    pd.DataFrame(log).to_csv('sealed/lx2_sampling_log_SEALED.csv', index=False)
    avail.rename('available_pairs').to_csv('sealed/lx2_pool_strata_counts.csv')

    def meta(pm):
        root = ET.parse(f'cache/xml/{pm}.xml').getroot(); tw = [e for e in root.iter() if e.tag.split('}')[-1] == 'table-wrap']
        txt = open(f'texts_fresh/{pm}.txt').read()
        return dict(text_chars=len(txt), text_sha256=hashlib.sha256(txt.encode()).hexdigest(), n_tables_xml=len(tw),
                    table_images=sum(1 for t in tw if not any(x.tag.split('}')[-1] == 'table' for x in t.iter())),
                    n_supp=sum(1 for e in root.iter() if e.tag.split('}')[-1] == 'supplementary-material'), n_tables_txt=txt.count('[TABLE'))

    O = S[['pm', 'pmcid', 'hgnc_id', 'symbol', 'n_genes_in_paper']].copy()
    O = O.iloc[np.argsort(O.pm.astype(int).values, kind='stable')].reset_index(drop=True)
    O = pd.concat([O, pd.DataFrame([meta(p) for p in O.pm])], axis=1); O.insert(0, 'pair_id', [f'LX2-{i+1:03d}' for i in range(len(O))])
    O.to_csv('lx2_fresh_sample.csv', index=False)
    print('sample rows', len(O), '| text chars total', int(O.text_chars.sum()), 'max', int(O.text_chars.max()),
          '| over 160k chars', int((O.text_chars > 160000).sum()),
          '| est. input tokens', int(0.42 * np.minimum(O.text_chars, 160000).sum() + 1500 * len(O)),
          '| papers citing supplements', int((O.n_supp > 0).sum()), '| with image-only tables', int((O.table_images > 0).sum()))
    for f in ['sealed/lx2_fresh_truth_SEALED.csv', 'sealed/lx2_fresh_truth_individuals_SEALED.csv', 'lx2_fresh_sample.csv']:
        print(f, hashlib.sha256(open(f, 'rb').read()).hexdigest())


if __name__ == '__main__':
    main()

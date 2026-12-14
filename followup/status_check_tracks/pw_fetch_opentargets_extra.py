"""Exposure-only fetches from Open Targets Platform GraphQL (release 26.09):
 (1) per-variant locus (posteriorProbability, logBF) for eligible cis credible sets (colocalisation input)
 (2) Sun 2018 INTERVAL aptamer pQTL studies and their credible sets (exposure replication S5)."""
import json, os, sys, time, requests, concurrent.futures as cf
OT = 'https://api.platform.opentargets.org/api/v4/graphql'
def ot(q, v, tries=5):
    for i in range(tries):
        try:
            r = requests.post(OT, json={'query': q, 'variables': v}, timeout=180)
            if r.status_code == 200:
                return r.json()
        except Exception as e:
            pass
        time.sleep(3 * (i + 1))
    return None
QL = '''query($id:String!,$i:Int!){ credibleSet(studyLocusId:$id){ studyLocusId locus(page:{index:$i,size:500}){ count rows{ variant{id} posteriorProbability logBF is95CredibleSet is99CredibleSet } } } }'''
def fetch_locus(sl):
    fn = f'pw_work/ot/locus/{sl}.json'
    if os.path.exists(fn): return 'cached'
    rows, i = [], 0
    while True:
        j = ot(QL, {'id': sl, 'i': i})
        if not j or not j.get('data') or not j['data'].get('credibleSet'): return 'fail'
        L = j['data']['credibleSet']['locus']
        rows += L['rows']
        if len(rows) >= L['count'] or not L['rows']: break
        i += 1
    json.dump({'studyLocusId': sl, 'rows': rows}, open(fn, 'w'))
    return 'ok'
QS = 'query($q:String!,$i:Int!,$s:Int!){ search(queryString:$q, entityNames:["study"], page:{index:$i,size:$s}){ total hits{ id entity } } }'
QCS = '''query($id:String!,$i:Int!){ study(studyId:$id){ id projectId traitFromSource nSamples discoverySamples{ancestry sampleSize}
 target{ id approvedSymbol genomicLocation{chromosome start end strand} }
 credibleSets(page:{index:$i,size:100}){ count rows{ studyLocusId isTransQtl beta standardError zScore pValueMantissa pValueExponent finemappingMethod credibleSetIndex locusStart locusEnd
   variant{ id chromosome position referenceAllele alternateAllele rsIds alleleFrequencies{populationName alleleFrequency} } } } } }'''
def fetch_study(sid):
    fn = f'pw_work/ot/sun_cs/{sid}.json'
    if os.path.exists(fn): return 'cached'
    allrows, meta, i = [], None, 0
    while True:
        j = ot(QCS, {'id': sid, 'i': i})
        if not j or not j.get('data') or not j['data'].get('study'): return 'fail'
        s = j['data']['study']; cs = s['credibleSets']
        allrows += cs['rows']
        if meta is None: meta = {k: v for k, v in s.items() if k != 'credibleSets'}; meta['cs_count'] = cs['count']
        if len(allrows) >= cs['count'] or not cs['rows']: break
        i += 1
    meta['credibleSets'] = allrows
    json.dump(meta, open(fn, 'w'))
    return 'ok'
if __name__ == '__main__':
    os.makedirs('pw_work/ot/locus', exist_ok=True); os.makedirs('pw_work/ot/sun_cs', exist_ok=True)
    ids = json.load(open('pw_work/ot/eligible_locus_ids.json'))
    t = time.time()
    with cf.ThreadPoolExecutor(8) as ex:
        res = list(ex.map(fetch_locus, ids))
    from collections import Counter
    print('locus', Counter(res), round(time.time() - t), 's', flush=True)
    sun = set()
    for term in ['Sun_2018', 'sun_2018_aptamer_plasma']:
        i = 0
        while True:
            j = ot(QS, {'q': term, 'i': i, 's': 200})
            hits = j['data']['search']['hits'] if j else []
            if not hits: break
            sun |= {h['id'] for h in hits if h['entity'] == 'study' and h['id'].startswith('sun_2018')}
            i += 1
            if i > 60: break
    json.dump(sorted(sun), open('pw_work/ot/sun_2018_study_ids.json', 'w'))
    print('sun studies', len(sun), flush=True)
    with cf.ThreadPoolExecutor(8) as ex:
        res = list(ex.map(fetch_study, sorted(sun)))
    print('sun cs', Counter(res), round(time.time() - t), 's', flush=True)

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd, lx2_supp as SP
from concurrent.futures import ThreadPoolExecutor
os.makedirs('cache/supp', exist_ok=True)
F = pd.read_csv('k9_flagged.csv', dtype=str)
def g(r): return r.pm, r.pmcid, SP.fetch_supp(r.pmcid, f'cache/supp/{r.pmcid}.zip')
with ThreadPoolExecutor(8) as ex: res = list(ex.map(g, F.itertuples()))
out = []
for pm, pmc, st in res:
    d = dict(pm=pm, pmcid=pmc, fetch=st)
    if st in ('ok', 'have'):
        t, s = SP.supp_text(f'cache/supp/{pmc}.zip'); open(f'cache/supp/{pm}_supp.txt', 'w').write(t)
        s['skipped_ext'] = ';'.join(f'{k}:{v}' for k, v in s['skipped_ext'].items()); d.update(s); d['supp_chars'] = len(t)
    out.append(d)
D = pd.DataFrame(out); D.to_csv('k9_supp_fetch.csv', index=False)
print(D.fetch.value_counts().to_dict()); print(D.drop(columns=['skipped_ext'], errors='ignore').to_string())

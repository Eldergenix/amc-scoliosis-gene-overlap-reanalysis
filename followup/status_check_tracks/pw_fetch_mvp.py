"""Tabix range reads of GCST90479003 (MVP European, PheCode 737.3, harmonised GRCh38) at instrument positions."""
import pysam, pandas as pd, threading, time, os, json, concurrent.futures as cf
URL = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90479001-GCST90480000/GCST90479003/harmonised/GCST90479003.h.tsv.gz'
TBI = 'pw_work/raw/mvp/GCST90479003.h.tsv.gz.tbi'
OUT = 'pw_work/raw/mvp/mvp_rows.tsv'
pos = pd.read_csv('pw_work/raw/mvp/positions_grch38.tsv', sep='\t', dtype={'chr38': str})
done = set()
if os.path.exists(OUT):
    for l in open(OUT):
        if l.startswith('#Q'): done.add(l.split('\t')[1].strip())
local = threading.local()
lock = threading.Lock()
def handle():
    if not hasattr(local, 'tb'):
        local.tb = pysam.TabixFile(URL, index=TBI)
    return local.tb
def work(row):
    key = f'{row.chr38}:{row.pos38}'
    if key in done: return 'cached'
    for k in range(4):
        try:
            rows = list(handle().fetch(str(row.chr38), int(row.pos38) - 1, int(row.pos38)))
            with lock:
                with open(OUT, 'a') as f:
                    f.write(f'#Q\t{key}\n')
                    for r in rows: f.write(r.rstrip('\r') + '\n')
            return 'ok'
        except Exception as e:
            time.sleep(5 * (k + 1))
            if hasattr(local, 'tb'): del local.tb
    return 'fail'
t = time.time()
with cf.ThreadPoolExecutor(8) as ex:
    res = list(ex.map(work, [r for r in pos.itertuples()]))
from collections import Counter
print(Counter(res), round(time.time() - t), 's', flush=True)

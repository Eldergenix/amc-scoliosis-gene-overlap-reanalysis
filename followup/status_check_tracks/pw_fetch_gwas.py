"""Download files with md5 verification; append a log line per file (url, size, md5, sha256, utc)."""
import sys, os, hashlib, time, requests, json, datetime
def md5_map(md5url):
    try:
        r = requests.get(md5url, timeout=120); r.raise_for_status()
        m = {}
        for line in r.text.strip().splitlines():
            parts = line.split()
            if len(parts) >= 2: m[os.path.basename(parts[-1].lstrip('*'))] = parts[0]
        return m
    except Exception as e:
        print('md5 list failed', md5url, e, flush=True); return {}
def fetch(url, dest, expect_md5=None, tries=3):
    for k in range(tries):
        t0 = time.time()
        try:
            with requests.get(url, stream=True, timeout=300) as r:
                r.raise_for_status()
                h5, h256, n = hashlib.md5(), hashlib.sha256(), 0
                with open(dest + '.part', 'wb') as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk); h5.update(chunk); h256.update(chunk); n += len(chunk)
            md5 = h5.hexdigest()
            ok = (expect_md5 is None) or (md5 == expect_md5)
            if ok:
                os.replace(dest + '.part', dest)
                rec = dict(url=url, dest=dest, bytes=n, md5=md5, md5_expected=expect_md5, md5_ok=(expect_md5 is not None and ok),
                           sha256=h256.hexdigest(), seconds=round(time.time() - t0, 1),
                           retrieved_utc=datetime.datetime.utcnow().strftime('%Y-%m-%dT%H:%M:%SZ'))
                with open('pw_work/logs/downloads.jsonl', 'a') as lf: lf.write(json.dumps(rec) + '\n')
                print('OK', rec, flush=True); return True
            print('MD5 MISMATCH', url, md5, expect_md5, flush=True)
        except Exception as e:
            print('ERR', url, e, flush=True)
        time.sleep(10 * (k + 1))
    return False
if __name__ == '__main__':
    for base in sys.argv[1:]:
        d, fn = base.rsplit('/', 1)
        m = md5_map(d + '/md5sum.txt')
        exp = m.get(fn)
        fetch(base, os.path.join('pw_work/raw/gwas', fn), exp)

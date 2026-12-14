"""Verified chunked download + conversion of 1000 Genomes Phase 3 (IGSR release 20130502, v5b, GRCh37)
into per-chromosome PLINK1 panels for the EAS and EUR super-populations.
Each chunk is fetched with an HTTP Range request and checked for status 206 and exact length; each finished file
is checked for exact size and gzip integrity before conversion. Idempotent: chromosomes with logs/chrN.done are skipped."""
import concurrent.futures as cf, hashlib, json, os, re, subprocess, sys, threading, time
import requests

BASE = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"
CHUNK = 2 * 1024 * 1024
N_CONN = 4
MARGIN = 4 * 1024 * 1024
files = {re.search(r"chr(\d+)\.", l).group(1): l.strip() for l in open("raw/vcf_files.txt") if l.strip()}
order = [str(c) for c in (21, 20, 19, 17, 15, 13, 12, 11, 10, 9, 8, 7, 6, 4, 3, 2, 1, 22, 18, 16, 14, 5)]
if os.environ.get("PANEL_ORDER"):
    order = os.environ["PANEL_ORDER"].split(",") + [c for c in order if c not in os.environ["PANEL_ORDER"].split(",")]
lock = threading.Lock()
sess = threading.local()

def log(msg):
    with lock:
        print(time.strftime("%H:%M:%S"), msg, flush=True)

def session():
    if not hasattr(sess, "s"):
        sess.s = requests.Session()
    return sess.s

def head_size(url):
    for a in range(6):
        try:
            r = session().head(url, timeout=(30, 60)); r.raise_for_status()
            return int(r.headers["Content-Length"])
        except Exception as e:
            time.sleep(5 * (a + 1))
    raise RuntimeError("HEAD failed " + url)

def gzip_state(path):
    p = subprocess.run(["gzip", "-t", path], capture_output=True, text=True)
    if p.returncode == 0:
        return "ok"
    err = p.stderr.lower()
    if "unexpected end of file" in err and "crc" not in err and "invalid" not in err:
        return "truncated_clean"
    return "corrupt"

def fetch_chunk(url, path, start, end):
    need = end - start + 1
    for a in range(12):
        try:
            t0 = time.time(); buf = bytearray()
            with session().get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=(30, 60), stream=True) as r:
                if r.status_code != 206: raise RuntimeError(f"status {r.status_code}")
                for part in r.iter_content(65536):
                    buf += part
                    if time.time() - t0 > 600: raise RuntimeError("chunk deadline exceeded")
            if len(buf) != need: raise RuntimeError(f"length {len(buf)} != {need}")
            with open(path, "r+b") as fh:
                fh.seek(start); fh.write(buf)
            return True
        except Exception as e:
            time.sleep(min(60, 5 * (a + 1)))
    return False

PRE = json.load(open("raw/gzip_state.json")) if os.path.exists("raw/gzip_state.json") else {}
progress = {"bytes": 0, "t": time.time()}

def load_state(path, size):
    sp = path + ".chunks"
    if os.path.exists(sp) and os.path.exists(path) and os.path.getsize(path) == size:
        st = json.load(open(sp))
        if st.get("size") == size and st.get("chunk") == CHUNK:
            return set(st["done"])
    return None

def save_state(path, size, done):
    sp = path + ".chunks"
    with open(sp + ".tmp", "w") as fh: json.dump({"size": size, "chunk": CHUNK, "done": sorted(done)}, fh)
    os.replace(sp + ".tmp", sp)

def download(c, pool):
    f = files[c]; url = f"{BASE}/{f}"; path = f"raw/{f}"
    size = head_size(url)
    starts = list(range(0, size, CHUNK))
    done = load_state(path, size)
    how = "resumed_chunks" if done else "fresh"
    if done is None:
        done = set()
        if os.path.exists(path):
            have = os.path.getsize(path)
            st = PRE.get(c, {}).get("state") if PRE.get(c, {}).get("bytes") == have else gzip_state(path)
            if have == size and st == "ok":
                log(f"chr{c}: existing file intact"); return path, size, "reused_intact"
            if have < size and st == "truncated_clean" and have > 2 * MARGIN:
                upto = ((have - MARGIN) // CHUNK) * CHUNK
                done = {s for s in starts if s + CHUNK <= upto}; how = "resumed_clean_prefix"
                log(f"chr{c}: clean prefix, keeping {upto/1e6:.0f} MB of {size/1e6:.0f} MB")
            else:
                log(f"chr{c}: existing file {st} ({have} bytes) -> discarded"); os.remove(path)
        if not os.path.exists(path): open(path, "wb").close()
        with open(path, "r+b") as fh: fh.truncate(size)
        save_state(path, size, done)
    todo = [s for s in starts if s not in done]
    log(f"chr{c}: {len(todo)} of {len(starts)} chunks to fetch")
    futs = {pool.submit(fetch_chunk, url, path, s, min(s + CHUNK, size) - 1): s for s in todo}
    ok = True; n = 0
    for fu in cf.as_completed(futs):
        s0 = futs[fu]
        if fu.result():
            done.add(s0); n += 1; progress["bytes"] += min(CHUNK, size - s0)
            if n % 8 == 0:
                save_state(path, size, done)
                dt = time.time() - progress["t"]
                if dt > 120:
                    log(f"chr{c}: {len(done)}/{len(starts)} chunks; {progress['bytes']/dt/1e3:.0f} kB/s over last {dt:.0f} s")
                    progress["bytes"] = 0; progress["t"] = time.time()
        else:
            ok = False
    save_state(path, size, done)
    if not ok: raise RuntimeError(f"chr{c}: some chunks failed after retries (state kept)")
    return path, size, how

def convert(c, path, size, how, t0):
    st = gzip_state(path)
    if os.path.getsize(path) != size or st != "ok":
        os.remove(path)
        try: os.remove(path + ".chunks")
        except FileNotFoundError: pass
        raise RuntimeError(f"chr{c}: integrity check failed ({st})")
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
    t1 = time.time()
    run = lambda cmd, lg: subprocess.run(cmd, check=True, stdout=open(lg, "w"), stderr=subprocess.STDOUT)
    run(["plink2", "--vcf", path, "--snps-only", "just-acgt", "--max-alleles", "2", "--set-all-var-ids", "@:#:$r:$a",
         "--new-id-max-allele-len", "50", "missing", "--make-pgen", "--out", f"tmp/chr{c}", "--threads", "3", "--memory", "5000"],
        f"logs/chr{c}.import.log")
    for pop in ("EAS", "EUR"):
        run(["plink2", "--pfile", f"tmp/chr{c}", "--keep", f"{pop}.samples.txt", "--maf", "0.01", "--rm-dup", "exclude-all",
             "--make-bed", "--out", f"{pop}/chr{c}", "--threads", "3", "--memory", "5000"], f"logs/chr{c}.{pop}.log")
    n = lambda p: sum(1 for _ in open(p))
    rec = {"chr": c, "file": os.path.basename(path), "url": f"{BASE}/{os.path.basename(path)}", "bytes": size,
           "sha256": h.hexdigest(), "n_var_EAS": n(f"EAS/chr{c}.bim"), "n_var_EUR": n(f"EUR/chr{c}.bim"),
           "n_samp_EAS": n(f"EAS/chr{c}.fam"), "n_samp_EUR": n(f"EUR/chr{c}.fam"),
           "download": how, "download_s": int(t1 - t0), "convert_s": int(time.time() - t1), "builder": "fetch_panel.py"}
    for ext in ("pgen", "pvar", "psam", "log"):
        try: os.remove(f"tmp/chr{c}.{ext}")
        except FileNotFoundError: pass
    os.remove(path)
    try: os.remove(path + ".chunks")
    except FileNotFoundError: pass
    with open(f"logs/chr{c}.done.tmp", "w") as fh: fh.write(json.dumps(rec) + "\n")
    os.replace(f"logs/chr{c}.done.tmp", f"logs/chr{c}.done")
    log(f"chr{c}: DONE {rec['n_var_EAS']} EAS / {rec['n_var_EUR']} EUR variants ({how})")

def one_pass(todo):
    failed = []
    with cf.ThreadPoolExecutor(N_CONN) as pool, cf.ThreadPoolExecutor(1) as conv:
        pending = []
        for c in todo:
            t0 = time.time()
            try:
                path, size, how = download(c, pool)
                pending.append((c, conv.submit(convert, c, path, size, how, t0)))
            except Exception as e:
                log(f"chr{c}: download failed: {e}"); failed.append(c)
        for c, fut in pending:
            try: fut.result()
            except Exception as e:
                log(f"chr{c}: conversion failed: {e}"); failed.append(c)
    return failed

def main():
    for d in ("EAS", "EUR", "tmp", "logs"): os.makedirs(d, exist_ok=True)
    failed = []
    for p in (1, 2, 3):
        todo = [c for c in order if not os.path.exists(f"logs/chr{c}.done")]
        if not todo: break
        log(f"pass {p}; to do: {todo}")
        failed = one_pass(todo)
        if not failed: break
    left = [c for c in order if not os.path.exists(f"logs/chr{c}.done")]
    log(f"finished; not built: {left}")
    sys.exit(1 if left else 0)

if __name__ == "__main__":
    main()

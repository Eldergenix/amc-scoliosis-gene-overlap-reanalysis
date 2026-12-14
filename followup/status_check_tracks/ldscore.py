"""LD scores from a PLINK bed panel (numpy re-implementation of the ldsc --l2 estimator).

L2_j = sum over SNPs k with |bp_j - bp_k| <= window of  r2_adj(j,k),
r2_adj = r2 - (1 - r2)/(N - 2)   (Bulik-Sullivan et al. 2015), self term included.
Output per chromosome, ldsc file layout: <out>.<chr>.l2.ldscore.gz (CHR SNP BP MAF L2),
<out>.<chr>.l2.M, <out>.<chr>.l2.M_5_50. Variants with zero variance in the panel are dropped and listed in
<out>.excluded_zero_variance.txt. Optional --annot gives per-annotation LD scores.
Usage: python ldscore.py <bfile_prefix> <out_prefix> [--window-kb 1000] [--block 2000] [--annot file.tsv.gz]
"""
import argparse, gzip, json, math, sys, time
import numpy as np, pandas as pd

_LUT = np.zeros((256, 4), dtype=np.int8)          # PLINK1 2-bit codes, low bits first
_CODE = {0: 2, 1: -1, 2: 1, 3: 0}                 # 00 hom A1, 01 missing, 10 het, 11 hom A2 -> A1 dosage
for b in range(256):
    for k in range(4):
        _LUT[b, k] = _CODE[(b >> (2 * k)) & 3]

def read_bfile(prefix):
    bim = pd.read_csv(prefix + '.bim', sep=r'\s+', header=None, names=['chr', 'snp', 'cm', 'bp', 'a1', 'a2'],
                      dtype={'chr': str, 'snp': str})
    n = sum(1 for _ in open(prefix + '.fam'))
    raw = np.fromfile(prefix + '.bed', dtype=np.uint8)
    assert tuple(raw[:3]) == (0x6C, 0x1B, 0x01), 'not a SNP-major PLINK1 bed'
    m = len(bim); bpl = math.ceil(n / 4)
    assert raw.size == 3 + m * bpl, 'bed size does not match bim/fam'
    G = _LUT[raw[3:].reshape(m, bpl)].reshape(m, bpl * 4)[:, :n]
    return bim, G, n

def standardize(G):
    miss = G < 0
    Gf = G.astype(np.float32)
    if miss.any():
        Gf[miss] = np.nan
        mu = np.nanmean(Gf, axis=1, keepdims=True); Gf = np.where(miss, mu, Gf)
    mu = Gf.mean(axis=1, keepdims=True); sd = Gf.std(axis=1, keepdims=True)
    keep = sd[:, 0] > 0          # zero variance = every sample has the same genotype (in this panel: all heterozygous);
    af = (mu[:, 0] / 2).astype(np.float64)   # correlation undefined, dropped as ldsc does
    return ((Gf[keep] - mu[keep]) / sd[keep]).astype(np.float32), np.minimum(af, 1 - af)[keep], int(miss.sum()), keep

def ld_scores(X, pos, n, window_bp, block=2000, annot=None):
    m = X.shape[0]
    lo = np.searchsorted(pos, pos - window_bp, side='left')
    hi = np.searchsorted(pos, pos + window_bp, side='right')
    k = 1 if annot is None else annot.shape[1]
    out = np.zeros((m, k), dtype=np.float64)
    for i0 in range(0, m, block):
        i1 = min(m, i0 + block); j0 = lo[i0]; j1 = hi[i1 - 1]
        R = (X[i0:i1] @ X[j0:j1].T) / np.float32(n)
        R *= R                                                  # r2
        R -= (1.0 - R) / np.float32(n - 2)                      # ldsc bias adjustment
        cols = np.arange(j0, j1)
        R *= (cols >= lo[i0:i1, None]) & (cols < hi[i0:i1, None])
        if annot is None: out[i0:i1, 0] = R.sum(axis=1, dtype=np.float64)
        else: out[i0:i1] = R.astype(np.float64) @ annot[j0:j1]
    return out, hi - lo

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('bfile'); ap.add_argument('out')
    ap.add_argument('--window-kb', type=float, default=1000.0); ap.add_argument('--block', type=int, default=2000)
    ap.add_argument('--annot', default=None, help='TSV(.gz) with column SNP then 0/1 or numeric annotation columns')
    a = ap.parse_args(); t0 = time.time()
    bim, G, n = read_bfile(a.bfile)
    assert bim.chr.nunique() == 1 and bim.bp.is_monotonic_increasing
    X, maf, nmiss, keep = standardize(G); del G
    if not keep.all():
        bim[~keep][['chr', 'snp', 'bp']].to_csv(a.out + '.excluded_zero_variance.txt', sep='\t', index=False)
    n_excl = int((~keep).sum()); bim = bim[keep].reset_index(drop=True)
    ann = None; names = ['L2']
    if a.annot:
        an = pd.read_csv(a.annot, sep='\t').set_index('SNP').reindex(bim.snp).fillna(0.0)
        ann = an.to_numpy(np.float64); names = [c + 'L2' for c in an.columns]
    L, nwin = ld_scores(X, bim.bp.to_numpy(np.int64), n, int(a.window_kb * 1000), a.block, ann)
    o = pd.DataFrame({'CHR': bim.chr, 'SNP': bim.snp, 'BP': bim.bp, 'MAF': np.round(maf, 5)})
    for c, nm in enumerate(names): o[nm] = np.round(L[:, c], 3)
    o.to_csv(a.out + '.l2.ldscore.gz', sep='\t', index=False, compression='gzip')
    Mtot = [len(bim)] if ann is None else list(ann.sum(axis=0)); M550 = [int((maf > 0.05).sum())] if ann is None else list(ann[maf > 0.05].sum(axis=0))
    open(a.out + '.l2.M', 'w').write('\t'.join(str(int(v)) for v in Mtot) + '\n')
    open(a.out + '.l2.M_5_50', 'w').write('\t'.join(str(int(v)) for v in M550) + '\n')
    print(json.dumps({'bfile': a.bfile, 'n_samples': n, 'n_snps': len(bim), 'missing_calls': nmiss, 'excluded_zero_variance': n_excl, 'window_kb': a.window_kb,
                      'mean_L2': float(L[:, 0].mean()), 'median_L2': float(np.median(L[:, 0])), 'max_L2': float(L[:, 0].max()),
                      'min_L2': float(L[:, 0].min()), 'mean_snps_in_window': float(nwin.mean()), 'M_5_50': M550[0], 'seconds': round(time.time() - t0, 1)}))

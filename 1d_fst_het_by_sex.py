#!/usr/bin/env python3
"""
Male-female FST and heterozygosity by sex along the chromosome, from 1c output.

Inputs (written by 1c_recap_sample_vcf.py or 1b_null_msprime_vcf.py, same prefix):
  <prefix>.vcf           genotypes (phase is ignored)
  <prefix>.samples.tsv   sample, sex (F/M)
  <prefix>.regions.bed   truth regions (OLD_SLR / NEW_INVERSION / RECOMBINING / SDR; AUTOSOME from 1b)

Statistics, in non-overlapping windows of --window bp:
  FST     Hudson's estimator between males and females (Bhatia et al. 2013),
          as a ratio of averages: sum(numerator) / sum(denominator) over the
          biallelic sites in the window.
  Het     per-individual heterozygosity = heterozygous genotypes / window length
          (per bp; monomorphic sites count in the denominator). Reported as
          the mean across males and across females.
  Test    two-sided Mann-Whitney U test of male vs female per-individual
          heterozygosity in each window, with Benjamini-Hochberg FDR correction
          across windows. The same test is run on each truth region as a whole.

Outputs:
  <out>.windows.tsv   one row per window
  <out>.regions.tsv   one row per truth region (whole-region test)
  <out>.pdf / .png    three panels: FST, heterozygosity by sex, -log10(q) for the
                      het test. The inversion is shaded and the SDR is marked.

Multiallelic sites (rare with JC69 mutations) are skipped for FST, but still
count toward heterozygosity.

Example:
  python 1d_fst_het_by_sex.py --prefix rep1_inv_t100 --window 10000
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, mannwhitneyu


# ---------------------------------------------------------------- input
def read_samples(path):
    s = pd.read_csv(path, sep="\t", dtype=str)
    return dict(zip(s["sample"], s["sex"]))


def read_regions(path):
    cols = ["chrom", "start", "end", "label"]
    return pd.read_csv(path, sep="\t", header=None, names=cols)


def read_vcf(path):
    """Return (sample names, contig, length, positions [0-based], genotype array).

    The genotype array has shape (sites, samples, 2) and holds integer allele indices.
    """
    names, pos, gts = None, [], []
    contig, length = None, None
    with open(path) as f:
        for line in f:
            if line.startswith("##contig"):
                inner = line.strip()[len("##contig=<"):-1]
                for kv in inner.split(","):
                    k, _, v = kv.partition("=")
                    if k == "ID":
                        contig = v
                    elif k == "length":
                        length = int(v)
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                continue
            fields = line.rstrip("\n").split("\t")
            pos.append(int(fields[1]) - 1)  # VCF is 1-based
            gts.append([[int(a) for a in g.split(":")[0].replace("|", "/").split("/")]
                        for g in fields[9:]])
    return names, contig, length, np.array(pos, dtype=np.int64), np.array(gts, dtype=np.int16)


# ---------------------------------------------------------------- statistics
def hudson_components(g_m, g_f):
    """Per-site Hudson FST numerator and denominator for biallelic sites.

    g_m, g_f: (sites, individuals, 2) allele indices for males and females.
    Non-biallelic sites get NaN.
    """
    biallelic = np.maximum(g_m.max(axis=(1, 2)), g_f.max(axis=(1, 2))) <= 1
    n1, n2 = 2 * g_m.shape[1], 2 * g_f.shape[1]
    p1 = (g_m == 1).sum(axis=(1, 2)) / n1
    p2 = (g_f == 1).sum(axis=(1, 2)) / n2
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    num[~biallelic] = np.nan
    den[~biallelic] = np.nan
    return num, den


def window_stats(pos, num, den, het, is_male, starts, wsize, length):
    """Window FST, mean het by sex, and the Mann-Whitney test of het between sexes."""
    rows = []
    win_idx = pos // wsize
    for w, start in enumerate(starts):
        end = min(start + wsize, length)
        sel = win_idx == w
        nsites = int(sel.sum())
        sn, sd = np.nansum(num[sel]), np.nansum(den[sel])
        fst = sn / sd if sd > 0 else np.nan
        # per-individual het per bp in this window
        h = het[sel].sum(axis=0) / (end - start)
        hm, hf = h[is_male], h[~is_male]
        if nsites > 0 and (hm.std() > 0 or hf.std() > 0 or hm.mean() != hf.mean()):
            p = mannwhitneyu(hm, hf, alternative="two-sided").pvalue
        else:
            p = np.nan
        rows.append(dict(start=start, end=end, mid=(start + end) / 2, n_sites=nsites,
                         fst=fst, het_male=hm.mean(), het_female=hf.mean(),
                         het_ratio_m_f=hm.mean() / hf.mean() if hf.mean() > 0 else np.nan,
                         p_het=p))
    df = pd.DataFrame(rows)
    ok = df["p_het"].notna()
    df["q_het"] = np.nan
    if ok.any():
        df.loc[ok, "q_het"] = false_discovery_control(df.loc[ok, "p_het"].to_numpy(), method="bh")
    return df


def region_stats(pos, num, den, het, is_male, regions):
    """Whole-region FST and het test for each truth interval (except the 1-bp SDR)."""
    rows = []
    for r in regions.itertuples():
        if r.label == "SDR":
            continue
        sel = (pos >= r.start) & (pos < r.end)
        span = r.end - r.start
        sd = np.nansum(den[sel])
        h = het[sel].sum(axis=0) / span
        hm, hf = h[is_male], h[~is_male]
        p = mannwhitneyu(hm, hf, alternative="two-sided").pvalue if sel.any() else np.nan
        rows.append(dict(label=r.label, start=r.start, end=r.end, n_sites=int(sel.sum()),
                         fst=np.nansum(num[sel]) / sd if sd > 0 else np.nan,
                         het_male=hm.mean(), het_female=hf.mean(),
                         het_ratio_m_f=hm.mean() / hf.mean() if hf.mean() > 0 else np.nan,
                         p_het=p))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- plot
def plot(df, regions, out, title, alpha):
    fig, ax = plt.subplots(3, 1, figsize=(10, 8), sharex=True,
                           gridspec_kw=dict(height_ratios=[1, 1, 0.8]))
    x = df["mid"] / 1e6

    shade = {"OLD_SLR": ("0.72", "old stratum (since T0)"),
             "NEW_INVERSION": ("0.87", "new inversion (stratum 2)")}
    inv = regions[regions["label"].isin(list(shade))]
    sdr = regions[regions["label"] == "SDR"]
    for a in ax:
        for r in inv.itertuples():
            a.axvspan(r.start / 1e6, r.end / 1e6, color=shade[r.label][0], zorder=0, lw=0)
        for r in sdr.itertuples():
            a.axvline(r.start / 1e6, color="0.4", ls=":", lw=1, zorder=1)

    ax[0].plot(x, df["fst"], color="#1f4e79", lw=1.2)
    ax[0].axhline(0, color="0.6", lw=0.6)
    ax[0].set_ylabel("Hudson $F_{ST}$\nmales vs females")

    ax[1].plot(x, df["het_male"] * 1e3, color="#c0504d", lw=1.2, label="males")
    ax[1].plot(x, df["het_female"] * 1e3, color="#4f81bd", lw=1.2, label="females")
    ax[1].set_ylabel("heterozygosity\n(per kb)")
    ax[1].legend(frameon=False, loc="upper right")

    nlq = -np.log10(df["q_het"].clip(lower=1e-300))
    sig = df["q_het"] < alpha
    ax[2].bar(x, nlq, width=(df["end"] - df["start"]).iloc[0] / 1e6 * 0.9,
              color=np.where(sig, "#c0504d", "0.6"))
    ax[2].axhline(-np.log10(alpha), color="k", ls="--", lw=0.8)
    ax[2].set_ylabel("het M vs F\n$-\\log_{10}(q)$")
    ax[2].set_xlabel("position (Mb)")

    handles = [plt.Rectangle((0, 0), 1, 1, color=shade[lab][0], label=shade[lab][1])
               for lab in dict.fromkeys(inv["label"])]
    if len(sdr):
        handles.append(plt.Line2D([], [], color="0.4", ls=":", label="SDR"))
    if handles:
        ax[0].legend(handles=handles, frameon=False, loc="upper right", fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(f"{out}.pdf")
    fig.savefig(f"{out}.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefix", required=True,
                    help="prefix of <prefix>.vcf / .samples.tsv / .regions.bed")
    ap.add_argument("--window", type=int, default=10000, help="window size (bp)")
    ap.add_argument("--alpha", type=float, default=0.05, help="FDR threshold for the plot")
    ap.add_argument("--out", default=None, help="output prefix (default: <prefix>.fst_het)")
    args = ap.parse_args()
    out = args.out or f"{args.prefix}.fst_het"

    names, contig, length, pos, g = read_vcf(f"{args.prefix}.vcf")
    sexes = read_samples(f"{args.prefix}.samples.tsv")
    regions = read_regions(f"{args.prefix}.regions.bed")
    if length is None:
        length = int(regions["end"].max())

    sex = np.array([sexes[n] for n in names])
    is_male = sex == "M"
    if is_male.sum() < 2 or (~is_male).sum() < 2:
        raise SystemExit("need at least 2 males and 2 females")

    het = g[:, :, 0] != g[:, :, 1]                       # (sites, samples)
    num, den = hudson_components(g[:, is_male], g[:, ~is_male])

    starts = np.arange(0, length, args.window)
    win = window_stats(pos, num, den, het, is_male, starts, args.window, length)
    reg = region_stats(pos, num, den, het, is_male, regions)

    win.insert(0, "chrom", contig)
    win.to_csv(f"{out}.windows.tsv", sep="\t", index=False, float_format="%.6g")
    reg.to_csv(f"{out}.regions.tsv", sep="\t", index=False, float_format="%.6g")
    plot(win, regions, out,
         f"{args.prefix}  ({is_male.sum()} M, {(~is_male).sum()} F; "
         f"{len(pos)} sites; {args.window // 1000} kb windows)", args.alpha)

    pd.set_option("display.width", 120)
    print(reg.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(f"\nwindows with male-female het difference at q < {args.alpha}: "
          f"{int((win['q_het'] < args.alpha).sum())} / {len(win)}")
    print(f"wrote {out}.windows.tsv, {out}.regions.tsv, {out}.pdf, {out}.png")


if __name__ == "__main__":
    main()

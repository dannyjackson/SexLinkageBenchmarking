#!/usr/bin/env python3
"""
Male-female FST and heterozygosity by sex along the chromosome, for one or many
1c / 1b outputs, plotted together on shared axes.

Inputs, per prefix (from 1c_recap_sample_vcf.py or 1b_null_msprime_vcf.py):
  <prefix>.vcf           genotypes (phase is ignored)
  <prefix>.samples.tsv   sample, sex (F/M)
  <prefix>.regions.bed   truth regions (OLD_SLR / NEW_INVERSION / RECOMBINING / SDR;
                         AUTOSOME from 1b)
  <prefix>.run.tsv       optional (1c): supplies T_since_fixation and INVERSION,
                         which are used to group and colour the outputs

Statistics, per dataset (one run) and non-overlapping window of --window bp:
  FST     Weir & Cockerham's (1984) theta between males and females, from
          genotypes (including observed heterozygosity), as the weighted
          estimate vcftools reports: sum(a) / sum(a + b + c) over the biallelic
          sites in the window.
  Het     per-individual heterozygosity = heterozygous genotypes / window length
          (per bp; monomorphic sites count), averaged across the run's males and
          across its females; dhet = male mean - female mean.
  Test    within-run test of male vs female het: Mann-Whitney U on the run's
          males vs females, with BH FDR across windows within the run (q_run).

Across runs, per group (time since fixation) and window:
  mean and 95% t confidence interval of FST, male het, female het and dhet;
  the median of the per-run -log10(q_run), with a distribution-free 95% CI
  for the median (order statistics; needs >= 6 runs);
  a PAIRED test of male vs female het: Wilcoxon signed-rank on the per-run
  differences (one pair per run), with Benjamini-Hochberg FDR across windows
  within each group.

Grouping and colours
  Each prefix is assigned to a group:
    "t = <T>"        1c output with the inversion (T = generations since fixation)
    "null t = <T>"   1c output with INVERSION=F
    "1b null"        1b output (no run.tsv)
  Groups with an inversion are shades of red, light for recent fixation and dark
  for old; nulls are black dashed lines. Each group is drawn as its mean across
  runs with a 95% CI band.

Outputs, in --outdir (e.g. ${PROJDIR}/output/plots):
  <name>.windows.tsv            every window of every run (prefix, group, replicate,
                                sites, FST, male het, female het, dhet, p_run, q_run)
  <name>.windows_by_group.tsv   per group and window: n runs, mean / lo / hi of each
                                statistic, median / lo / hi of per-run -log10(q),
                                paired p and q
  <name>.regions.tsv            the same per-run statistics for each truth region
  <name>.pdf / .png             four panels on a shared x axis: FST; male het; female
                                het (each mean + 95% CI band per group); per-run
                                -log10(q_run) as median + 95% CI band per group. Strata are marked by thin boundary lines
                                and a strip along the top of each panel (dark = old
                                stratum, light = new inversion); the SDR is dotted.
  <name>.summary.pdf / .png     sensitivity summary: region-level FST and male -
                                female het against time since fixation, one line per
                                region (new inversion, old stratum, PAR flanks), as
                                mean and 95% CI across runs. Dotted lines are the
                                95th percentile of the null runs for that region.
                                Regions are taken from the first dataset with a new
                                inversion and applied to every dataset, so nulls are
                                measured over the same coordinates.
  <name>.summary.tsv            per group and region: n, mean and 95% CI of FST and
                                of male - female het, the paired Wilcoxon p for male
                                vs female het, the null 95th percentile, and power
                                (the fraction of runs above it)
  <name>.summary_per_dataset.tsv   the region values for every run
  <name>.xy_identity.pdf / .png
                                single-male X-Y percent identity, as if one male's
                                assembled Y were aligned to his own X: 100 x (1 -
                                heterozygous sites / bp) for ONE male per run (the
                                first male, e.g. M0001). Left: along the chromosome,
                                median + 95% CI of the median across runs per group.
                                Right: by region against time since fixation.
                                Assumes SNPs only, a collinear Y and a perfect
                                assembly and alignment. Values are in
                                windows_by_group.tsv (xy_pid_*), summary.tsv
                                (xy_pid_*) and, per run, windows.tsv (xy_diffs,
                                xy_pid) and summary_per_dataset.tsv (xy_pid).

Multiallelic sites (rare with JC69 mutations) are skipped for FST, but still
count toward heterozygosity.

Examples:
  # all divergence times of replicate 1, plus its null
  python 1d_fst_het_by_sex.py --prefixes rep1_inv_t*.vcf rep1_null_t*.vcf \
      --outdir ${PROJDIR}/output/plots --name rep1

  # every replicate: one line per replicate, coloured by time since fixation
  python 1d_fst_het_by_sex.py --prefixes rep*_inv_t*.vcf \
      --outdir ${PROJDIR}/output/plots --name all_inv
"""
import argparse
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binom, false_discovery_control, mannwhitneyu, wilcoxon
from scipy.stats import t as t_dist


# ---------------------------------------------------------------- input
def read_samples(path):
    s = pd.read_csv(path, sep="\t", dtype=str)
    return dict(zip(s["sample"], s["sex"]))


def read_regions(path):
    return pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "label"])


def read_run(path):
    if not os.path.exists(path):
        return {}
    r = pd.read_csv(path, sep="\t")
    return r.iloc[0].to_dict()


def read_vcf(path):
    """Return (sample names, contig, length, positions [0-based], genotypes (sites, samples, 2))."""
    names, pos, gts = None, [], []
    contig, length = None, None
    with open(path) as f:
        for line in f:
            if line.startswith("##contig"):
                for kv in line.strip()[len("##contig=<"):-1].split(","):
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
            pos.append(int(fields[1]) - 1)
            gts.append([[int(a) for a in g.split(":")[0].replace("|", "/").split("/")]
                        for g in fields[9:]])
    g = np.array(gts, dtype=np.int16).reshape(len(pos), len(names), 2)
    return names, contig, length, np.array(pos, dtype=np.int64), g


# ---------------------------------------------------------------- statistics
def wc_components(g_m, g_f):
    """Per-site Weir & Cockerham (1984) variance components for two groups
    (males, females), as in vcftools --weir-fst-pop. Returns (a, a + b + c);
    the weighted FST of a set of sites is sum(a) / sum(a + b + c).
    NaN at non-biallelic sites."""
    biallelic = np.maximum(g_m.max(axis=(1, 2), initial=0), g_f.max(axis=(1, 2), initial=0)) <= 1
    r = 2.0
    n1, n2 = float(g_m.shape[1]), float(g_f.shape[1])           # individuals per group
    p1 = (g_m == 1).sum(axis=(1, 2)) / (2 * n1)                 # alt allele frequency
    p2 = (g_f == 1).sum(axis=(1, 2)) / (2 * n2)
    h1 = (g_m[:, :, 0] != g_m[:, :, 1]).mean(axis=1)            # observed heterozygosity
    h2 = (g_f[:, :, 0] != g_f[:, :, 1]).mean(axis=1)
    nbar = (n1 + n2) / r
    nc = (r * nbar - (n1 ** 2 + n2 ** 2) / (r * nbar)) / (r - 1)
    pbar = (n1 * p1 + n2 * p2) / (r * nbar)
    s2 = (n1 * (p1 - pbar) ** 2 + n2 * (p2 - pbar) ** 2) / ((r - 1) * nbar)
    hbar = (n1 * h1 + n2 * h2) / (r * nbar)
    pq = pbar * (1 - pbar)
    a = nbar / nc * (s2 - (pq - (r - 1) / r * s2 - hbar / 4) / (nbar - 1))
    b = nbar / (nbar - 1) * (pq - (r - 1) / r * s2 - (2 * nbar - 1) / (4 * nbar) * hbar)
    c = hbar / 2
    num, den = a, a + b + c
    num[~biallelic] = np.nan
    den[~biallelic] = np.nan
    return num, den


def ci95(v):
    """Mean and 95% t confidence interval across runs."""
    v = np.asarray(v, dtype=float)
    v = v[~np.isnan(v)]
    n = len(v)
    if n == 0:
        return np.nan, np.nan, np.nan, 0
    m = v.mean()
    if n < 2:
        return m, np.nan, np.nan, n
    h = t_dist.ppf(0.975, n - 1) * v.std(ddof=1) / np.sqrt(n)
    return m, m - h, m + h, n


def within_run_p(hm, hf):
    """Mann-Whitney U test of male vs female per-individual het within one run."""
    if len(hm) < 2 or len(hf) < 2:
        return np.nan
    if np.all(np.concatenate([hm, hf]) == hm[0]):
        return np.nan
    return mannwhitneyu(hm, hf, alternative="two-sided").pvalue


def median_ci95(v):
    """Median and distribution-free 95% CI of the median (order statistics)."""
    v = np.asarray(v, dtype=float)
    v = np.sort(v[~np.isnan(v)])
    n = len(v)
    if n == 0:
        return np.nan, np.nan, np.nan
    if n < 6:                                   # too few runs for a 95% CI
        return np.median(v), np.nan, np.nan
    j = max(int(binom.ppf(0.025, n, 0.5)), 1)   # 1-based rank of the lower bound
    return np.median(v), v[j - 1], v[n - j]


def paired_p(d):
    """Wilcoxon signed-rank test that the within-run differences (male - female)
    are centred on zero. Each run contributes one pair."""
    d = np.asarray(d, dtype=float)
    d = d[~np.isnan(d)]
    if len(d) < 2 or np.all(d == 0):
        return np.nan
    return wilcoxon(d, zero_method="wilcox", alternative="two-sided").pvalue


def window_stats(pos, num, den, het, is_male, focal, wsize, length):
    rows = []
    win_idx = pos // wsize
    for w, start in enumerate(range(0, length, wsize)):
        end = min(start + wsize, length)
        sel = win_idx == w
        sd = np.nansum(den[sel])
        h = het[sel].sum(axis=0) / (end - start)
        hm, hf = h[is_male], h[~is_male]
        rows.append(dict(start=start, end=end, mid=(start + end) / 2, n_sites=int(sel.sum()),
                         fst=np.nansum(num[sel]) / sd if sd > 0 else np.nan,
                         het_male=hm.mean(), het_female=hf.mean(),
                         dhet=hm.mean() - hf.mean(),
                         xy_diffs=int(het[sel, focal].sum()),
                         xy_pid=100.0 * (1.0 - het[sel, focal].sum() / (end - start)),
                         p_run=within_run_p(hm, hf) if sel.any() else np.nan))
    df = pd.DataFrame(rows)
    # BH across windows within this run
    ok = df["p_run"].notna()
    df["q_run"] = np.nan
    if ok.any():
        df.loc[ok, "q_run"] = false_discovery_control(df.loc[ok, "p_run"].to_numpy(), method="bh")
    return df


def region_stats(pos, num, den, het, is_male, regions):
    rows = []
    for r in regions.itertuples():
        if r.label == "SDR":
            continue
        sel = (pos >= r.start) & (pos < r.end)
        sd = np.nansum(den[sel])
        h = het[sel].sum(axis=0) / (r.end - r.start)
        hm, hf = h[is_male], h[~is_male]
        rows.append(dict(label=r.label, start=r.start, end=r.end, n_sites=int(sel.sum()),
                         fst=np.nansum(num[sel]) / sd if sd > 0 else np.nan,
                         het_male=hm.mean(), het_female=hf.mean(),
                         dhet=hm.mean() - hf.mean()))
    return pd.DataFrame(rows)


def analyse(prefix, wsize):
    names, contig, length, pos, g = read_vcf(f"{prefix}.vcf")
    sexes = read_samples(f"{prefix}.samples.tsv")
    regions = read_regions(f"{prefix}.regions.bed")
    run = read_run(f"{prefix}.run.tsv")
    if length is None:
        length = int(regions["end"].max())
    is_male = np.array([sexes[n] == "M" for n in names])
    if is_male.sum() < 2 or (~is_male).sum() < 2:
        raise SystemExit(f"{prefix}: need at least 2 males and 2 females")

    het = g[:, :, 0] != g[:, :, 1]
    num, den = wc_components(g[:, is_male], g[:, ~is_male])
    # one male per run for X-Y identity: the first male by name (e.g. M0001)
    male_names = sorted(n for n, m in zip(names, is_male) if m)
    focal = names.index(male_names[0])
    win = window_stats(pos, num, den, het, is_male, focal, wsize, length)
    reg = region_stats(pos, num, den, het, is_male, regions)

    # group label and sort key
    if run:
        t = int(run["T_since_fixation"])
        inv = str(run["INVERSION"]).strip().upper() in ("T", "TRUE", "1")
        group, key, is_null = (f"t = {t}", t, False) if inv else (f"null t = {t}", t, True)
    else:
        group, key, is_null = "1b null", -1, True

    base = os.path.basename(prefix)
    rep = re.match(r"^rep(\d+)_", base)
    for df in (win, reg):
        df.insert(0, "prefix", base)
        df.insert(1, "group", group)
        df.insert(2, "replicate", int(rep.group(1)) if rep else np.nan)
    win.insert(3, "chrom", contig)
    win.insert(4, "focal_male", names[focal])
    return dict(prefix=base, group=group, key=key, is_null=is_null,
                win=win, reg=reg, regions=regions, n_m=int(is_male.sum()),
                n_f=int((~is_male).sum()), length=length,
                rep=int(rep.group(1)) if rep else np.nan,
                focal_male=names[focal],
                arrays=(pos, num, den, het, is_male, focal))


# ---------------------------------------------------------------- across runs
WIN_STATS = ("fst", "het_male", "het_female", "dhet")


def group_windows(allwin):
    """Per group and window: mean and 95% CI across runs for each statistic, and
    a paired Wilcoxon signed-rank test of male vs female het (one pair per run),
    with BH FDR across windows within each group."""
    rows = []
    for (g, mid), d in allwin.groupby(["group", "mid"], sort=False):
        row = dict(group=g, start=d["start"].iloc[0], end=d["end"].iloc[0], mid=mid,
                   n_runs=d["prefix"].nunique(), mean_sites=d["n_sites"].mean())
        for st in WIN_STATS:
            m, lo, hi, _ = ci95(d[st])
            row[f"{st}_mean"], row[f"{st}_lo"], row[f"{st}_hi"] = m, lo, hi
        nlq = -np.log10(d["q_run"].clip(lower=1e-300))
        row["nlq_run_median"], row["nlq_run_lo"], row["nlq_run_hi"] = median_ci95(nlq)
        row["xy_pid_median"], row["xy_pid_lo"], row["xy_pid_hi"] = median_ci95(d["xy_pid"])
        row["p_paired"] = paired_p(d["dhet"])
        rows.append(row)
    gw = pd.DataFrame(rows)
    gw["q_paired"] = np.nan
    for g, d in gw.groupby("group", sort=False):
        ok = d["p_paired"].notna()
        if ok.any():
            gw.loc[d.index[ok], "q_paired"] = false_discovery_control(
                d.loc[ok, "p_paired"].to_numpy(), method="bh")
    return gw


# ---------------------------------------------------------------- plot
# Strata are marked by thin boundary lines and a narrow strip along the top of
# each panel, so they don't sit behind the data.
SHADE = {"OLD_SLR": ("0.35", "old stratum (since T0)"),
         "NEW_INVERSION": ("0.75", "new inversion (stratum 2)")}


def group_colours(results):
    groups = {}
    for r in results:
        groups.setdefault(r["group"], (r["is_null"], r["key"]))
    inv = sorted([g for g, (n, _) in groups.items() if not n], key=lambda g: groups[g][1])
    nul = sorted([g for g, (n, _) in groups.items() if n], key=lambda g: groups[g][1])
    # one sequential hue, light red (recent fixation) -> dark red (old); nulls black
    cmap = plt.get_cmap("Reds")
    lo, hi = 0.35, 0.95
    col = {g: cmap(lo + (hi - lo) * i / max(1, len(inv) - 1)) for i, g in enumerate(inv)}
    col.update({g: "black" for g in nul})
    return inv + nul, col


def plot(results, gw, out, alpha, wsize):
    order, col = group_colours(results)
    regions = results[0]["regions"]

    fig, ax = plt.subplots(4, 1, figsize=(11, 10), sharex=True,
                           gridspec_kw=dict(height_ratios=[1, 1, 1, 0.8]))
    for a in ax:
        for r in regions[regions["label"].isin(list(SHADE))].itertuples():
            a.axvspan(r.start / 1e6, r.end / 1e6, ymin=0.965, ymax=1.0,
                      color=SHADE[r.label][0], zorder=0, lw=0)
            for x in (r.start, r.end):
                a.axvline(x / 1e6, color="0.75", ls="-", lw=0.6, zorder=0)
        for r in regions[regions["label"] == "SDR"].itertuples():
            a.axvline(r.start / 1e6, color="0.55", ls=":", lw=0.8, zorder=0)

    panels = [("fst", 1.0, "Weir & Cockerham $F_{ST}$\nmales vs females"),
              ("het_male", 1e3, "male heterozygosity\n(per kb)"),
              ("het_female", 1e3, "female heterozygosity\n(per kb)")]
    null_groups = {r["group"] for r in results if r["is_null"]}
    for g in order:
        d = gw[gw["group"] == g].sort_values("mid")
        x = d["mid"] / 1e6
        ls = "--" if g in null_groups else "-"
        n = int(d["n_runs"].max())
        for i, (stat, scale, _) in enumerate(panels):
            ax[i].fill_between(x, d[f"{stat}_lo"] * scale, d[f"{stat}_hi"] * scale,
                               color=col[g], alpha=0.18, lw=0)
            ax[i].plot(x, d[f"{stat}_mean"] * scale, color=col[g], lw=1.5, ls=ls,
                       label=f"{g} (n={n} runs)" if i == 0 else None)
        ax[3].fill_between(x, d["nlq_run_lo"], d["nlq_run_hi"], color=col[g], alpha=0.18, lw=0)
        ax[3].plot(x, d["nlq_run_median"], color=col[g], lw=1.4, ls=ls)

    for i, (_, _, lab) in enumerate(panels):
        ax[i].set_ylabel(lab)
    ax[0].axhline(0, color="0.6", lw=0.6)
    # shared y range for the two het panels so males and females compare directly
    lo = min(ax[1].get_ylim()[0], ax[2].get_ylim()[0])
    hi = max(ax[1].get_ylim()[1], ax[2].get_ylim()[1])
    ax[1].set_ylim(lo, hi)
    ax[2].set_ylim(lo, hi)
    ax[3].axhline(-np.log10(alpha), color="k", ls="--", lw=0.8)
    # headroom so the stratum strip along the top never overlaps the data
    for a in ax:
        y0, y1 = a.get_ylim()
        a.set_ylim(y0, y1 + 0.08 * (y1 - y0))
    ax[3].set_ylabel("het M vs F within run\n$-\\log_{10}(q)$: median, 95% CI")
    ax[3].set_xlabel("position (Mb)")

    leg1 = ax[0].legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0),
                        fontsize=8, title="group (runs); band = 95% CI", title_fontsize=8)
    ax[0].add_artist(leg1)
    handles = [plt.Rectangle((0, 0), 1, 1, color=SHADE[l][0], label=SHADE[l][1])
               for l in dict.fromkeys(regions["label"]) if l in SHADE]
    if (regions["label"] == "SDR").any():
        handles.append(plt.Line2D([], [], color="0.55", ls=":", label="SDR"))
    if handles:
        ax[1].legend(handles=handles, frameon=False, loc="upper left",
                     bbox_to_anchor=(1.01, 1.0), fontsize=8)

    r0 = results[0]
    fig.suptitle(f"{os.path.basename(out)}: {len(results)} dataset(s); "
                 f"{r0['n_m']} M, {r0['n_f']} F per dataset; {wsize // 1000} kb windows")
    fig.tight_layout()
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)



# ---------------------------------------------------------------- sensitivity summary
REGION_COL = {"NEW_INVERSION": "#d95f02", "OLD_SLR": "0.15", "PAR (flanks)": "#1f78b4"}


def fixed_intervals(results):
    """Truth intervals taken from the first dataset with a new inversion. They are
    applied to EVERY dataset, so nulls are measured over the same coordinates."""
    src = next((r for r in results if (r["regions"]["label"] == "NEW_INVERSION").any()),
               results[0])
    reg = src["regions"]
    iv = []
    for r in reg.itertuples():
        if r.label in ("OLD_SLR", "NEW_INVERSION"):
            iv.append((r.label, r.start, r.end))
        elif r.label in ("RECOMBINING", "AUTOSOME"):
            iv.append(("PAR (flanks)", r.start, r.end))
    return iv


def summary_stats(results, intervals):
    """Region-level FST and male - female het for every dataset, over fixed intervals."""
    rows = []
    for res in results:
        pos, num, den, het, is_male, focal = res["arrays"]
        for label in dict.fromkeys(l for l, _, _ in intervals):
            sel = np.zeros(len(pos), dtype=bool)
            span = 0
            for l, a, b in intervals:
                if l == label:
                    sel |= (pos >= a) & (pos < b)
                    span += b - a
            sd = np.nansum(den[sel])
            h = het[sel].sum(axis=0) / span
            rows.append(dict(prefix=res["prefix"], group=res["group"], key=res["key"],
                             is_null=res["is_null"], replicate=res["rep"], region=label,
                             fst=np.nansum(num[sel]) / sd if sd > 0 else np.nan,
                             dhet_per_kb=(h[is_male].mean() - h[~is_male].mean()) * 1e3,
                             xy_pid=100.0 * (1.0 - h[focal]),
                             focal_male=res["focal_male"]))
    return pd.DataFrame(rows)


def summarise(per):
    """Per group and region: n runs, mean and 95% CI across runs of FST and of
    male - female het, and a paired Wilcoxon signed-rank test of male vs female het
    (one pair per run). Where nulls exist, also the fraction of runs above the 95th
    percentile of the pooled nulls for the same region (power at a 5%
    false-positive rate)."""
    out = []
    nulls = per[per["is_null"]]
    for (g, region), d in per.groupby(["group", "region"], sort=False):
        row = dict(group=g, key=d["key"].iloc[0], is_null=d["is_null"].iloc[0],
                   region=region, n=len(d))
        for stat in ("fst", "dhet_per_kb"):
            v = d[stat].dropna()
            row[f"{stat}_mean"], row[f"{stat}_lo"], row[f"{stat}_hi"], _ = ci95(v)
            nv = nulls.loc[nulls["region"] == region, stat].dropna()
            if len(nv) and not row["is_null"]:
                thr = np.quantile(nv, 0.95)
                row[f"{stat}_null95"] = thr
                row[f"{stat}_power"] = (v > thr).mean()
            else:
                row[f"{stat}_null95"] = np.nan
                row[f"{stat}_power"] = np.nan
        row["dhet_p_paired"] = paired_p(d["dhet_per_kb"])
        row["xy_pid_median"], row["xy_pid_lo"], row["xy_pid_hi"] = median_ci95(d["xy_pid"])
        out.append(row)
    return pd.DataFrame(out)


def plot_summary(per, summ, out):
    groups = (summ[["group", "key", "is_null"]].drop_duplicates()
              .sort_values(["is_null", "key"], ascending=[False, True]))
    order = list(groups["group"])
    xpos = {g: i for i, g in enumerate(order)}
    regions = [r for r in REGION_COL if r in set(per["region"])]
    offs = dict(zip(regions, np.linspace(-0.15, 0.15, len(regions))))

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    stats = [("fst", "region $F_{ST}$ (males vs females)"),
             ("dhet_per_kb", "male $-$ female heterozygosity (per kb)")]
    for a, (stat, lab) in zip(ax, stats):
        n_null = int(groups["is_null"].sum())
        if n_null:
            a.axvspan(-0.5, n_null - 0.5, color="0.93", zorder=0, lw=0)
        for region in regions:
            c = REGION_COL[region]
            m = summ[summ["region"] == region].set_index("group").reindex(order)
            xm = np.arange(len(order)) + offs[region]
            yerr = np.vstack([m[f"{stat}_mean"] - m[f"{stat}_lo"],
                              m[f"{stat}_hi"] - m[f"{stat}_mean"]])
            a.errorbar(xm, m[f"{stat}_mean"], yerr=yerr, color=c, lw=1.6,
                       marker="o", ms=5, capsize=3, zorder=3, label=region)
            # null 95th percentile for this region: the detection threshold
            thr = m[f"{stat}_null95"].dropna()
            if len(thr):
                a.axhline(thr.iloc[0], color=c, ls=":", lw=1, zorder=1)
        a.axhline(0, color="0.6", lw=0.6, zorder=1)
        a.set_xticks(range(len(order)))
        a.set_xticklabels(order, rotation=30, ha="right")
        a.set_xlabel("generations since fixation of the inversion")
        a.set_ylabel(lab)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=9, loc="lower center", ncol=len(l),
               bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("Sensitivity by region: mean and 95% CI across runs; "
                 "dotted = 95th percentile of nulls (same coordinates)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------- X-Y identity
def plot_xy_identity(results, gw, summ, out, wsize):
    """Single-male X-Y percent identity: chromosome-wide (median + 95% CI of the
    median across runs, per group) and by region against time since fixation."""
    order, col = group_colours(results)
    regions = results[0]["regions"]
    null_groups = {r["group"] for r in results if r["is_null"]}

    fig = plt.figure(figsize=(14, 4.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.3, 1])
    a = fig.add_subplot(gs[0])
    b = fig.add_subplot(gs[1])

    for r in regions[regions["label"].isin(list(SHADE))].itertuples():
        a.axvspan(r.start / 1e6, r.end / 1e6, ymin=0.965, ymax=1.0,
                  color=SHADE[r.label][0], zorder=0, lw=0)
        for x in (r.start, r.end):
            a.axvline(x / 1e6, color="0.75", lw=0.6, zorder=0)
    for r in regions[regions["label"] == "SDR"].itertuples():
        a.axvline(r.start / 1e6, color="0.55", ls=":", lw=0.8, zorder=0)

    for g in order:
        d = gw[gw["group"] == g].sort_values("mid")
        x = d["mid"] / 1e6
        ls = "--" if g in null_groups else "-"
        a.fill_between(x, d["xy_pid_lo"], d["xy_pid_hi"], color=col[g], alpha=0.18, lw=0)
        a.plot(x, d["xy_pid_median"], color=col[g], lw=1.5, ls=ls,
               label=f"{g} (n={int(d['n_runs'].max())} runs)")
    y0, y1 = a.get_ylim()
    a.set_ylim(y0, y1 + 0.08 * (y1 - y0))
    a.set_ylabel("X$-$Y identity (%), one male per run")
    a.set_xlabel("position (Mb)")
    a.ticklabel_format(axis="y", useOffset=False)
    a.legend(frameon=False, fontsize=8, loc="lower left",
             title="median; band = 95% CI", title_fontsize=8)

    # region summary
    groups = (summ[["group", "key", "is_null"]].drop_duplicates()
              .sort_values(["is_null", "key"], ascending=[False, True]))
    gorder = list(groups["group"])
    regs = [r for r in REGION_COL if r in set(summ["region"])]
    offs = dict(zip(regs, np.linspace(-0.15, 0.15, len(regs))))
    n_null = int(groups["is_null"].sum())
    if n_null:
        b.axvspan(-0.5, n_null - 0.5, color="0.93", zorder=0, lw=0)
    for region in regs:
        m = summ[summ["region"] == region].set_index("group").reindex(gorder)
        xm = np.arange(len(gorder)) + offs[region]
        yerr = np.vstack([m["xy_pid_median"] - m["xy_pid_lo"], m["xy_pid_hi"] - m["xy_pid_median"]])
        b.errorbar(xm, m["xy_pid_median"], yerr=yerr, color=REGION_COL[region], lw=1.6,
                   marker="o", ms=5, capsize=3, label=region)
    b.set_xticks(range(len(gorder)))
    b.set_xticklabels(gorder, rotation=30, ha="right")
    b.set_xlabel("generations since fixation")
    b.set_ylabel("region X$-$Y identity (%)")
    b.ticklabel_format(axis="y", useOffset=False)
    b.legend(frameon=False, fontsize=8)

    fig.suptitle(f"Single-male X$-$Y identity (as aligning one male's Y to his own X); "
                 f"{wsize // 1000} kb windows", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefixes", nargs="+", required=True,
                    help="prefixes or .vcf paths (shell globs are fine)")
    ap.add_argument("--outdir", required=True, help="directory for plots and tables")
    ap.add_argument("--name", default="fst_het", help="output file name stem")
    ap.add_argument("--window", type=int, default=10000, help="window size (bp)")
    ap.add_argument("--alpha", type=float, default=0.05, help="FDR threshold drawn on the plot")
    args = ap.parse_args()

    prefixes = []
    for p in args.prefixes:
        p = re.sub(r"\.vcf$", "", p)
        if os.path.exists(f"{p}.vcf"):
            prefixes.append(p)
        else:
            # usually an unexpanded shell glob that matched nothing
            print(f"WARNING: no file {p}.vcf; skipping")
    prefixes = sorted(dict.fromkeys(prefixes))
    if not prefixes:
        raise SystemExit("no input VCFs found")
    results = [analyse(p, args.window) for p in prefixes]

    lengths = {r["length"] for r in results}
    if len(lengths) > 1:
        raise SystemExit(f"datasets have different chromosome lengths: {sorted(lengths)}")
    layouts = {tuple(r["regions"].query("label in @SHADE.keys()")[["start", "end"]]
                     .itertuples(index=False)) for r in results if not r["is_null"]}
    if len(layouts) > 1:
        print("WARNING: inversion/old-block coordinates differ between datasets; "
              "stratum markers use the first dataset's regions")

    os.makedirs(args.outdir, exist_ok=True)
    out = os.path.join(args.outdir, args.name)
    pd.concat([r["win"] for r in results]).to_csv(f"{out}.windows.tsv", sep="\t",
                                                   index=False, float_format="%.6g")
    reg = pd.concat([r["reg"] for r in results])
    reg.to_csv(f"{out}.regions.tsv", sep="\t", index=False, float_format="%.6g")
    gw = group_windows(pd.concat([r["win"] for r in results]))
    gw.to_csv(f"{out}.windows_by_group.tsv", sep="\t", index=False, float_format="%.6g")
    plot(results, gw, out, args.alpha, args.window)

    # sensitivity summary (separate figure)
    per = summary_stats(results, fixed_intervals(results))
    summ = summarise(per)
    per.drop(columns=["key"]).to_csv(f"{out}.summary_per_dataset.tsv", sep="\t",
                                      index=False, float_format="%.6g")
    summ.drop(columns=["key"]).to_csv(f"{out}.summary.tsv", sep="\t", index=False,
                                       float_format="%.6g")
    plot_summary(per, summ, f"{out}.summary")
    plot_xy_identity(results, gw, summ, f"{out}.xy_identity", args.window)
    n_null = per.loc[per["is_null"], "prefix"].nunique()
    if 0 < n_null < 20:
        print(f"WARNING: only {n_null} null dataset(s); the null 95th percentile and power "
              "are unreliable below ~20 nulls")

    summary = (reg.groupby(["group", "label"], sort=False)
                  [["fst", "het_male", "het_female", "dhet"]].mean())
    pd.set_option("display.width", 140)
    print(summary.to_string(float_format=lambda v: f"{v:.4g}"))
    cols = ["group", "region", "n", "fst_mean", "fst_lo", "fst_hi", "fst_power",
            "dhet_per_kb_mean", "dhet_per_kb_lo", "dhet_per_kb_hi", "dhet_p_paired",
            "dhet_per_kb_power"]
    print("\nsensitivity summary (mean, 95% CI across runs; dhet_p_paired = paired Wilcoxon of "
          "M vs F het within runs;\npower = fraction of runs above the null 95th percentile):")
    print(summ[cols].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    xy = summ[["group", "region", "n", "xy_pid_median", "xy_pid_lo", "xy_pid_hi"]]
    print("\nsingle-male X-Y identity (%), median and 95% CI across runs:")
    print(xy.to_string(index=False, float_format=lambda v: f"{v:.5f}"))
    print(f"\nwrote {out}.xy_identity.pdf/.png")
    print(f"wrote {out}.windows.tsv, {out}.windows_by_group.tsv, {out}.regions.tsv, {out}.pdf/.png, "
          f"{out}.summary.tsv, {out}.summary_per_dataset.tsv, {out}.summary.pdf/.png")


if __name__ == "__main__":
    main()

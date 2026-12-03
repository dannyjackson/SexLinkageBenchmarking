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

Statistics, in non-overlapping windows of --window bp:
  FST     Hudson's estimator between males and females (Bhatia et al. 2013),
          as a ratio of averages: sum(numerator) / sum(denominator) over the
          biallelic sites in the window.
  Het     per-individual heterozygosity = heterozygous genotypes / window length
          (per bp; monomorphic sites count). Reported as the mean across males
          and across females.
  Test    two-sided Mann-Whitney U test of male vs female per-individual
          heterozygosity in each window, with Benjamini-Hochberg FDR correction
          across windows. The same test is run on each truth region as a whole.

Grouping and colours
  Each prefix is assigned to a group:
    "t = <T>"        1c output with the inversion (T = generations since fixation)
    "null t = <T>"   1c output with INVERSION=F
    "1b null"        1b output (no run.tsv)
  Groups with an inversion are shades of red, light for recent fixation and
  dark for old; nulls are black dashed lines. When a group has several replicates, each replicate is drawn
  as a thin line and the group mean as a thick line.

Outputs, in --outdir (e.g. ${PROJDIR}/output/plots):
  <name>.windows.tsv   every window of every prefix, with prefix and group columns
  <name>.regions.tsv   whole-region statistics for every prefix
  <name>.pdf / .png    four panels on shared x axes: FST; male het; female het;
                       -log10(q) of the het test (group mean). Strata are marked by
                       thin boundary lines and a strip along the top of each
                       panel (dark = old stratum, light = new inversion); the
                       SDR is dotted.

  <name>.summary.pdf / .png
                       sensitivity summary: region-level FST and male - female
                       heterozygosity against time since fixation, one line per
                       region (new inversion, old stratum, PAR flanks). Points are
                       replicates, bars are mean +/- SE, and dotted lines are the
                       95th percentile of the null datasets for that region.
                       Regions are taken from the first dataset with a new
                       inversion and applied to every dataset, so nulls are
                       measured over the same coordinates.
  <name>.summary.tsv   per group and region: n, mean and SE of FST and of male -
                       female het, the null 95th percentile, and power (the
                       fraction of replicates above it)
  <name>.summary_per_dataset.tsv   the region values for every dataset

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
from scipy.stats import false_discovery_control, mannwhitneyu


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
def hudson_components(g_m, g_f):
    """Per-site Hudson FST numerator and denominator; NaN at non-biallelic sites."""
    biallelic = np.maximum(g_m.max(axis=(1, 2), initial=0), g_f.max(axis=(1, 2), initial=0)) <= 1
    n1, n2 = 2 * g_m.shape[1], 2 * g_f.shape[1]
    p1 = (g_m == 1).sum(axis=(1, 2)) / n1
    p2 = (g_f == 1).sum(axis=(1, 2)) / n2
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    num[~biallelic] = np.nan
    den[~biallelic] = np.nan
    return num, den


def mw_p(hm, hf):
    if np.all(hm == hm[0]) and np.all(hf == hf[0]) and hm[0] == hf[0]:
        return np.nan
    return mannwhitneyu(hm, hf, alternative="two-sided").pvalue


def window_stats(pos, num, den, het, is_male, wsize, length):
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
                         het_ratio_m_f=hm.mean() / hf.mean() if hf.mean() > 0 else np.nan,
                         p_het=mw_p(hm, hf) if sel.any() else np.nan))
    df = pd.DataFrame(rows)
    ok = df["p_het"].notna()
    df["q_het"] = np.nan
    if ok.any():
        df.loc[ok, "q_het"] = false_discovery_control(df.loc[ok, "p_het"].to_numpy(), method="bh")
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
                         het_ratio_m_f=hm.mean() / hf.mean() if hf.mean() > 0 else np.nan,
                         p_het=mw_p(hm, hf) if sel.any() else np.nan))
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
    num, den = hudson_components(g[:, is_male], g[:, ~is_male])
    win = window_stats(pos, num, den, het, is_male, wsize, length)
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
    return dict(prefix=base, group=group, key=key, is_null=is_null,
                win=win, reg=reg, regions=regions, n_m=int(is_male.sum()),
                n_f=int((~is_male).sum()), length=length,
                rep=int(rep.group(1)) if rep else np.nan,
                arrays=(pos, num, den, het, is_male))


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


def plot(results, out, alpha, wsize):
    order, col = group_colours(results)
    regions = results[0]["regions"]
    allwin = pd.concat([r["win"] for r in results])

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

    panels = [("fst", 1.0, "Hudson $F_{ST}$\nmales vs females"),
              ("het_male", 1e3, "male heterozygosity\n(per kb)"),
              ("het_female", 1e3, "female heterozygosity\n(per kb)")]
    null_groups = {r["group"] for r in results if r["is_null"]}
    for g in order:
        sub = allwin[allwin["group"] == g]
        reps = sub["prefix"].unique()
        ls = "--" if g in null_groups else "-"
        for i, (stat, scale, _) in enumerate(panels):
            if len(reps) > 1:
                for p in reps:
                    d = sub[sub["prefix"] == p]
                    ax[i].plot(d["mid"] / 1e6, d[stat] * scale, color=col[g], lw=0.5, alpha=0.25)
            m = sub.groupby("mid")[stat].mean() * scale
            ax[i].plot(m.index / 1e6, m.values, color=col[g], lw=1.6, ls=ls,
                       label=f"{g} (n={len(reps)})" if i == 0 else None)
        nlq = (-np.log10(sub["q_het"].clip(lower=1e-300))).groupby(sub["mid"]).mean()
        ax[3].plot(nlq.index / 1e6, nlq.values, color=col[g], lw=1.4, ls=ls)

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
    ax[3].set_ylabel("het M vs F\nmean $-\\log_{10}(q)$")
    ax[3].set_xlabel("position (Mb)")

    leg1 = ax[0].legend(frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0),
                        fontsize=8, title="group (replicates)", title_fontsize=8)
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
        pos, num, den, het, is_male = res["arrays"]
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
                             dhet_per_kb=(h[is_male].mean() - h[~is_male].mean()) * 1e3))
    return pd.DataFrame(rows)


def summarise(per):
    """Mean, SE and n per group and region. Where nulls exist, also the fraction of
    replicates above the 95th percentile of the pooled nulls for the same region
    (power at a 5% false-positive rate)."""
    out = []
    nulls = per[per["is_null"]]
    for (g, region), d in per.groupby(["group", "region"], sort=False):
        row = dict(group=g, key=d["key"].iloc[0], is_null=d["is_null"].iloc[0],
                   region=region, n=len(d))
        for stat in ("fst", "dhet_per_kb"):
            v = d[stat].dropna()
            row[f"{stat}_mean"] = v.mean()
            row[f"{stat}_se"] = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
            nv = nulls.loc[nulls["region"] == region, stat].dropna()
            if len(nv) and not row["is_null"]:
                thr = np.quantile(nv, 0.95)
                row[f"{stat}_null95"] = thr
                row[f"{stat}_power"] = (v > thr).mean()
            else:
                row[f"{stat}_null95"] = np.nan
                row[f"{stat}_power"] = np.nan
        out.append(row)
    return pd.DataFrame(out)


def plot_summary(per, summ, out):
    groups = (summ[["group", "key", "is_null"]].drop_duplicates()
              .sort_values(["is_null", "key"], ascending=[False, True]))
    order = list(groups["group"])
    xpos = {g: i for i, g in enumerate(order)}
    regions = [r for r in REGION_COL if r in set(per["region"])]
    offs = dict(zip(regions, np.linspace(-0.18, 0.18, len(regions))))
    rng = np.random.default_rng(0)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    stats = [("fst", "region $F_{ST}$ (males vs females)"),
             ("dhet_per_kb", "male $-$ female heterozygosity (per kb)")]
    for a, (stat, lab) in zip(ax, stats):
        n_null = int(groups["is_null"].sum())
        if n_null:
            a.axvspan(-0.5, n_null - 0.5, color="0.93", zorder=0, lw=0)
        for region in regions:
            c = REGION_COL[region]
            d = per[per["region"] == region]
            x = d["group"].map(xpos) + offs[region]
            a.scatter(x + rng.uniform(-0.04, 0.04, len(d)), d[stat], s=10, color=c,
                      alpha=0.35, lw=0, zorder=2)
            m = summ[summ["region"] == region].set_index("group").reindex(order)
            xm = np.arange(len(order)) + offs[region]
            a.errorbar(xm, m[f"{stat}_mean"], yerr=m[f"{stat}_se"], color=c, lw=1.6,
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
    fig.suptitle("Sensitivity by region: points = replicates; bars = mean $\\pm$ SE; "
                 "dotted = 95th percentile of nulls (same coordinates)", fontsize=10)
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
              "shading uses the first dataset's regions")

    os.makedirs(args.outdir, exist_ok=True)
    out = os.path.join(args.outdir, args.name)
    pd.concat([r["win"] for r in results]).to_csv(f"{out}.windows.tsv", sep="\t",
                                                   index=False, float_format="%.6g")
    reg = pd.concat([r["reg"] for r in results])
    reg.to_csv(f"{out}.regions.tsv", sep="\t", index=False, float_format="%.6g")
    plot(results, out, args.alpha, args.window)

    # sensitivity summary (separate figure)
    per = summary_stats(results, fixed_intervals(results))
    summ = summarise(per)
    per.drop(columns=["key"]).to_csv(f"{out}.summary_per_dataset.tsv", sep="\t",
                                      index=False, float_format="%.6g")
    summ.drop(columns=["key"]).to_csv(f"{out}.summary.tsv", sep="\t", index=False,
                                       float_format="%.6g")
    plot_summary(per, summ, f"{out}.summary")
    n_null = per.loc[per["is_null"], "prefix"].nunique()
    if 0 < n_null < 20:
        print(f"WARNING: only {n_null} null dataset(s); the null 95th percentile and power "
              "are unreliable below ~20 nulls")

    summary = (reg.groupby(["group", "label"], sort=False)
                  [["fst", "het_male", "het_female", "het_ratio_m_f"]].mean())
    pd.set_option("display.width", 140)
    print(summary.to_string(float_format=lambda v: f"{v:.4g}"))
    cols = ["group", "region", "n", "fst_mean", "fst_power", "dhet_per_kb_mean", "dhet_per_kb_power"]
    print("\nsensitivity summary (power = fraction of replicates above the null 95th percentile):")
    print(summ[cols].to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(f"\nwrote {out}.windows.tsv, {out}.regions.tsv, {out}.pdf/.png, "
          f"{out}.summary.tsv, {out}.summary_per_dataset.tsv, {out}.summary.pdf/.png")


if __name__ == "__main__":
    main()

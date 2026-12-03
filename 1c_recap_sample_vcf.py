#!/usr/bin/env python3
"""
Post-process one 1a_newly_sex_linked.slim output (untested draft).

1. Sample n females and n males alive at the output time.
2. Simplify to those individuals, keeping the T0 founders as roots.
3. Record which sampled males carry the inversion on their Y (the truth for
   benchmarking), then remove the inversion marker, the only SLiM mutation.
4. Recapitate: history before T0 (the SDR origin) is an ordinary autosomal
   coalescent.
5. Overlay neutral mutations over the whole history (per-GENERATION rate).
6. Write the VCF plus truth files:
     <prefix>.samples.tsv   sample, sex, inv_on_Y (males: 1/0; females: NA)
     <prefix>.regions.bed   SDR, inversion (sex-linked region), recombining flanks
     <prefix>.run.tsv       run metadata (generations since fixation, T1-to-fixation time, restarts)

Requires: tskit, msprime >= 1.3, pyslim >= 1.1 (SLiM 5 support).

Example:
  python 1c_recap_sample_vcf.py --trees rep1_inv_t1000.trees --n 20 \
      --mu 1.02e-8 --seed 1 --prefix rep1_inv_t1000
"""
import argparse

import msprime
import numpy as np
import pyslim
import tskit


def user_md(ts, key):
    """A value written by treeSeqOutput(metadata=...). Eidos values may come back as length-1 lists."""
    v = ts.metadata["SLiM"]["user_metadata"][key]
    return v[0] if isinstance(v, list) else v


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trees", required=True)
    ap.add_argument("--n", type=int, required=True, help="individuals sampled PER SEX")
    ap.add_argument("--mu", type=float, required=True,
                    help="neutral mutation rate per bp per GENERATION")
    ap.add_argument("--Ne", type=float, default=None,
                    help="ancestral Ne for recapitation (default: N from the SLiM run)")
    ap.add_argument("--recomb", type=float, default=None,
                    help="pre-T0 recombination rate (default: R from the SLiM run)")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--contig", default="chr1")
    ap.add_argument("--prefix", required=True)
    args = ap.parse_args()

    ts = tskit.load(args.trees)
    md = {k: user_md(ts, k) for k in ts.metadata["SLiM"]["user_metadata"]}
    Ne = args.Ne if args.Ne is not None else float(md["N"])
    recomb = args.recomb if args.recomb is not None else float(md["R"])
    L, sdr = int(md["L"]), int(md["SDR_POS"])
    inv_start, inv_end = int(md["INV_START"]), int(md["INV_END"])
    inversion = bool(md["INVERSION"])

    rng = np.random.default_rng(args.seed)

    # 1. Sample n females + n males alive at the output time
    alive = pyslim.individuals_alive_at(ts, 0)
    sex = np.array([ts.individual(i).metadata["sex"] for i in alive])
    fem = alive[sex == pyslim.INDIVIDUAL_TYPE_FEMALE]
    mal = alive[sex == pyslim.INDIVIDUAL_TYPE_MALE]
    if len(fem) < args.n or len(mal) < args.n:
        raise SystemExit(f"not enough individuals: {len(fem)} F, {len(mal)} M alive")
    keep = np.concatenate([rng.choice(fem, args.n, replace=False),
                           rng.choice(mal, args.n, replace=False)])
    # Node order within each individual: [maternal, paternal]. In males the paternal node is the Y.
    nodes = np.concatenate([ts.individual(i).nodes for i in keep]).astype(np.int32)

    # 2. Keep only lineages ancestral to the sample, plus the T0 founders
    ts = ts.simplify(samples=nodes, keep_input_roots=True)

    # 3. Truth: which sampled Ys carry the inversion marker (sample node order = nodes)
    inv_on_y = np.zeros(2 * args.n, dtype=bool)
    if inversion:
        for var in ts.variants():
            if int(var.site.position) == inv_start:
                carries = var.genotypes != 0
                inv_on_y = carries[1::2]          # paternal node of each individual
                break
    ts = ts.delete_sites(np.arange(ts.num_sites))  # drop the marker before overlaying mutations

    # 4. History before the SDR arose: autosomal coalescent
    ts = pyslim.recapitate(ts, ancestral_Ne=Ne, recombination_rate=recomb,
                           random_seed=args.seed)

    # 5. Neutral mutations over the whole history
    ts = msprime.sim_mutations(ts, rate=args.mu, model=msprime.JC69(),
                               discrete_genome=True, random_seed=args.seed)

    # 6. Outputs. Sample individuals are in sampled order: n females, then n males.
    samp_inds = []
    for u in ts.samples():
        i = ts.node(u).individual
        if not samp_inds or samp_inds[-1] != i:
            samp_inds.append(i)
    assert len(samp_inds) == 2 * args.n
    names = [f"F{k + 1:04d}" for k in range(args.n)] + [f"M{k + 1:04d}" for k in range(args.n)]

    with open(f"{args.prefix}.vcf", "w") as f:
        ts.write_vcf(f, individuals=samp_inds, individual_names=names,
                     contig_id=args.contig,
                     position_transform=lambda x: np.asarray(x, dtype=np.int64) + 1)

    with open(f"{args.prefix}.samples.tsv", "w") as f:
        f.write("sample\tsex\tinv_on_Y\n")
        for k, nm in enumerate(names):
            if nm[0] == "F":
                f.write(f"{nm}\tF\tNA\n")
            else:
                f.write(f"{nm}\tM\t{int(inv_on_y[k])}\n")

    # Truth regions (BED: 0-based, half-open):
    #   OLD_SLR        stratum 1, non-recombining since T0
    #   NEW_INVERSION  stratum 2, the newly sex-linked region (absent in null runs)
    #   RECOMBINING    flanks (PAR)
    #   SDR            the sex-determining position
    old_start, old_end = int(md["OLD_START"]), int(md["OLD_END"])
    with open(f"{args.prefix}.regions.bed", "w") as f:
        f.write(f"{args.contig}\t0\t{old_start}\tRECOMBINING\n")
        f.write(f"{args.contig}\t{old_start}\t{old_end + 1}\tOLD_SLR\n")
        if inversion:
            f.write(f"{args.contig}\t{inv_start}\t{inv_end + 1}\tNEW_INVERSION\n")
            f.write(f"{args.contig}\t{inv_end + 1}\t{L}\tRECOMBINING\n")
        else:
            f.write(f"{args.contig}\t{old_end + 1}\t{L}\tRECOMBINING\n")
        f.write(f"{args.contig}\t{sdr}\t{sdr + 1}\tSDR\n")

    with open(f"{args.prefix}.run.tsv", "w") as f:
        keys = sorted(md)
        f.write("\t".join(keys) + "\n" + "\t".join(str(md[k]) for k in keys) + "\n")

    print(f"{args.prefix}: sites={ts.num_sites} trees={ts.num_trees} "
          f"inversion={inversion} t_since_fixation={md['T_since_fixation']} "
          f"fix_gens_after_T1={md['FIX_GENS_AFTER_T1']} "
          f"sampled_Y_with_inv={int(inv_on_y[args.n:].sum())}/{args.n}")
    if inversion and inv_on_y[args.n:].sum() != args.n:
        raise SystemExit("ERROR: a sampled male lacks the inversion, but it should be fixed")
    # VCF genotypes are phased maternal|paternal, so in males the second allele is
    # the Y. Strip the phase (bcftools +setGT -- -t a -n u) if methods should not see it.


if __name__ == "__main__":
    main()

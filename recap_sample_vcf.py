#!/usr/bin/env python3
"""
Post-process one newly_sex_linked.slim output (untested draft).

1. Sample n females and n males alive at the output time.
2. Simplify to those individuals, keeping the T1 founders so that
   recapitation can start from them.
3. Recapitate: the history before T1 is an ordinary autosomal coalescent.
4. Overlay neutral mutations over the whole history (per-GENERATION rate).
5. Write a VCF plus truth files: samples.tsv (name, sex) and regions.bed
   (SLR / PAR, or AUTOSOME for null runs).

Simplifying before recapitating means only the 4n sampled lineages are traced
back past T1, which is where most of the time saving comes from.

Requires: tskit, msprime >= 1.3, pyslim >= 1.1 (SLiM 5 support).

Example:
  python recap_sample_vcf.py --trees rep1_sexlinked_t500.trees --n 20 \
      --mu 1.02e-8 --seed 1 --prefix rep1_sexlinked_t500
"""
import argparse

import msprime
import numpy as np
import pyslim
import tskit


def user_md(ts, key):
    """Read a value written by treeSeqOutput(metadata=...); Eidos values may come back as length-1 lists."""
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
                    help="pre-T1 recombination rate (default: R from the SLiM run)")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--contig", default="chr1")
    ap.add_argument("--prefix", required=True)
    args = ap.parse_args()

    ts = tskit.load(args.trees)
    Ne = args.Ne if args.Ne is not None else float(user_md(ts, "N"))
    recomb = args.recomb if args.recomb is not None else float(user_md(ts, "R"))
    L = int(user_md(ts, "L"))
    mid = int(user_md(ts, "MID"))
    sexlinked = bool(user_md(ts, "SEXLINK"))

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
    # node order within each individual: [maternal, paternal]; in males the paternal node is the Y
    nodes = np.concatenate([ts.individual(i).nodes for i in keep]).astype(np.int32)

    # 2. Keep only lineages ancestral to the sample, plus the T1 founders (input roots)
    ts = ts.simplify(samples=nodes, keep_input_roots=True)

    # 3. Pre-T1 history: an ordinary autosomal coalescent
    ts = pyslim.recapitate(ts, ancestral_Ne=Ne, recombination_rate=recomb,
                           random_seed=args.seed)

    # 4. Neutral mutations over the whole history (no SLiM mutations exist: mu = 0)
    ts = msprime.sim_mutations(ts, rate=args.mu, model=msprime.JC69(),
                               discrete_genome=True, random_seed=args.seed)

    # 5. VCF: sample individuals in sampled order (n females, then n males)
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
        f.write("sample\tsex\n")
        for nm in names:
            f.write(f"{nm}\t{'F' if nm[0] == 'F' else 'M'}\n")

    with open(f"{args.prefix}.regions.bed", "w") as f:
        if sexlinked:
            f.write(f"{args.contig}\t0\t{mid}\tSLR\n{args.contig}\t{mid}\t{L}\tPAR\n")
        else:
            f.write(f"{args.contig}\t0\t{L}\tAUTOSOME\n")

    print(f"{args.prefix}: sites={ts.num_sites} trees={ts.num_trees} "
          f"sexlinked={sexlinked} t={user_md(ts, 'T_since_T1')}")
    # Note: VCF genotypes are phased maternal|paternal, so in males the second
    # allele is the Y. Strip the phase (e.g. bcftools +setGT -- -t a -n u)
    # if the methods being benchmarked should not see it.


if __name__ == "__main__":
    main()

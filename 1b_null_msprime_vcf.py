#!/usr/bin/env python3
"""
Background (null) dataset with no sex linkage, made entirely in msprime (untested draft).

A neutral autosome in a population with a 1:1 sex ratio and non-overlapping
generations is the standard coalescent with Ne = N, so this matches the SEXLINK=F
SLiM model in distribution at a tiny fraction of the cost. Sex labels are
arbitrary: n "females" then n "males".

Validate once: compare a few hundred of these against SEXLINK=F runs of
newly_sex_linked.slim + recap_sample_vcf.py (pi, male-female FST, male
heterozygosity) before relying on msprime alone.

Example:
  python null_msprime_vcf.py --N 5000 --L 1000000 --recomb 1e-8 --mu 1.02e-8 \
      --n 20 --seed 1 --prefix null_rep1
"""
import argparse

import msprime
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--N", type=float, required=True)
    ap.add_argument("--L", type=int, required=True)
    ap.add_argument("--recomb", type=float, required=True)
    ap.add_argument("--mu", type=float, required=True, help="per bp per GENERATION")
    ap.add_argument("--n", type=int, required=True, help="individuals PER SEX")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--contig", default="chr1")
    ap.add_argument("--prefix", required=True)
    args = ap.parse_args()

    ts = msprime.sim_ancestry(samples=2 * args.n, ploidy=2, population_size=args.N,
                              sequence_length=args.L, recombination_rate=args.recomb,
                              random_seed=args.seed)
    ts = msprime.sim_mutations(ts, rate=args.mu, model=msprime.JC69(),
                               discrete_genome=True, random_seed=args.seed)

    names = [f"F{k + 1:04d}" for k in range(args.n)] + [f"M{k + 1:04d}" for k in range(args.n)]
    with open(f"{args.prefix}.vcf", "w") as f:
        ts.write_vcf(f, individual_names=names, contig_id=args.contig,
                     position_transform=lambda x: np.asarray(x, dtype=np.int64) + 1)
    with open(f"{args.prefix}.samples.tsv", "w") as f:
        f.write("sample\tsex\n")
        for nm in names:
            f.write(f"{nm}\t{nm[0]}\n")
    with open(f"{args.prefix}.regions.bed", "w") as f:
        f.write(f"{args.contig}\t0\t{args.L}\tAUTOSOME\n")
    print(f"{args.prefix}: sites={ts.num_sites}")


if __name__ == "__main__":
    main()

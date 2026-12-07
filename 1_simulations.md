## 1. Simulations

**Workflow.** For a batch, set the parameters and run 1e. It runs 1a and 1c for every replicate, with and without the inversion, on SLURM. The single-replicate commands in 1a–1c below are for testing and debugging. Then run 1d on the outputs.

**Test first** at small N (each run takes seconds):
```
mamba activate sexlink

PROJDIR=/data/Wilson_Lab/projects/sex_linkage_benchmarking/
SCRIPTDIR=${PROJDIR}/scripts/SexLinkageBenchmarking/
git clone https://github.com/dannyjackson/SexLinkageBenchmarking.git
cd ${SCRIPTDIR} && git pull && cd ${PROJDIR}

cd ${PROJDIR}/output/trees
slim -d N=200 -d SDR_AGE=800 -d "T2S=c(0,10)" -d INV_S=0.1 -d "OUT='test'" -d SEED=1 \
     ${SCRIPTDIR}/1a_newly_sex_linked.slim
```

### Parameters
Set these once per batch. All rates are **per generation**.
```
N=2000                       # diploid population size
L=1000000                    # chromosome length (bp)
R=1e-8                       # recombination rate per bp per generation
SDR_FRAC=0.5                 # SDR position as a fraction of L
OLD_FRAC=0.25                # old non-recombining X-Y block (stratum 1), centred on the SDR
INV_FRAC=0.25                # new inversion (stratum 2), adjacent to the old block
INV_S=0.1                    # fertility advantage of males whose Y carries the inversion
SDR_AGE=$((4*N))             # generations from SDR origin (T0) to the inversion (T1)
T2S="c(0,100,1000,5000)"     # generations after FIXATION of the inversion at which to sample (0 allowed)
MAX_FIX_GENS=$((20*N))       # generations after T1 allowed for fixation before restarting
MU=1.02e-8                   # neutral mutation rate per bp per GENERATION
                             # (e.g. 2.04e-9 per year x 5-year generation time)
NSAMP=10                     # individuals sampled PER SEX (VCF has 2*NSAMP samples)
NREPS=100
```
**Cost.** Forward cost scales with `N × (SDR_AGE + time to fixation + max(T2S))`, and each offspring is made in a script loop. Time one replicate at the chosen `N` before submitting a batch. The neutral part of the model rescales: keep `N*R`, `N*MU`, `SDR_AGE/N`, `T2S/N` and `MAX_FIX_GENS/N` constant. Rescaling `N` also changes `N*INV_S`, so keep `INV_S` scaled with `N` too, so that the inversion sweeps over the same number of generations.

**Choosing `INV_S`.** The inversion starts on a single Y and is conditioned on fixation, so with weak selection the run spends a long time restarting. `INV_S` also sets how fast the inverted Y sweeps (roughly `(2/INV_S)·ln(N)` generations). The sweep's footprint is still present at small `T2S`, so treat `INV_S` as a parameter to vary. The time from T1 to fixation is reported for every run.

### 1a. Forward simulation: evolutionary strata
`1a_newly_sex_linked.slim` writes one `.trees` file per value in `T2S`.

| Time | What happens |
|---|---|
| **T0** (tick 1) | A male-determining locus (SDR) sits inside an old non-recombining X–Y block (`OLD_FRAC`, centred on the SDR; stratum 1). Offspring that inherit the father's SDR-bearing copy (the Y) are male. Males never cross over inside the old block; outside it, X and Y recombine freely. |
| **T0 → T1** | `SDR_AGE` generations (default 4N). This is long enough that the start-up condition (every founder male's paternal copy is a Y) leaves no trace. The old block is a positive control with X–Y divergence of known age. |
| **T1** | An inversion (`INV_FRAC`; stratum 2) arises on one Y, immediately adjacent to the old block. Carriers are heterozygous: they can't pass on a gamete with an odd number of crossovers inside it, but double crossovers (gene flux) still happen. A crossover at the junction with the old block counts as inside, so the new stratum stays with the Y. The inversion spreads through the fertility advantage `INV_S`. |
| **T1 → TF** | If the inversion is lost, or hasn't fixed within `MAX_FIX_GENS`, the run returns to T1 and tries again. TF = every male carries the inversion. |
| **TF + `T2S`** | A tree sequence is written. `T2S` counts generations since fixation; `T2S = 0` is the earliest point at which the new region could be detected. |
```
cd ${PROJDIR}/output/trees

REP=1

slim -d N=${N} -d L=${L} -d R=${R} \
     -d SDR_FRAC=${SDR_FRAC} -d OLD_FRAC=${OLD_FRAC} -d INV_FRAC=${INV_FRAC} -d INV_S=${INV_S} \
     -d SDR_AGE=${SDR_AGE} -d "T2S=${T2S}" -d MAX_FIX_GENS=${MAX_FIX_GENS} \
     -d INVERSION=T -d "OUT='rep${REP}'" -d SEED=${REP} \
     ${SCRIPTDIR}/1a_newly_sex_linked.slim \
     > ${PROJDIR}/output/logs/slim_rep${REP}.log 2>&1
```
Output: `rep${REP}_inv_t${T}.trees`, where `T` is generations since fixation. The log reports when the inversion fixed (generations after T1) and how many restarts were needed.

**Matched null.** The old block only: `INVERSION=F`, with `T2S` counting from T1 because nothing fixes.
```
slim -d N=${N} -d L=${L} -d R=${R} -d SDR_FRAC=${SDR_FRAC} -d OLD_FRAC=${OLD_FRAC} \
     -d SDR_AGE=${SDR_AGE} -d "T2S=${T2S}" \
     -d INVERSION=F -d "OUT='rep${REP}'" -d SEED=${REP} \
     ${SCRIPTDIR}/1a_newly_sex_linked.slim
```
Output: `rep${REP}_null_t${T}.trees`.

### 1b. Background dataset without an SDR (msprime only)
`1b_null_msprime_vcf.py` simulates a plain neutral autosome with arbitrary sex labels and writes the VCF, sample sheet and BED. It does not use SLiM and costs almost nothing. It is useful as a genome-wide autosomal background. The `INVERSION=F` runs of 1a are the matched null for the sex-linked region itself.
```
cd ${PROJDIR}/output/null

for REP in $(seq 1 ${NREPS}); do
  python ${SCRIPTDIR}/1b_null_msprime_vcf.py \
      --N ${N} --L ${L} --recomb ${R} --mu ${MU} \
      --n ${NSAMP} --seed ${REP} \
      --prefix null_rep${REP}
done
```
Output per replicate: `null_rep${REP}.vcf`, `.samples.tsv` and `.regions.bed`.

### 1c. Recapitate, sample males and females, and write the VCF
`1c_recap_sample_vcf.py` processes each `.trees` file from 1a:
1. samples `NSAMP` females and `NSAMP` males;
2. simplifies to their ancestry, keeping the T0 founders;
3. records which sampled Ys carry the inversion, then removes the marker;
4. recapitates the history before T0;
5. overlays neutral mutations;
6. writes the VCF and truth files.

`N`, `R`, `L`, the SDR position and the inversion breakpoints are read from the tree-sequence metadata written by 1a.
```
cd ${PROJDIR}/output/vcf

for TREES in ${PROJDIR}/output/trees/rep*_t*.trees; do
  BASE=$(basename ${TREES} .trees)
  REP=$(echo ${BASE} | sed -E 's/^rep([0-9]+)_.*/\1/')
  python ${SCRIPTDIR}/1c_recap_sample_vcf.py \
      --trees ${TREES} --n ${NSAMP} --mu ${MU} \
      --seed ${REP} --prefix ${BASE}
done
```
Output per replicate and divergence time:

| File | Contents |
|---|---|
| `${BASE}.vcf` | `NSAMP` females (`F0001…`) then `NSAMP` males (`M0001…`) |
| `${BASE}.samples.tsv` | sample, sex, `inv_on_Y` (1/0 for males) |
| `${BASE}.regions.bed` | truth (0-based, half-open): `OLD_SLR` (stratum 1), `NEW_INVERSION` (stratum 2; absent in nulls), `RECOMBINING` flanks, `SDR` |
| `${BASE}.run.tsv` | run metadata, including `T_since_fixation`, `FIX_GENS_AFTER_T1` and `RESTARTS` |

Because sampling happens only after fixation, every sampled male's Y carries the inversion (`inv_on_Y` = 1). 1c stops with an error if this is ever not the case.

**Phasing.** VCF genotypes are phased maternal|paternal, so in males the second allele is the Y. If the methods being benchmarked should not see phase, strip it:
```
bcftools +setGT ${BASE}.vcf -- -t a -n u > ${BASE}.unphased.vcf
```

### 1d. Male–female F<sub>ST</sub> and heterozygosity by sex
`1d_fst_het_by_sex.py` takes any number of 1c (or 1b) outputs and plots them together on shared axes, writing to the `plots` directory. For each dataset it reads `.vcf`, `.samples.tsv`, `.regions.bed` and, if present, `.run.tsv`, and computes in non-overlapping windows:
- **F<sub>ST</sub>:** Hudson's F<sub>ST</sub> between males and females (Bhatia et al. 2013), as a ratio of averages over biallelic sites. Sites with more than two alleles are skipped for F<sub>ST</sub> only.
- **Heterozygosity:** per-individual heterozygosity (heterozygous genotypes per bp), averaged within each sex.
- **Test:** a two-sided Mann–Whitney U test of male vs female per-individual heterozygosity in each window, with Benjamini–Hochberg FDR correction across windows. The same test is also run on each truth region as a whole.

**Grouping and colours.** Datasets are grouped by `T_since_fixation` from `.run.tsv`:
- `t = 0`, `t = 100`, … are shades of red: light for recent fixation, dark for older.
- Null runs (`null t = …` from `INVERSION=F`, and `1b null`) are black dashed lines.
- Within a group, each replicate is a thin line and the group mean a thick line.

Phase is ignored.
```
cd ${PROJDIR}/output/vcf

# all divergence times of replicate 1, plus its matched null
python ${SCRIPTDIR}/1d_fst_het_by_sex.py --prefixes rep1_inv_t*.vcf rep1_null_t*.vcf \
    --outdir ${PROJDIR}/output/plots --name rep1 --window 10000

# every replicate, every time since fixation
python ${SCRIPTDIR}/1d_fst_het_by_sex.py --prefixes rep*_inv_t*.vcf \
    --outdir ${PROJDIR}/output/plots --name all_inv --window 10000

# sensitivity across times, against matched nulls (needs ~20+ null datasets)
python ${SCRIPTDIR}/1d_fst_het_by_sex.py --prefixes rep*_inv_t*.vcf rep*_null_t*.vcf \
    --outdir ${PROJDIR}/output/plots --name sensitivity --window 10000

# add the 1b background
python ${SCRIPTDIR}/1d_fst_het_by_sex.py --prefixes rep*_inv_t*.vcf ${PROJDIR}/output/null/null_rep*.vcf \
    --outdir ${PROJDIR}/output/plots --name all_inv_vs_1b --window 10000
```
Options:
- `--prefixes`: prefixes or `.vcf` paths; shell globs are fine.
- `--outdir`: where to write.
- `--name`: file stem (default `fst_het`).
- `--window`: window size in bp (default 10000).
- `--alpha`: FDR threshold drawn on the plot (default 0.05).

Output in `${PROJDIR}/output/plots/`:

| File | Contents |
|---|---|
| `${NAME}.windows.tsv` | every window of every dataset: prefix, group, replicate, sites, F<sub>ST</sub>, male and female het, M/F het ratio, p, q |
| `${NAME}.regions.tsv` | the same statistics per truth region (old stratum, new inversion, flanks) for every dataset |
| `${NAME}.pdf` / `.png` | four panels on a shared x axis: F<sub>ST</sub>; male het; female het (same y scale as male); mean −log<sub>10</sub>(q). Strata are marked by thin boundary lines and a strip along the top of each panel (dark = old stratum, light = new inversion); the SDR is dotted. |

| `${NAME}.summary.pdf` / `.png` | **sensitivity summary**: region-level F<sub>ST</sub> (left) and male − female heterozygosity (right) against time since fixation, one line per region (new inversion, old stratum, PAR flanks). Points are replicates, bars are mean ± SE, and dotted lines are the 95th percentile of the null datasets for that region. Nulls are on the left, shaded. |
| `${NAME}.summary.tsv` | per group × region: n, mean and SE of F<sub>ST</sub> and of male − female het, the null 95th percentile, and **power** (the fraction of replicates above it; the false-positive rate is 5% by construction) |
| `${NAME}.summary_per_dataset.tsv` | region F<sub>ST</sub> and male − female het for every dataset |

For the summary, region coordinates are taken from the first dataset with a new inversion and applied to every dataset. Null runs are therefore measured over exactly the interval where the inversion would be, which makes them the right comparison for power. Include at least ~20 null datasets (`INVERSION=F` runs and/or 1b) so the 95th percentile is stable; the script warns if there are fewer. The script also prints the mean region statistics and power per group.

**Notes.**
- **Small samples cap significance.** With `NSAMP`=10 per sex, the smallest p a Mann–Whitney test can return is about 2e-4, so strongly differentiated windows all hit the same ceiling. Compare effect sizes (F<sub>ST</sub>, M/F het ratio) across times, not q values.
- **Short windows can be sparse.** At small `T2S`, a 10 kb window may contain only a few variable sites. Increase `--window` if the plots are noisy.
- **Datasets must match.** All datasets in one plot must share the chromosome length. Shading is taken from the first dataset, and the script warns if inversion coordinates differ.

### 1e. Running replicates at scale (SLURM)
`1e_run_replicates.sh` submits itself as a SLURM array. Each array task is one replicate, and runs:
1. 1a with the inversion, then 1c → `rep{R}_inv_t{T}.*`;
2. 1a without the inversion (the matched null, old block only), then 1c → `rep{R}_null_t{T}.*`.

The null uses the same seed as its replicate, so the two share an identical history up to T1 (a paired null). Logs go to `${PROJDIR}/output/logs/sexlink_sim_<jobid>_<task>.out`.

Run with the parameters set to the values in the Parameters block above.
```
export PROJDIR SCRIPTDIR N L R SDR_FRAC OLD_FRAC INV_FRAC INV_S SDR_AGE T2S MAX_FIX_GENS MU NSAMP NREPS
bash ${SCRIPTDIR}/1e_run_replicates.sh
```

Or override them in a params file, for example:
```
cat > ${PROJDIR}/params_batch1.sh <<'EOF'
PROJDIR=/data/Wilson_Lab/projects/sex_linkage_benchmarking
SCRIPTDIR=${PROJDIR}/scripts/SexLinkageBenchmarking
N=2000
INV_S=0.1
T2S="c(0,100,1000,5000)"
NSAMP=10
NREPS=100
EOF

bash ${SCRIPTDIR}/1e_run_replicates.sh ${PROJDIR}/params_batch1.sh
```
Extra options:
- `FIRST_REP`: first replicate number, e.g. `101` to add a second batch.
- `RUN_NULL=F`: skip the null.
- `MAX_RUNNING`: maximum number of simultaneous tasks, e.g. `50`.
- `CONDA_SETUP`: how to activate the environment inside a task (default `source myconda && mamba activate sexlink`).

Resources (`--time=24:00:00`, `--mem=4G`, 1 CPU) are set in the `#SBATCH` lines at the top of the script. Override them at submission if needed, e.g. by editing those lines, after timing one replicate.

### Expected output layout
```
output/
├── trees/   rep{R}_inv_t{T}.trees, rep{R}_null_t{T}.trees     (1a; T = gens since fixation / since T1 for null)
├── vcf/     rep{R}_{inv|null}_t{T}.vcf                          (1c)
│            rep{R}_{inv|null}_t{T}.samples.tsv
│            rep{R}_{inv|null}_t{T}.regions.bed                  truth
│            rep{R}_{inv|null}_t{T}.run.tsv
├── null/    null_rep{R}.vcf, .samples.tsv, .regions.bed         (1b)
├── plots/   {NAME}.windows.tsv, .regions.tsv, .pdf, .png         (1d)
│            {NAME}.summary.tsv, .summary_per_dataset.tsv, .summary.pdf/.png
└── logs/
```

---

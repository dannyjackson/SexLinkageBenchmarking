
## 1. Simulations

### Parameters
Set these once per batch. All rates are **per generation**.
```
N=2000                       # diploid population size
L=1000000                    # chromosome length (bp)
R=1e-8                       # recombination rate per bp per generation
SDR_FRAC=0.5                 # SDR position as a fraction of L
INV_FRAC=0.25                # inversion length as a fraction of L (centred on the SDR)
INV_S=0.1                    # fertility advantage of males whose Y carries the inversion
SDR_AGE=$((4*N))             # generations from SDR origin (T0) to the inversion (T1)
T2S="c(0,100,1000,5000)"     # generations after FIXATION of the inversion at which to sample (0 allowed)
MAX_FIX_GENS=$((20*N))       # generations after T1 allowed for fixation before restarting
MU=1.02e-8                   # neutral mutation rate per bp per GENERATION
                             # (e.g. 2.04e-9 per year x 5-year generation time)
NSAMP=20                     # individuals sampled PER SEX (VCF has 2*NSAMP samples)
NREPS=100
```
**Cost.** Forward cost scales with `N × (SDR_AGE + time to fixation + max(T2S))`, and each offspring is made in a script loop. Time one replicate at the chosen `N` before submitting a batch. The neutral part of the model rescales: keep `N*R`, `N*MU`, `SDR_AGE/N`, `T2S/N` and `MAX_FIX_GENS/N` constant. Rescaling `N` also changes `N*INV_S`, so keep `INV_S` scaled with `N` too, so that the inversion sweeps over the same number of generations.

**Choosing `INV_S`.** The inversion starts on a single Y and is conditioned on fixation, so with weak selection the run spends a long time restarting. `INV_S` also sets how fast the inverted Y sweeps (roughly `(2/INV_S)·ln(N)` generations). The sweep's footprint is still present at small `T2S`, so treat `INV_S` as a parameter to vary. The time from T1 to fixation is reported for every run.

### 1a. Forward simulation: SDR, then a Y-linked inversion
`1a_newly_sex_linked.slim` writes one `.trees` file per value in `T2S`.
```
cd ${PROJDIR}/output/trees

REP=1
slim -d N=${N} -d L=${L} -d R=${R} \
     -d SDR_FRAC=${SDR_FRAC} -d INV_FRAC=${INV_FRAC} -d INV_S=${INV_S} \
     -d SDR_AGE=${SDR_AGE} -d "T2S=${T2S}" -d MAX_FIX_GENS=${MAX_FIX_GENS} \
     -d INVERSION=T -d "OUT='rep${REP}'" -d SEED=${REP} \
     ${SCRIPTDIR}/1a_newly_sex_linked.slim \
     > ${PROJDIR}/output/logs/slim_rep${REP}.log 2>&1
```
Output: `rep${REP}_inv_t${T}.trees`, where `T` is generations since fixation. The log reports when the inversion fixed (generations after T1) and how many restarts were needed.

**Matched null.** The same model with the SDR but no inversion. Here `T2S` counts from T1, because nothing fixes:
```
slim -d N=${N} -d L=${L} -d R=${R} -d SDR_FRAC=${SDR_FRAC} \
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
| `${BASE}.regions.bed` | `INVERSION_SLR`, `RECOMBINING` flanks, `SDR` (0-based, half-open) |
| `${BASE}.run.tsv` | run metadata, including `T_since_fixation`, `FIX_GENS_AFTER_T1` and `RESTARTS` |

Because sampling happens only after fixation, every sampled male's Y carries the inversion (`inv_on_Y` = 1). 1c stops with an error if this is ever not the case.

**Phasing.** VCF genotypes are phased maternal|paternal, so in males the second allele is the Y. If the methods being benchmarked should not see phase, strip it:
```
bcftools +setGT ${BASE}.vcf -- -t a -n u > ${BASE}.unphased.vcf
```

### Running at scale (SLURM)
Run each replicate (1a then 1c) as one array task; `NREPS` tasks cover the batch. An example task body:
```
#!/bin/bash
#SBATCH --job-name=sexlink_sim
#SBATCH --output=/path/to/sex_linkage_benchmarking/output/logs/%x_%A_%a.out
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

REP=${SLURM_ARRAY_TASK_ID}
cd ${PROJDIR}/output/trees
slim -d N=${N} -d L=${L} -d R=${R} \
     -d SDR_FRAC=${SDR_FRAC} -d INV_FRAC=${INV_FRAC} -d INV_S=${INV_S} \
     -d SDR_AGE=${SDR_AGE} -d "T2S=${T2S}" -d MAX_FIX_GENS=${MAX_FIX_GENS} \
     -d INVERSION=T -d "OUT='rep${REP}'" -d SEED=${REP} \
     ${SCRIPTDIR}/1a_newly_sex_linked.slim

for TREES in rep${REP}_inv_t*.trees; do
  BASE=$(basename ${TREES} .trees)
  python ${SCRIPTDIR}/1c_recap_sample_vcf.py --trees ${TREES} --n ${NSAMP} \
      --mu ${MU} --seed ${REP} --prefix ${PROJDIR}/output/vcf/${BASE}
done
```
SLURM does not expand variables in `#SBATCH` lines, so write the log path out in full. Then export the parameters and submit:
```
export PROJDIR SCRIPTDIR N L R SDR_FRAC INV_FRAC INV_S SDR_AGE T2S MAX_FIX_GENS MU NSAMP
sbatch --export=ALL --array=1-${NREPS} <task script>
```
<!-- TODO: save the task body as a stage-1 script (e.g. 1d_run_replicates.sh) once settled -->

### Expected output layout
```
output/
├── trees/   rep{R}_inv_t{T}.trees, rep{R}_null_t{T}.trees     (1a; T = gens since fixation / since T1 for null)
├── vcf/     rep{R}_{inv|null}_t{T}.vcf                          (1c)
│            rep{R}_{inv|null}_t{T}.samples.tsv
│            rep{R}_{inv|null}_t{T}.regions.bed                  truth
│            rep{R}_{inv|null}_t{T}.run.tsv
├── null/    null_rep{R}.vcf, .samples.tsv, .regions.bed         (1b)
└── logs/
```

---

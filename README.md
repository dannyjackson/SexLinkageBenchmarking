# Sex Linkage Benchmarking

Simulations and empirical analyses for benchmarking methods that detect newly sex-linked regions of chromosomes, across a range of X–Y divergence times.

The project has three stages:

| Stage | Purpose |
|---|---|
| 0 | Environment management and downloading files |
| 1 | Simulations |
| 2 | Empirical analyses |

**File naming.** Every script starts with its stage number, followed by a letter giving the order in which this document first calls it (e.g. `1a_`, `1b_`, `1c_`).

---

## Simulation design (summary)

One diploid chromosome of length `L` is simulated forward in SLiM 5.2 with real XX females and XY males. Generations do not overlap.

| Time | What happens |
|---|---|
| **T0** (tick 1) | A sex-determining region (SDR) arises at `SDR_POS`. Offspring sex is set by which paternal copy they inherit at the SDR: the copy carrying the SDR is the Y. X and Y still **recombine freely**, right up to the SDR. |
| **T0 → T1** | `SDR_AGE` generations (default 4N). Long enough for the Y lineages at the SDR to coalesce among themselves, so the starting condition (every founder male's paternal copy is a Y) leaves no trace by T1. |
| **T1** | An **inversion** covering `INV_FRAC` of the chromosome (default 25%), centred on the SDR, arises on **one Y**. |
| **T1 → TF** | Males carrying the inversion are inversion heterozygotes. They cannot produce a balanced gamete from an odd number of crossovers inside the inversion; double crossovers (gene flux) still happen. The inverted Y spreads through a fertility advantage `INV_S`. If it is lost, or has not fixed within `MAX_FIX_GENS`, the run returns to T1 and tries again. |
| **TF** | The inversion is **fixed**: every Y carries it, so all males share the same sex linkage. |
| **T2** = TF + each value in `T2S` | A tree sequence is written. Each is later sampled to **N males + N females** and written as a VCF. `T2S` counts generations **since fixation**, so `T2S = 0` is the earliest point at which the sex-linked region could be detected. |

The inversion logic follows Wąchała's [XY-divergence](https://github.com/wachalak/XY-divergence) `recombination()` callback. It is written here inside a scripted reproduction callback, so that the model has separate sexes.

- **Inheritance rules.** The chromosome is an ordinary autosome (type "A") whose inheritance is set by the script (`addRecombinant()`; SLiM manual 16.10, 26.2). In males, the paternal copy is always the Y.
- **Females.** Females recombine along the whole chromosome. They never carry the inversion, because it is captured together with the SDR on the Y.
- **No neutral mutations are simulated forward.** History before T0 is added by recapitation (an ordinary autosomal coalescent), and neutral mutations are overlaid on the whole history afterwards. The inversion marker is the only SLiM mutation, and it is removed before the VCF is written.
- **One forward run gives several divergence times** (`T2S`).
- **Null / background**, two options:
  - `INVERSION=F` in 1a: the SDR is present but there is no inversion. This is the matched null.
  - 1b: a plain autosome simulated in msprime, with no SDR. This is the cheapest option.
- **Output.** For each replicate and divergence time, the pipeline writes:
  - a VCF of `n` females and `n` males;
  - a sample sheet giving sex and whether each male's Y carries the inversion;
  - a BED file marking the SDR, the inversion and the recombining flanks;
  - a run summary with the inversion frequency on the Y, the generation at which it fixed, and the number of restarts.

---

## 0. Environment management and downloading files

### Set up working environment
```
PROJDIR=/path/to/sex_linkage_benchmarking/      # edit
SCRIPTDIR=${PROJDIR}/SexLinkageBenchmarking/
mkdir -p ${PROJDIR}/output/{logs,trees,vcf,null}

cd ${PROJDIR}
git clone https://github.com/dannyjackson/SexLinkageBenchmarking.git
cd ${SCRIPTDIR}
git pull
```

### Create the conda environment
`0a_environment.yml` defines one environment containing SLiM 5.2 and the Python tree-sequence tools.
```
mamba env create -f ${SCRIPTDIR}/0a_environment.yml
mamba activate sexlink

# check versions
slim -version                  # expect SLiM 5.2
python -c "import msprime, pyslim, tskit; print(msprime.__version__, pyslim.__version__, tskit.__version__)"
```
Required: SLiM ≥ 5.2, msprime ≥ 1.3, tskit, and pyslim ≥ 1.1 (needed for SLiM 5 tree sequences).

### Download files
The SLiM 5.2 manual is the reference for the model design. The relevant sections are 1.5.1, 8.3, 14.4 (inversions), 16.10, 18.10, 26.2 and 29.
```
mkdir -p ${PROJDIR}/reference
cd ${PROJDIR}/reference
wget https://github.com/MesserLab/SLiM/releases/download/v5.2/SLiM_Manual.pdf
```
<!-- TODO: add downloads for the empirical datasets used in stage 2 (0b_...) -->

---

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

## 2. Empirical analyses

<!-- TODO: fill in as stage-2 scripts are added (2a_, 2b_, ...).
Suggested structure:
### 2a. Run each sex-linkage detection method on simulated and null VCFs
### 2b. Score against the truth BED files (power, false-positive rate, boundary accuracy) by divergence time
### 2c. Apply the methods to empirical datasets
### 2d. Figures
-->

---

## Notes and caveats

- **Draft scripts.** The stage-1 scripts are untested drafts; test them at small `N`, `SDR_AGE` and `max(T2S)` before scaling up.
- **Neutral background.** The only selection is on the inversion. There is no Y degeneration and no dosage effect.
- **The inversion stays on the Y.** It contains the SDR and only ever occurs in males, so there are never inversion homozygotes.
- **Correlated divergence times.** The divergence times written by one 1a run share a forward history. Replicates are independent across runs, but not across time points within a run.
- **Model reference.** See the project notes on SLiM 5.2 (`slim-5.2-sex-linkage-notes.md`) for why the chromosome is modeled as an autosome with scripted inheritance rather than with SLiM's built-in X/Y types.

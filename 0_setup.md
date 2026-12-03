## 0. Environment management and downloading files

### Set up working environment
```
PROJDIR=/data/Wilson_Lab/projects/sex_linkage_benchmarking/
SCRIPTDIR=${PROJDIR}/scripts/SexLinkageBenchmarking/
mkdir -p ${PROJDIR}/output/{logs,trees,vcf,null}
mkdir -p ${SCRIPTDIR}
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

## 0. Environment management and downloading files

### Set up working environment
```
PROJDIR=/data/Wilson_Lab/projects/sex_linkage_benchmarking/
SCRIPTDIR=${PROJDIR}/scripts/SexLinkageBenchmarking/
mkdir -p ${PROJDIR}/output/{logs,trees,vcf,null,plots}
mkdir -p ${PROJDIR}/scripts

cd ${PROJDIR}/scripts/
git clone https://github.com/dannyjackson/SexLinkageBenchmarking.git

cd ${SCRIPTDIR}
git pull
```

### Create the conda environment
`0a_environment.yml` defines one environment containing SLiM 5.2 and the Python tree-sequence tools.
```
source myconda
mamba env create -f ${SCRIPTDIR}/0a_environment.yml
mamba activate sexlink

# if any programs have been added to the yaml
mamba env update -n sexlink -f ${SCRIPTDIR}/0a_environment.yml

# check versions
slim -version                  # expect SLiM 5.2
python -c "import msprime, pyslim, tskit; print(msprime.__version__, pyslim.__version__, tskit.__version__)"
```
Required: SLiM ≥ 5.2, msprime ≥ 1.3, tskit, and pyslim ≥ 1.1 (needed for SLiM 5 tree sequences).

### Download files
```
# mkdir -p ${PROJDIR}/reference
# cd ${PROJDIR}/reference
```
<!-- TODO: add downloads for the empirical datasets used in stage 2 (0b_...) -->

---

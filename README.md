# JDR_bootstrap
 
Code to reproduce the bootstrap analysis of the article *Cancer multi-omics
joint dimension reduction leads to reliable and interpretable survival
predictions* ([arXiv:2611.32382](https://arxiv.org/abs/2611.32382)).
 
In the article, 12 joint dimension reduction (JDR) methods are benchmarked on
18 TCGA cancer datasets. The bootstrap analysis in this repository asks
whether JDR methods identify **reliable prognostic biomarkers** across
cancers, and interprets the markers found on Low-Grade Glioma (LGG).
 
This repository is the companion of
[MultiOBenchmark](https://github.com/vlegoff/MultiOBenchmark), which contains
the benchmark itself and produces the cross-validation results this analysis
starts from.
 
## Method in short
 
For each of the 18 cancers and each selected JDR model (RGCCA supervised or
unsupervised, JIVE, supervised JIVE, and individual-block PCA, each with or
without the clinical block favored):
 
1. Hyperparameters are selected from the benchmark's cross-validation results
   (`select_params.R`).
2. The model is fitted once on the full dataset (`run_full_models.R`).
3. The model is refitted on **99 bootstrap resamples** of the patients,
   stratified by event status (`create_bootstrap.R`). In each resample the
   components are aligned with those of the full-data model, so that
   weights are comparable across resamples. The latent space is then used in a
   ridge Cox model with the penalty fixed to the value selected in step 1.
4. For each variable weight (and each Cox coefficient), the mean and standard
   deviation across bootstrap resamples are computed, and a bootstrap ratio
   (mean / sd) and a normal-approximation p-value are derived
   (`extract_model.R`). Resamples where a variable is absent count as a weight
   of 0 for the JDR weights.
5. p-values are adjusted (Benjamini-Hochberg), significant Cox components and
   their significant variables are counted, and gene-set enrichment is run on
   the LGG components (`enrichment.R`).
## Repository content
 
| File / folder | Content |
|---------------|---------|
| `select_params.R` | Selects the hyperparameters of each JDR method, per cancer and with/without clinical block, from the benchmark's cross-validation logs |
| `jdr_functions.R` | Model wrappers (`rgcca_wrapper`, `jive_wrapper`, `sjive_wrapper`, `ipca_wrapper`) and data preparation shared by the other scripts |
| `run_full_models.R`, `run_full_models.sh` | Fits the selected models on the full datasets (batchtools registry `bootstrap_orig_models`) |
| `create_bootstrap.R` | Defines the stratified bootstrap problem and registers 99 replicates per cancer and model (registry `bootstrap`), using the full-data weights as reference |
| `run_bootstrap.R`, `run_bootstrap.sh` | Submits the bootstrap jobs with [benchbatch](https://github.com/vlegoff/benchbatch) and the Pegasus scheduler |
| `results_bootstrap.R` | Lists finished jobs, writes `uniq_lrn.csv` / `job_table.csv`, exports the bootstrap Cox weights, and generates the Pegasus DAG that runs `extract_model.R` |
| `extract_model.R` | For one (cancer, model) pair, aggregates the bootstrap weights into means, standard deviations, ratios and p-values |
| `enrichment.R`, `run_enrichment.sh` | Aggregates all results, selects significant components, annotates LGG variables with genomic positions and runs gene-set enrichment |
| `data/` | Input data and parameter files |
| `env/` | Software environments |
| `hpc/` | Cluster templates |
 
## Requirements
 
### Software
 
Two conda environments are used (installed in `env/`):
 
- `env/inti_el9`: the main environment (R, `batchtools`, `RGCCA`, `r.jive`,
  `sup.r.jive`, `survival`, `glmnet`, `tidyverse`, `data.table`, `argparse`,
  [benchbatch](https://github.com/vlegoff/benchbatch), ...);
- `env/enrichment`: used only by the enrichment step (`biomaRt`, `fgsea`,
  `clusterProfiler`, `org.Hs.eg.db`, `msigdbr`, `rbioapi`, `qvalue`,
  `rtracklayer`, ...).

  The first conda environment is the same as in the [MultiOBenchmark](https://github.com/vlegoff/MultiOBenchmark) repository,
  and can be created running

  ```
  bash env/install_env.sh
  ```

  The second conda environment can be created running

  ```
  micromamba env create -p env/enrichment --file enrichment.yaml
  ```
 
### Data
 
All datasets and intermediary results of the article are available on Zenodo:
<https://zenodo.org/records/24402988>.
 
The scripts expect:
 
| Path | Used by | Content |
|------|---------|---------|
| `data/herrmann2021/<CANCER>.csv` | `create_bootstrap.R` | The 18 TCGA datasets (feature names end in `_mutation`, `_rna`, `_mirna`, `_cnv`, `_clinical`; columns `time` and `status`) |
| `../benchmark/results/` | `select_params.R` | Benchmark outputs from MultiOBenchmark: `results_cross_validated.csv` and `cv_logs/<method>/raw_cv_results.csv` |
| `data/vlegoff_gene_id_map.csv` | `enrichment.R` | Gene symbol to Ensembl id map (built by `data/vlegoff_gene_map.R` in MultiOBenchmark) |
| `data/TAM_Function_precursor.gmt` | `enrichment.R` | miRNA function sets (TAM) |

All necessary files except previous benchmark results can be obtained by uncompressing `bootstrap.tar.gz` from Zenodo at the root of this repository.
Benchmark results are available in `benchmark.tar.gz` from Zenodo.
 
`enrichment.R` also downloads the GENCODE v22 annotation (`gencode.v22.annotation.gtf.gz`)
and queries MSigDB Hallmark gene sets through `msigdbr`, so it needs internet
access.
 
### Cluster
 
The `.sh` files are written for the INTI cluster (`#MSUB` directives,
`module load micromamba`, Pegasus micro-scheduler) and must be adapted to other
clusters. Each requests 8 cores, 10 GB per core and a 2 h limit for the
launcher job; the heavy jobs themselves are scheduled by Pegasus (see
`run_bootstrap.R`). The Pegasus template is `hpc/pegasus-simple.tmpl`.
 
## Workflow
 
Run all scripts from the root of the repository.
 
### 1. Select hyperparameters
 
```
Rscript select_params.R
```
 
Reads the benchmark's cross-validation results and writes
`data/{jive,sjive,rgcca,ipca}_params.csv`. For each cancer and with/without
clinical block, it keeps the hyperparameters most often selected in the
benchmark's outer cross-validation (ties are broken by the lowest median CV
metric) and the median selected penalty `lambda`. Results from this script are
already available in `data/`.
 
### 2. Fit the models on the full data
 
```
sbatch/ccc_msub run_full_models.sh      # runs: Rscript run_full_models.R
```
 
Reads the four parameter files, registers one job per cancer and
configuration (registry `bootstrap_orig_models`). The resulting weights are the
reference used to align signs in the bootstrap fits.
 
The registered jobs must then be run, e.g. with
`benchbatch::run(loadRegistry("bootstrap_orig_models"), cluster="multicore", resources=list(ncpus=8))`.
 
### 3. Create the bootstrap jobs
 
```
Rscript create_bootstrap.R
```
 
Collects the full-model weights from `bootstrap_orig_models`, then fills
the `bootstrap` registry with 99 replicates per cancer and
configuration. Each replicate resamples patients with replacement within each
event status (0/1).
 
### 4. Run the bootstrap jobs
 
```
ccc_msub run_bootstrap.sh               # runs: Rscript run_bootstrap.R
```
 
Submits the jobs through `benchbatch::run(..., cluster="pegasus")`. Unfinished
jobs are resubmitted (`resubmit_not_finished=TRUE`), errors are not
(`resubmit_errors=FALSE`), so the step can be relaunched until all jobs are
done. Monitor progress with `benchbatch::benchmark_status(reg)`.
 
### 5. Gather the results
 
```
Rscript results_bootstrap.R
```
 
Writes `uniq_lrn.csv`, `job_table.csv`, `results/bootstrap_all_cox.csv`, and
generates `pegasus_bootstrap.dag` and `pegasus_bootstrap.sh`. Submit
`pegasus_bootstrap.sh` to run `extract_model.R -i <i>` for each (cancer,
model) pair, which writes in `results/raw_bootstrap/`:
 
- `<cancer>_<learner_id>.csv`: for each variable and component, mean, sd,
  number of resamples, bootstrap ratio and p-value of the JDR weights;
- `<cancer>_<learner_id>_cox.csv`: same for the Cox coefficients of the
  latent components.
The `results/raw_bootstrap/` folder must exist beforehand.
 
### 6. Enrichment analysis
 
```
ccc_msub run_enrichment.sh              # runs: Rscript enrichment.R
```
 
Uses the `enrichment` environment. Writes in `results/`:
 
| File | Content |
|------|---------|
| `aggregated_jdr_weights.csv`, `aggregated_cox_weights.csv` | All bootstrap results with adjusted p-values (BH, and q-values for JDR weights) |
| `jdr_for_barplot.csv`, `cox_for_barplot.csv` | Number of significant weights (adjusted p <= 0.05) per cancer, model and component |
| `LGG_cnv.csv`, `LGG_rna.csv`, `LGG_mutation.csv` | LGG variables with their weights and genomic positions |
| `enrichment_H.csv` | Gene-set enrichment (MSigDB Hallmark, and TAM for miRNAs) of significant components |
| `cox_comps_sig.csv` | Summary of the significant Cox components: bootstrap mean/sd, number of significant genes and share of significant pathways |
 
## Citation
 
If you use this code, please cite:
 
> *Cancer multi-omics joint dimension reduction leads to reliable and
> interpretable survival predictions*. arXiv:2611.32382.
> <https://arxiv.org/abs/2611.32382>
 
Data and intermediary results: <https://zenodo.org/records/24402988>.

# lemur_ccc

Nextflow (DSL2) pipeline that performs differential expression with
[**LEMUR**](https://github.com/const-ae/lemur) and uses its per-gene statistics
as input for cell–cell communication inference with
[**LIANA**](https://liana-py.readthedocs.io/en/latest/notebooks/targeted.html).

This is an alternative to the standard LIANA targeted workflow where the
DEA step is DESeq2 — here we replace DESeq2 with LEMUR so the
ligand–receptor scoring can exploit the neighborhood-level statistics that
LEMUR produces.

---

## Workflow overview

```
                  ┌──────────────┐
                  │  PREPARE_LR  │  download ligand–receptor PKN from LIANA
                  └──────┬───────┘
                         │ lr.csv
                         ▼
h5ad ──► GET_CELLTYPES ──┼─────────────────────────────────────┐
                         │                                      │
              ┌──────────┴──────────┐                          │
              ▼                     ▼                          │
       LEMUR_CT (ct_1)  …   LEMUR_CT (ct_N)    (one SLURM job per cell type)
              │                     │                          │
              └──────────┬──────────┘                          │
                         │ deg_stats_*.csv                     │
                         ▼                                      │
                    ┌────────┐                                  │
                    │  CCC   │◄─────────────────── h5ad ────────┘
                    └────┬───┘
                         ▼
                     lr_res.csv
```


---

## Repository layout

```
.
├── main.nf                        Workflow orchestration (DSL2)
├── nextflow.config                Parameters, profiles, resource defaults
├── conf/
│   └── slurm.config               SLURM executor profile (EMBL-EBI HPC)
├── containers/
│   ├── lemur.def                  Singularity image: R + Bioconductor + lemur
│   └── ccc.def                    Singularity image: Python + scanpy + liana
├── modules/
│   ├── prepare_lr.nf              PREPARE_LR process
│   ├── get_celltypes.nf           GET_CELLTYPES process
│   ├── lemur.nf                   LEMUR_CT process (one per cell type)
│   └── ccc.nf                     CCC process (aggregates DEA + runs LIANA)
├── bin/
│   ├── prepare_lr.py              Downloads LR resource from LIANA
│   ├── get_celltypes.py           Lists unique cell types from an h5ad
│   ├── run_lemur.R                Runs LEMUR for a single cell type
│   └── run_ccc.py                 Runs LIANA df_to_lr with LEMUR stats
└── jobs/
    ├── build_containers.sh        sbatch: build the two .sif images
    └── run_pipeline.sh            sbatch: launch the Nextflow pipeline
```

---

## Parameters

All parameters live in `nextflow.config` and can be overridden on the CLI
with `--param value`.

| Parameter        | Default        | Description                                       |
| ---------------- | -------------- | ------------------------------------------------- |
| `--h5ad`         | *required*     | Path to input AnnData (`.h5ad`)                   |
| `--outdir`       | `results`      | Output directory                                  |
| `--celltypes`    | *(auto)*       | Comma-separated subset; omit to use all cell types|
| `--celltype_col` | `cg_cov`       | `obs` column with cell-type labels                |
| `--condition_col`| `Condition`    | `obs` column with condition labels                |
| `--sample_col`   | `sample_id`    | `obs` column with sample ids                      |
| `--contrast_a`   | `SLE`          | Case level                                        |
| `--contrast_b`   | `Healthy`      | Control level                                     |
| `--n_emb`        | `15`           | LEMUR embedding dimension                         |
| `--test_fraction`| `0.5`          | LEMUR test/train split                            |
| `--n_hvg`        | `1000`         | Number of highly variable genes                   |
| `--expr_prop`    | `0.1`          | LIANA expression proportion filter                |
| `--lr_resource`  | `consensus`    | LIANA ligand–receptor resource                    |

---

## Requirements

- Nextflow ≥ 23.10
- Singularity / Apptainer (HPC module: `singularityce` or `singularity`)
- Access to SLURM partition `research` (EMBL-EBI HPC)

---

## Usage

### 1. Build the Singularity images (run once)

```bash
sbatch jobs/build_containers.sh
```

This produces `containers/lemur.sif` and `containers/ccc.sif`. Both are
reused across all subsequent runs.

### 2. Launch the pipeline

```bash
sbatch jobs/run_pipeline.sh /path/to/adata.h5ad results_run1
```

`run_pipeline.sh` is a thin wrapper that calls:

```bash
nextflow run main.nf \
    -profile slurm \
    --h5ad /path/to/adata.h5ad \
    --outdir results_run1 \
    -resume
```

Use `-resume` to continue from cached results after a failure.

### 3. Example — full run

End-to-end example using the default dataset columns (`Condition`: SLE vs
Healthy; `cg_cov` for cell types; `sample_id` for donors):

```bash
# 1. Build images
sbatch jobs/build_containers.sh

# 2. Run the pipeline on the SLE dataset
sbatch jobs/run_pipeline.sh \
    /nfs/research/saezrodriguez/jlinares/metaLupus/data/pp/natimm_pp.h5ad \
    results_lupus
```

### 4. Example — custom dataset / contrast

Override the defaults when your `.h5ad` uses different column names or
condition levels:

```bash
nextflow run main.nf \
    -profile slurm \
    --h5ad data/my_dataset.h5ad \
    --outdir results_custom \
    --celltype_col  cell_type \
    --condition_col disease \
    --sample_col    donor_id \
    --contrast_a    tumor \
    --contrast_b    normal \
    --n_hvg         2000
```

### 5. Example — test on a subset of cell types

Useful for debugging or quick iterations:

```bash
nextflow run main.nf \
    -profile slurm \
    --h5ad /path/to/adata.h5ad \
    --celltypes "B,T4,ncM"
```

---

## Outputs

```
results/
├── pkn/
│   └── lr.csv                       Ligand–receptor resource used
├── lemur/
│   ├── deg_stats_<ct>.csv           LEMUR DEA per cell type
│   ├── deg_neighborhoods_<ct>.csv   Gene → cell neighborhood assignments
│   └── fits/
│       └── fit_<ct>.rds             Fitted LEMUR model (per cell type)
├── ccc/
│   └── lr_res.csv                   Final ligand–receptor interactions
└── pipeline_info/
    ├── report.html                  Execution report
    ├── timeline.html                Per-task timeline
    ├── trace.txt                    Task-level resource usage
    └── dag.svg                      Workflow DAG
```

---

## Resource defaults

Defined in `conf/slurm.config` (override with `-c my.config` or by editing
the process labels):

| Label   | Memory     | Time  | CPUs | Used by               |
| ------- | ---------- | ----- | ---- | --------------------- |
| `lemur` | 240 GB     | 10 h  | 4    | `LEMUR_CT`            |
| `ccc`   | 32 GB      | 2 h   | 2    | `PREPARE_LR`, `GET_CELLTYPES`, `CCC` |

Both labels double their memory/time on retry (`task.attempt`).

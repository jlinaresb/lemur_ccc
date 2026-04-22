# Example config files

This folder contains ready-to-copy `*.config` files that demonstrate how to
run the `lemur_ccc` pipeline with different parameter sets **without
modifying the pipeline itself**. Each file only defines overrides inside a
`params { ... }` block; everything else (profiles, resource labels,
container paths, reporting) is inherited from the top-level
`nextflow.config`.

## How config merging works

Nextflow merges configs in this order (later wins):

1. `nextflow.config` at the pipeline root (defaults)
2. Any file included via `-profile` (e.g. `conf/slurm.config`)
3. Files passed on the CLI with `-c <file>`
4. Parameters passed on the CLI as `--param value`

So a call like

```bash
nextflow run /path/to/lemur_ccc/main.nf \
    -profile slurm \
    -c conf/examples/lupus_default.config \
    --outdir results/run_2026_04_22
```

uses the SLURM profile, applies the example's parameters, and then lets the
CLI-level `--outdir` take precedence over whatever the example file sets.

## Available examples

| File                           | When to use it                                                  |
| ------------------------------ | --------------------------------------------------------------- |
| `minimal.config`               | Only override `h5ad` and `outdir`; everything else stays default|
| `lupus_default.config`         | SLE vs Healthy run, all parameters made explicit                |
| `custom_dataset.config`        | Dataset with non-default column names and a custom contrast     |
| `subset_celltypes.config`      | Restrict the run to a comma-separated list of cell types        |
| `test.config`                  | Fast smoke test (few HVGs, low embedding, 2 cell types)         |
| `external_repo_example.config` | Template for a config kept in another repo that calls this one  |

## Calling the pipeline from another repository

The recommended pattern is to keep your analysis-specific config **in your
own repo** and point Nextflow at the pipeline's `main.nf`:

```
my_analysis_repo/
├── configs/
│   └── my_run.config          ← your overrides
└── jobs/
    └── run.sh                 ← sbatch wrapper
```

Minimal `my_run.config`:

```groovy
params {
    h5ad          = '/abs/path/to/data.h5ad'
    outdir        = 'results/my_run'
    celltype_col  = 'cell_type'
    condition_col = 'disease'
    contrast_a    = 'case'
    contrast_b    = 'control'
}
```

Launch:

```bash
PIPELINE=/nfs/research/saezrodriguez/jlinares/tests/lemur_ccc

nextflow run ${PIPELINE}/main.nf \
    -profile slurm \
    -c configs/my_run.config \
    -resume
```

## Tips

- Always use **absolute paths** for `h5ad`. Nextflow resolves relative paths
  against the launch directory, not the config file location.
- Add `-resume` to reuse cached task outputs after an interrupted run.
- Override resource limits (memory/time) from the caller config by adding a
  `process { withLabel: 'lemur' { memory = ... } }` block — see
  `external_repo_example.config`.
- To see which parameters a config actually sets before launching, dry-run
  with `nextflow config /path/to/lemur_ccc -profile slurm -c my_run.config`.

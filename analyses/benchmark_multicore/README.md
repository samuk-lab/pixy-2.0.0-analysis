# benchmark_multicore → Figure 2

Runtime and peak memory of pixy 2.2.3 against pixy 0.95.01, on 100 simulated 10 Mb
diploid VCFs at 1, 2, 4, 8 and 16 cores. Produces `data/results/all_cells_long.tsv`
(Figure 2a) and `data/results/pixy_mem_*.tsv` (Figure 2b), read by
`../../figures/Figure_2_Performance.R`.

## Scripts

All jobs run under SLURM; timing and memory jobs are pinned to one partition (`intel`) so they are comparable.

| Script | Purpose |
|---|---|
| `00_create_environments.sh` | Build the conda envs in `envs/` |
| `00b_reset_previous_run.sh` | Clear results, pixy output and logs before a rerun (`--yes` to apply); summaries are appended, so stale ones would double every cell |
| `01_simulate_vcfs.sbatch` | Simulate the VCFs with vcfsim |
| `02b_pixy_blocked_array.sbatch` | Timing (Figure 2a): one task runs 0.95.01 and 2.2.3 at 1/2/4/8/16 cores back to back on node-local disk, in an order rotated by seed |
| `02_pixy_old_array.sbatch`, `03_pixy_new_array.sbatch` | Single-cell timing runs for 0.95.01 and 2.2.3 (submit 03 with `03_submit_pixy_new_all.sh`; `03b_submit_pixy_new_fst_only.sh` for F<sub>ST</sub> only) |
| `04_aggregate_summaries.sh` | Collate the timing summaries into `data/results/all_cells_long.tsv` |
| `05_memory_aggregate.sbatch`, `05b_memory_aggregate_old.sbatch` | Peak memory of the whole process tree for 2.2.3 (submit with `05_submit_memory_aggregate.sh`) and 0.95.01 |
| `06_cleanup_vcfs.sbatch` | Remove the simulated VCFs |
| `analysis/01_v2_benchmark.R` | Diagnostic plot of the same data |

`config/pop_map_{1,2}pop.tsv` are the pixy population maps.

## Run order

```bash
bash 00_create_environments.sh           # wait for the env jobs
sbatch 01_simulate_vcfs.sbatch
sbatch 02b_pixy_blocked_array.sbatch     # after 01
bash 04_aggregate_summaries.sh
bash 05_submit_memory_aggregate.sh; sbatch 05b_memory_aggregate_old.sbatch
sbatch 06_cleanup_vcfs.sbatch            # optional, after all timing and memory jobs
```

## Memory

`02`/`03` record `/usr/bin/time -f %M`, the largest single process. `05`/`05b` sample
the whole process group and record its peak total (`Tree_peak_kb`) and largest process
(`Proc_peak_kb`). Figure 2b uses `Tree_peak_kb`.

## Notes

Use the package version in `envs/*.yml`, not `pixy --version`, for releases before
2.2.3: their version strings do not match the package (0.95.01 prints "0.95.0").

The simulated VCFs are not tracked; regenerate them with `01_simulate_vcfs.sbatch`.

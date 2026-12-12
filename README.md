# Dyadic Markov kernels

Reproducibility code and numerical certificates for the binary precision cost of detailed balance on fixed graphs. The package covers the primary 64 patches, the 64-instance size/order sensitivity study, the 64 paired fidelity witnesses, exhaustive small graphs, the weighted-target and bipartite-family checks, and the exact worst-case construction at fixed maximum degree.

The exact-check path uses Python 3.11 or later and its standard library only. It reconstructs graph support from official inputs and checks integer witnesses without solving an optimization problem. The replay path additionally requires NumPy and SciPy. A successful numerical solve is distinguished from an exact feasibility or lower-bound certificate.

## Quick start

Run these commands **from the repository root**. Keep third-party downloads and generated files outside this repository.

```sh
python -B scripts/fetch_inputs.py --output ../network-inputs
python -B scripts/reproduce.py --inputs ../network-inputs --output ../certificate-check --mode check
```

The four downloads come directly from SNAP. Every compressed archive must match the SHA-256 in `config/sources.json`; mismatches are rejected. Choose a new work directory for each invocation of `reproduce.py`. Use ordinary Python without `-O` or `-OO` as the exact routines include assertions. It contains reconstructed supports and node IDs, complete audit outputs, a CSV table collection, and `summary.json`. None is written back to the repository.

Expected archived checks:

| Study | Cases | Strict improvement | Row-certified minima | Bridge-certified minima |
|---|---:|---:|---:|---:|
| Primary precision | 64 | 40 | 46 | 48 |
| Sensitivity precision | 64 | 35 | 52 | 54 |
| Paired fidelity | 64 | 51 lower-TV witnesses | — | — |

The fidelity archive contains 45 numerical optimality reports and 19 time-limit reports. All attained values are independently verified; time-limited values are feasible upper bounds. Small-graph enumeration covers 43 graphs and 801,812 candidate kernels. Further exact checks cover 3,195 weighted reversible constructions and 63 bipartite constructions.

## Analyze the checked records

```sh
python -B scripts/analyze.py --results ../certificate-check --csv
python -B scripts/check_sample.py --results ../certificate-check
```

The first command writes `analysis.json` and CSV tables into the selected results directory. It covers budget feasibility for three to seven bits, overlap of the two size groups, equality and unresolved cases, exact paired distortions, and cumulative counts at five illustrative tolerances. At four bits the archived results give 18 reversible designs, 31 cases feasible only without detailed balance, zero excluded by the bridge bound and 15 open cases. Of the 40 primary patches with certified savings, 38 attained lower distortion at the same width and total stationary holding.

The analysis also checks the two-block extremal construction for every maximum degree from 2 through 65. For each primary kernel it computes the rowwise minimum distortion and records any columns where a subset-sum obstruction rules out every tie choice. All 64 archived cases have such an obstruction at their returned denominators. The reported exclusion counts use both the holding bound and this rowwise bound. An unresolved case may require a stronger certificate.

The second command compares the separately retained optimization sample in `data/replay_sample.json` with the archived check. It verifies hashes of the initial primary and sensitivity numerator vectors and recomputes the paired results from the saved sample matrices. In this sample 12 final matrices and 11 attained distortions differ, even though the same number of paired improvements was found. Solver termination counts were 47 optimal and 17 time-limited, compared with 45 and 19 in the archive. These are observed numerical outcomes. The sample is never used to select or replace the archived witnesses.

## Regenerate the empirical figures

```sh
python -m pip install -r requirements-figures.txt
python -B scripts/plot.py --results ../certificate-check --output ../figures
```

The plotter reads the checked results and writes vector PDFs, PNGs, the corresponding CSV data and `figure_manifest.json` with input hashes. It needs Matplotlib and does not run the optimizer.

| Display | Output stem | Data and marks |
|---|---|---|
| Figure 3 | `precision_all_patches` | One-based patch order, reversible and stationary widths, row bound, and diamonds where the bridge bound is stronger. |
| Figure 4 | `paired_fidelity` | Original distortion against holding, then attained against original distortion. The dashed lines denote equality. |
| Figure S1 | `sensitivity` | Per-source width savings for all settings. Coincident values are offset horizontally. Black bars show the median of the paired differences. |

Figures 1 and 2 are explanatory diagrams in the article source. To inspect a new replay, point `analyze.py` and `plot.py` at its own results directory and choose a separate figures directory.

## Recompute the optimizations

```sh
python -m pip install -r requirements.txt
python -B scripts/reproduce.py --inputs ../network-inputs --output ../optimizer-replay --mode replay
```

The primary width search uses a 30-second cap per width, sensitivity uses 10 seconds, and paired fidelity uses 3 seconds per case. A replay may return a different equally optimal matrix, different timed-out incumbents, or different running times. Its audits verify the returned evidence; archived exact-count assertions apply to `--mode check`, not to performance-sensitive replay values. A timeout is never used as an exact infeasibility proof. There is no mixing, memory, or sampler-speed claim.

Replay uses the newly solved primary matrices as the paired baseline. Even an unchanged width and total holding can give different original distortion. The workflow checks witness validity on each run. The `archive_comparison` field of `summary.json` lists differences in aggregate counts. A match in that field does not imply that all matrices are identical. `theory.json` includes the individual extra bridge certificates. Historical bridge identities and aggregate counts are enforced only for the archive check.

The archive check compares each enumerated small graph with its stored record. Replay additionally calls `study.solve` on each graph, verifies the integer witness and records any width differences in `small_enumeration.json`. With the optimization dependencies installed, the independent per-graph comparison can also run alone.

```sh
python -B scripts/enumerate_small.py --output ../small-solver-check.json --compare-study
```

The two archived environments and post-run HiGHS version queries are listed in `data/environments.json`. `requirements.txt` matches the environment used for the paired fidelity reference. `requirements-sensitivity.txt` records the versions used for the sensitivity reference. Exact checks do not require either environment or access to the original machine.

## Selection and data availability

The primary extraction uses a source-name namespace and 16 disjoint 14-vertex induced patches. Sensitivity uses sizes 10/18, orderings A/B, and four patches per cell. The original ordering seeds are not published. Instead, `config/priority_tables.json.gz` stores the resulting integer priorities needed by the fixed sensitivity traversals; `config/priorities.json` records its checksum and scope. Keys are SHA-256 digests of source/domain/ID tuples, and values are ranks. The table contains all anchor ranks and the neighbor ranks queried by these settings, with no source IDs or seed representation. Selection and an independent audit reconstruct the same 64 sensitivity patches from these priorities. The table supports the four checksum-pinned inputs and declared settings only; it does not define an ordering for new graphs or arbitrary sizes.

Every primary and sensitivity case includes `selection_sha256`, a canonical fingerprint of its selected vertex IDs and induced edges. Reconstruction must match all 128 fingerprints before checking certificates. Fidelity records reference the corresponding primary case by source and zero-based array position; they do not contain a separate selection fingerprint or an explicit index field.

The repository does not redistribute source network archives, source vertex IDs, or induced network edge lists. Numerical certificates contain transition numerator vectors in lexicographic arc order; the order is reconstructed from the downloaded graph and selection protocol. Synthetic small-graph and bipartite examples are included. See `DATA_LICENSES.md`, `docs/protocol.md`, and `docs/data_format.md`.

Cross-size and cross-ordering cells may overlap. In the retained sample, all 32 cross-size pairs matched by source, order and index have a common anchor, and the smaller vertex set is contained in the larger one. These deterministic local workloads are not independent population samples. Frozen priorities change storage representation only; all selected graphs and numerical witnesses are preserved.

## Contents

- `config/`: official source URLs, checksums, and frozen sensitivity priority tables.
- `data/`: numerical reference certificates, expected summary values, and sanitized environment versions.
- `scripts/`: input fetching, reconstruction, optimization, independent exact audits, and theory checks.
- `docs/`: protocol, data schema, and evidence interpretation.
- `SHA256SUMS`: public-file integrity inventory; original downloaded networks have separate checksums in the source configuration.

Publication of this research artifact does not grant rights to the third-party source datasets. Cite the source datasets as specified in `config/sources.json` and the paper associated with this repository when using the research results. No additional software license is specified in this release.

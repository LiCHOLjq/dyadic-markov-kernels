# Dyadic Markov kernels

Reproducibility code and numerical certificates for the binary precision cost of detailed balance on fixed graphs. The package covers the primary 64 patches, the 64-instance size/order sensitivity study, the 64 paired fidelity witnesses, exhaustive small graphs, and the weighted-target and bipartite-family checks.

The exact-check path uses Python 3.11 or later and its standard library only. It reconstructs graph support from official inputs and checks integer witnesses without solving an optimization problem. The replay path additionally requires NumPy and SciPy. A successful numerical solve is distinguished from an exact feasibility or lower-bound certificate.

## Quick start

Run these commands **from the repository root**. Keep third-party downloads and generated files outside this repository.

```sh
python -B scripts/fetch_inputs.py --output ../network-inputs
python -B scripts/reproduce.py --inputs ../network-inputs --output ../certificate-check --mode check
```

The four downloads come directly from SNAP. Every compressed archive must match the SHA-256 in `config/sources.json`; mismatches are rejected. The work directory must not already exist. It contains reconstructed supports and node IDs, complete audit outputs, a CSV table collection, and `summary.json`. None is written back to the repository.

Expected archived checks:

| Study | Cases | Strict improvement | Row-certified minima | Bridge-certified minima |
|---|---:|---:|---:|---:|
| Primary precision | 64 | 40 | 46 | 48 |
| Sensitivity precision | 64 | 35 | 52 | 54 |
| Paired fidelity | 64 | 51 lower-TV witnesses | — | — |

The fidelity archive contains 45 numerical optimality reports and 19 time-limit reports. All attained values are independently verified; time-limited values are feasible upper bounds. Small-graph enumeration covers 43 graphs and 801,812 candidate kernels. Further exact checks cover 3,195 weighted reversible constructions and 63 bipartite constructions.

## Recompute the optimizations

```sh
python -m pip install -r requirements.txt
python -B scripts/reproduce.py --inputs ../network-inputs --output ../optimizer-replay --mode replay
```

The primary width search uses a 30-second cap per width, sensitivity uses 10 seconds, and paired fidelity uses 3 seconds per case. A replay may return a different equally optimal matrix, different timed-out incumbents, or different running times. Its audits verify the returned evidence; archived exact-count assertions apply to `--mode check`, not to performance-sensitive replay values. A timeout is never used as an exact infeasibility proof. There is no mixing, memory, or sampler-speed claim.

The two archived environments and post-run HiGHS version queries are listed in `data/environments.json`. `requirements.txt` matches the environment used for the paired fidelity reference. `requirements-sensitivity.txt` records the versions used for the sensitivity reference. Exact checks do not require either environment or access to the original machine.

## Selection and data availability

The primary extraction uses a source-name namespace and 16 disjoint 14-vertex induced patches. Sensitivity uses sizes 10/18, orderings A/B, and four patches per cell. The original ordering seeds are not published. Instead, `config/priority_tables.json.gz` stores the resulting integer priorities needed by the fixed sensitivity traversals; `config/priorities.json` records its checksum and scope. Keys are SHA-256 digests of source/domain/ID tuples, and values are ranks. The table contains all anchor ranks and the neighbor ranks queried by these settings, with no source IDs or seed representation. Selection and an independent audit reconstruct the same 64 sensitivity patches from these priorities. The table supports the four checksum-pinned inputs and declared settings only; it does not define an ordering for new graphs or arbitrary sizes.

Every primary and sensitivity case includes `selection_sha256`, a canonical fingerprint of its selected vertex IDs and induced edges. Reconstruction must match all 128 fingerprints before checking certificates. Fidelity records reference the corresponding primary case by source and zero-based array position; they do not contain a separate selection fingerprint or an explicit index field.

The repository does not redistribute source network archives, source vertex IDs, or induced network edge lists. Numerical certificates contain transition numerator vectors in lexicographic arc order; the order is reconstructed from the downloaded graph and selection protocol. Synthetic small-graph and bipartite examples are included. See `DATA_LICENSES.md`, `docs/protocol.md`, and `docs/data_format.md`.

Cross-size and cross-ordering cells may overlap. These deterministic local workloads are not independent population samples. Frozen priorities change storage representation only; all selected graphs and numerical witnesses are preserved.

## Contents

- `config/`: official source URLs, checksums, and frozen sensitivity priority tables.
- `data/`: numerical reference certificates, expected summary values, and sanitized environment versions.
- `scripts/`: input fetching, reconstruction, optimization, independent exact audits, and theory checks.
- `docs/`: protocol, data schema, and evidence interpretation.
- `SHA256SUMS`: public-file integrity inventory; original downloaded networks have separate checksums in the source configuration.

Publication of this research artifact does not grant rights to the third-party source datasets. Cite the source datasets as specified in `config/sources.json` and the paper associated with this repository when using the research results. No additional software license is specified in this release.

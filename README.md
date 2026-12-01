# Snakemake-CRISPR: Automated CRISPR/Cas9 gRNA Design & Evaluation Pipeline

[![CI](https://github.com/hasibulhossainsau-netizen/Let_it_flow/actions/workflows/ci.yml/badge.svg)](https://github.com/hasibulhossainsau-netizen/Let_it_flow/actions/workflows/ci.yml)

A **Snakemake** pipeline that designs, validates and ranks specific sgRNAs against antibiotic resistance genes, here the ESBL gene **_blaCTX-M-15_**. It combines PAM scanning, Cas-OFFinder mismatch search, BLAST cross-validation and RNAfold thermodynamics. Runs are deterministic, checksum-verified, schema-validated and logged in a structured format.

> Upgrading? See [REFACTORING_REPORT.md](REFACTORING_REPORT.md) for breaking changes, including a **bug fix that changes RNAfold-derived scores**.

---

## 🛠️ Pipeline

![Workflow DAG](example_output/pipeline_dag.png)

Every intermediate passes a sanity check (`validate_stage`) before the next step uses it.

1. **Validation:** MD5 check of raw inputs (`data/raw/checksums.md5`); FASTA syntax, alphabet, ID and length audit.
2. **PAM scan:** both strands, 20-nt protospacers followed by an SpCas9 `NGG` PAM.
3. **Filtering:** GC 40–75 %, no homopolymer run ≥ 5; seed GC annotated.
4. **Cas-OFFinder:** off-targets up to `max_mismatches` (default 3).
5. **BLASTn (`blastn-short`):** flags partial homologies.
6. **RNAfold:** MFE of spacer + truncated sgRNA scaffold.
7. **Scoring:** weighted score (25 % spacer GC, 20 % seed GC, 25 % MFE, 30 % off-target penalty), verdicts, deterministic ordering.
8. **Export:** colour-coded Excel workbook and CSV per gene.

External-tool rules use `retries: 3`.

## 📈 Example Results

[`example_output/`](example_output/) holds 90 gRNAs for _blaCTX-M-15_, screened against *K. pneumoniae* HS11286 (RefSeq `NC_016845.1` plus plasmids `NC_016838.1`, `NC_016839.1`, `NC_016840.1`, `NC_016841.1`, `NC_016846.1`, `NC_016847.1`, concatenated in that order):

- **TOP CANDIDATES:** 89
- **CANDIDATES:** 1
- **REJECTED:** 0 (no exact off-target)

| Rank | gRNA ID | Spacer (5' → 3') | PAM | Strand | Pos. | MFE (kcal/mol) | Score |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| 1 | `DQ915955_+_406` | `GCTACAGTACAGCGATAACG` | TGG | `+` | 406 | -7.8 | 0.9350 |
| 2 | `DQ915955_-_801` | `TCCGCCGTTTGCGCATACAG` | CGG | `-` | 801 | -8.6 | 0.9282 |
| 3 | `DQ915955_-_336` | `CGAGGTGAAGTGGTATCACG` | CGG | `-` | 336 | -8.7 | 0.9275 |

---

## 🚀 Getting Started

**Requirements:** Linux/WSL2 with conda/mamba, Docker, or Apptainer (≥ 1.0). Tools are pinned in [`envs/crispr_pipeline.yaml`](envs/crispr_pipeline.yaml) (lock file: `envs/crispr_pipeline.lock.yaml`); see [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md).

```bash
git clone https://github.com/hasibulhossainsau-netizen/Let_it_flow.git
cd Let_it_flow

# Pick one:
conda env create -f envs/crispr_pipeline.yaml && conda activate crispr_pipeline
docker build -t crispr-pipeline:latest .
apptainer build crispr-pipeline.sif Singularity.def
```

**Inputs:** put the host genome and target gene FASTA in `data/raw/`, point `config/config.yaml` at them, and record checksums (the pipeline refuses unlisted or modified inputs). The genome is not shipped; fetch it from NCBI.

```bash
md5sum data/raw/<your_genome>.fasta >> data/raw/checksums.md5
```

**Run:**

```bash
snakemake --cores 4 --dry-run         # inspect the job graph
snakemake --cores 4                   # use tools from the active environment
snakemake --cores 4 --use-conda       # or build the pinned env per rule

# Docker
docker run --rm -v "$PWD":/pipeline -w /pipeline --user "$(id -u):$(id -g)" \
    crispr-pipeline:latest snakemake --cores 4

# Apptainer
apptainer exec --bind "$PWD":/pipeline --pwd /pipeline crispr-pipeline.sif snakemake --cores 4
```

> `--use-conda` needs `mamba` or `--conda-frontend conda` (Snakemake 8). Don't pass it inside the containers.

**Outputs:**

| Path | Content |
| :--- | :--- |
| `results/<gene>_final.csv` / `.xlsx` | ranked table / colour-coded workbook |
| `data/processed/<gene>/` | per-gene intermediates |
| `logs/<rule>/<gene>.log` | JSON-lines run log + tool stderr |
| `logs/flags/` | checksum / validation sentinels |

Example: `grep '"level": "ERROR"' logs/*/*.log`.

---

## ⚙️ Configuration

Settings live in [`config/config.yaml`](config/config.yaml) and are validated against [`config/schema.yaml`](config/schema.yaml); unknown keys or out-of-range values fail early.

| Key | Purpose |
| :--- | :--- |
| `genome_fasta`, `target_gene_fasta` | input FASTA files |
| `genes: {name: fasta}` | multi-gene mode (one `{gene}` wildcard each) |
| `checksums_file` | MD5 manifest listing genome and genes |
| `max_mismatches`, `threads`, `seed` | Cas-OFFinder mismatches, parallelism, RNG seed (42) |
| `tools.*`, `validation.*` | Cas-OFFinder device, RNAfold timeout, length/ambiguity limits |
| `guide.*`, `blast.*`, `structure.*` | spacer/PAM/GC rules, BLAST thresholds, scaffold and MFE floor |
| `scoring.*`, `export.*` | weights (sum to 1.0), verdict thresholds, Excel layout |

```yaml
genes:
  blaCTX-M-15: "data/raw/blaCTX-M-15_ref.fasta"
  blaNDM-1:    "data/raw/blaNDM-1_ref.fasta"
```

---

## 🧪 Testing

```bash
pytest tests/unit tests/test_toy_fixtures.py    # fast unit tests (~1 s)
pytest tests/integration                        # toy end-to-end run (uses --use-conda)
GRNA_IT_USE_CONDA=0 pytest tests                # everything, tools already on PATH
```

Unit tests cover scoring, FASTA/config validation, the RNAfold parser, ranking determinism, sanity checks and PAM extraction. The integration test runs the workflow on a synthetic 1 kb genome with a 100 bp gene ([fixtures](tests/data/toy); regenerate with `python tests/make_toy_fixtures.py`) and checks outputs, logs, idempotence and checksum failure. CI ([ci.yml](.github/workflows/ci.yml)) runs all of this plus a Docker test suite on every push to `main` and every PR.

---

## 🧩 How to Extend

Scripts follow one pattern: parse args → `load_config` → `init_script(...)` → work → `run_main(main, name)`. Rules call them via `scripts/run_guarded.sh`.

- **New gene or host:** add the FASTA, list it under `genes:`, add its MD5 to `data/raw/checksums.md5`, run `snakemake`. For another Cas9 variant edit `guide.pam_regex` (group 1 = spacer), `guide.pam_length` and `guide.cas_offinder_pam`; keep `{20}` equal to `guide.spacer_length` (SpCas9: `(?=(.{20}).GG)`).
- **Scoring/filters:** edit `scoring.*` / `guide.*`; to change a score's shape, edit [`scripts/scoring_metrics.py`](scripts/scoring_metrics.py) and its unit tests.
- **Report column:** compute it in `scripts/rank_candidates.py`, add it to `export.columns` and to `scripts/validate_outputs.py`.
- **Other RNA-structure predictor:** subclass `StructurePredictor` in `interfaces/` (`version()`, `predict()`), register it in `STRUCTURE_PREDICTORS`, allow it in `tools.structure_predictor` in the schema, add the binary to the env, and unit-test its parser.
- **Other off-target tool:** `OffTargetSearcher` classes exist, but the Snakefile doesn't dispatch on `tools.off_target_searchers` yet. Add three rules (prep → run with `retries: 3` → parse), merge counts into the per-gene CSV, and gate files with `validate_stage`.
- **New sanity check:** add columns to `CSV_STAGES`/`TEXT_STAGES` in `scripts/validate_outputs.py`, register the file in `CHECKED` and `wildcard_constraints` in `workflow/Snakefile`, make the consumer take `ok("<stage>")`, and add a test.
- **New workflow step:** copy a neighbouring rule (`log`, `threads`, `resources`, `conda`, `retries`, `{GUARD}` shell) and keep logic in `scripts/`.

---

## 📂 Repository Structure

```
├── config/            # config.yaml (parameters, inputs), schema.yaml (validation)
├── workflow/Snakefile # rules, {gene} wildcard, retries, sanity gates
├── scripts/           # numbered pipeline steps, rank/export, scoring, validation, utils/
├── interfaces/        # pluggable tool back ends (RNAfold, Cas-OFFinder, BLASTn)
├── envs/              # pinned environment + lock file
├── tests/             # unit tests, toy fixtures, integration test
├── docs/ENVIRONMENT.md
├── Dockerfile, Singularity.def
├── .github/workflows/ci.yml
├── data/raw/          # inputs + checksums.md5
├── example_output/    # reference results and DAG
└── REFACTORING_REPORT.md
```

## 🎓 Reuse

To target another resistance gene (e.g. *NDM-1*, *mcr-1*) or host, update `config/config.yaml` (see **How to Extend**); `snakemake` then produces a ranked Excel report per target.

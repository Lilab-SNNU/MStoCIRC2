# MStoCIRC2

`MStoCIRC2` is a command-line proteogenomics toolkit for discovering, validating, and quantifying protein-coding circular RNAs (circRNAs) from mass-spectrometry (MS) data.

## Installation

### Recommended: Conda environment

```bash
git clone https://github.com/Lilab-SNNU/MStoCIRC2.git
cd MStoCIRC2
conda env create -f conda_env.yaml
conda activate mstocirc2
mstocirc2 --help
```

`conda_env.yaml` installs Python 3.10–3.12, the Python dependencies listed in `requirements.txt`, the R runtime and Bioconductor packages used by `dea`, and core CLI tools (`bedtools`, `diamond`, `seqkit`, `jq`, `perl`, `openjdk`).

### Pip installation

```bash
pip install -r requirements.txt
pip install -e .
mstocirc2 --help
```

Use pip only if you already manage external dependencies (`bedtools`, `diamond`, FragPipe, DIA-NN, and the R runtime for `dea`) separately.

## External Runtime Requirements

- **FragPipe** (`search`, `quant`, `nonquant`): Install [FragPipe](https://fragpipe.nesvilab.org/) and manually place the academic-license tools [MSFragger](https://msfragger.nesvilab.org/), [IonQuant](https://ionquant.nesvilab.org/), and [diaTracer](https://diatracer.nesvilab.org/) under `<fragpipe_root>/tools/` (or pass `-td/--tools-dir`).
- **DIA Python packages** (DIA workflows only): The interpreter passed via `-py/--python-bin` (or `MSTOCIRC2_FRAGPIPE_PYTHON`) must provide `fragpipe-speclib`, `easypqp`, and `lxml`. It can be separate from the `mstocirc2` environment.
- **Translation-potential predictors** (`eval`):
  - **DeepCircM6A** (m6A scoring) and **TranslationAI** (nuclear TIS scoring in `orf`) are bundled and run via `torch`.
  - **DeepCIP** (IRES scoring) is optional and installed externally from [DeepCIP](https://github.com/zjupgx/DeepCIP.git) (with [ViennaRNA](https://github.com/ViennaRNA/ViennaRNA) and [Seqkit](https://bioinf.shenwei.me/seqkit/download/)). Pass `-dc/--deepcip-path` and `-dp/--deepcip-python` (or `MSTOCIRC2_DEEPCIP_PATH` / `MSTOCIRC2_DEEPCIP_PYTHON`) when it uses a separate environment.
- **R runtime** (`dea`): `R >= 4.3` with `Rscript` on `PATH` and packages `limma`, `DEqMS`, `proDA`, `pcaMethods`, `ROTS`, and `rrcovNA`.

## Modules and Usage

The pipeline provides four standalone modules (`orf`, `search`, `eval`, `dea`) and two integrated end-to-end workflows (`quant`, `nonquant`). Reference outputs for `orf`, `eval`, and `dea` are included under `examples/output/`. Run `mstocirc2 <command> -h` for all flags.

### 1. `orf` — Circular ORF Prediction and Search Database Export

- Accepts full-length circRNA FASTA (`-cs`, optional `-ci`) or genome/GFF coordinates (`-ds`, `-dg`) with `find_circ`, `CIRCexplorer`, or `CIRI` outputs.
- Distinguishes nuclear, chloroplast, and mitochondrial origins with kingdom-specific genetic codes (`--kingdom plant|animal`), handles rolling-circle translation without artificial stop ends, and prioritizes initiation sites by annotated parent CDS start, canonical `ATG`, and non-`ATG` starts with `TranslationAI`, Kozak PWM, or Shine-Dalgarno tie-breaking.
- Filters out linear-proteome `I=L` exact matches (`-cp`), exports BSJ-focused cORF windows with mapping and TIS tables (`circRNA_ORF_mapping.tsv`, `circRNA_all_inframe_tis.tsv`, `orf_db_manifest.json`), and optionally supports custom/multiple proteases (`-ez`) and prebuilt FragPipe target-decoy databases (`-rp`).

```bash
mstocirc2 orf \
  -cs examples/input/circRNA_sequences.fasta \
  -cp examples/input/canonical_protein.fasta \
  --kingdom animal \
  -o results_orf
```

### 2. `search` — FragPipe Database Searching

- Automatically reuses matching ORF-stage prebuilt databases via `orf_db_manifest.json` (`-cp` can then be omitted), or assembles `decoys-contam-database.fasta` from cORFs, canonical proteins, and bundled contaminants.
- Applies UniProt-order FASTA tags (`PE=2 SV=1` for cORFs; `PE=1 SV=1` for canonical/contaminant entries) and generates cleavage-preserving pseudo-reverse `rev_` decoys matched to the active protease rules.
- Normalizes four-column FragPipe manifests, selects built-in DDA or DIA workflow templates when `-wf` is omitted, and executes FragPipe natively in `--headless` mode.

```bash
mstocirc2 search \
  -co results_orf \
  -cp examples/input/canonical_protein.fasta \
  -mf /path/to/manifest.fp-manifest \
  -fb /path/to/fragpipe/bin/fragpipe \
  -o results_search
```

### 3. `eval` — Translation Evidence Evaluation

- Parses peptide tables from FragPipe (`peptide.tsv`, `combined_peptide.tsv`), MS-GF+, and summary formats while excluding `contam_`, `rev_`, `sp|`, and `tr|` entries and reading nearby `.workflow` files when present.
- Removes canonical-proteome background peptides via `diamond blastp`, strictly validates cross-BSJ support (`BSJ_Spanning=yes`, `Min_Overhang >= 2`), crop-boundary cleavage integrity, and artificial N-terminal acetylation, and logs every rejected peptide with reason codes in `circ_peptide_filtered_out.tsv`.
- Integrates optional `DeepCIP` IRES and bundled `DeepCircM6A` m6A predictions with peptide support to rank cORFs in `circ_translation_evidence.tsv`, and generates coverage and circular-ORF plots (`Peptide_coverage_map/`, `circRNA_ORF_map/`).

```bash
mstocirc2 eval \
  -fi examples/output/orf \
  -ms examples/input/peptide.tsv \
  -cp examples/input/canonical_protein.fasta \
  -o results_eval
```

### 4. `dea` — Differential Expression and Enrichment Analysis

- Filters linear-homology peptides using `circ_translation_evidence.tsv` (`-cr`), performs low-detection filtering and peptide-to-protein roll-up (`directLFQ` or TMT abundance), and generates quantitative matrices and reports.
- Provides acquisition-specific presets (`-st`: `diann-dia`, `fragpipe-dda`, `fragpipe-tmt`, `maxquant-dda`, `maxquant-tmt`, `spectronaut-dia`, `generic`) backed by R imputation and differential testing (`limma`, `DEqMS`, `ROTS`, `proDA`).
- Produces volcano plots, circRNA–mRNA co-expression proxy gene lists, and GO/KEGG enrichment tables and plots for any bundled KEGG organism (`-org`, e.g. `hsa`, `mmu`, `ath`).

```bash
mstocirc2 dea \
  -pm examples/input/peptide_matrix.tsv \
  -cr examples/output/eval/circ_translation_evidence.tsv \
  -de examples/input/design.txt \
  -st diann-dia \
  -org mmu \
  -o results_dea
```

### 5. `quant` — End-to-End Quantitative Workflow

- Chains `orf -> search -> eval -> dea` in one command, writing stage outputs to `orf/`, `search/`, `eval/`, and `dea/` subdirectories.
- Automatically reconstructs the two-condition DEA design table from the FragPipe manifest or DIA `experiment_annotation.tsv`.

```bash
mstocirc2 quant \
  -cs examples/input/circRNA_sequences.fasta \
  -cp examples/input/canonical_protein.fasta \
  -mf /path/to/manifest.fp-manifest \
  -fb /path/to/fragpipe/bin/fragpipe \
  -st diann-dia \
  -org mmu \
  -o results_quant
```

### 6. `nonquant` — End-to-End Identification Workflow

- Chains `orf -> search -> eval` in one command for label-free discovery or mixed DDA/DIA cohorts, writing stage outputs to `orf/`, `search/`, and `eval/` subdirectories.
- Supports optional `-rp`, `-ez`, custom `-wf`, and external `DeepCIP` arguments just like the standalone modules.

```bash
mstocirc2 nonquant \
  -cs examples/input/circRNA_sequences.fasta \
  -cp examples/input/canonical_protein.fasta \
  -mf /path/to/manifest.fp-manifest \
  -fb /path/to/fragpipe/bin/fragpipe \
  -o results_nonquant
```

## Documentation

- [Output Reference](docs/output-reference.md): directory layouts, output files, manifest fields, column definitions, and `Filter_Reason` codes for all modules.

## License

`MStoCIRC2` source code is licensed under the [MIT License](LICENSE). Bundled `TranslationAI` model weights are separately licensed under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/); see [TranslationAI-NOTICE.txt](src/mstocirc2/ORF/TranslationAI-NOTICE.txt) for attribution and conversion details.

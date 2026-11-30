# MStoCIRC2

`MStoCIRC2` is a command-line proteogenomics toolkit for discovering, validating, and quantifying protein-coding circular RNAs from mass-spectrometry data.

## What It Does

- `mstocirc2 orf`: predict circRNA ORFs, apply enzyme-aware BSJ cropping and homology filtering, export circRNA-aware FASTA/mapping/manifest files, and optionally prebuild target-decoy FragPipe search databases
- `mstocirc2 search`: reuse matching ORF-stage prebuilt search databases or assemble a circRNA-aware target-decoy database, and launch FragPipe workflows
- `mstocirc2 eval`: strictly validate BSJ-spanning peptides (`min_overhang >= 2`, cleavage-boundary and truncated N-terminal acetylation checks), audit filtered-out peptides, and score circRNA translation potential using IRES, m6A, and peptide-support evidence
- `mstocirc2 dea`: perform quantitative filtering, protein roll-up, differential expression analysis (DEA), correlation analysis, and enrichment for circRNA-derived candidates
- `mstocirc2 nonquant`: run `orf -> search -> eval` in one command
- `mstocirc2 quant`: run `orf -> search -> eval -> dea` in one command

## Installation

### Recommended: conda environment from the repository root

```bash
git clone https://github.com/mikrokosmosV/MStoCIRC2.git
cd MStoCIRC2
conda env create -f conda_env.yaml
conda activate mstocirc2
mstocirc2 --help
```

This is the simplest installation path for most users. `conda_env.yaml` installs:

- the tested Python runtime for `MStoCIRC2`
- the core Python packages listed in `requirements.txt`
- the R runtime used by `mstocirc2 dea`
- core command-line tools used directly by the pipeline, including `bedtools`, `diamond`, and `openjdk`

### Pip installation into an existing environment

```bash
pip install -r requirements.txt
pip install -e .
mstocirc2 --help
```

Use the pip route only if you already manage your own Python environment. It installs the Python package layer only. External tools such as `bedtools`, `diamond`, FragPipe, DIA-NN, and the optional R runtime must already be available separately.

## Runtime Requirements

- Core runtime dependencies are centralized in `conda_env.yaml`, `requirements.txt`, and the bundled DEA helper installers. Representative components include `diamond` for sequence/background filtering, `torch` for bundled `DeepCircM6A` inference, and the R package stack used by `mstocirc2 dea` for differential analysis and downstream enrichment.
- External tools such as FragPipe, DIA workflow Python packages, and DeepCIP must be installed and managed by the user. They do not need to live in the same environment as `mstocirc2`, because the CLI can call site-specific executables, tool directories, and Python interpreters through command-line parameters.

### FragPipe runtime

`MStoCIRC2` uses [FragPipe](https://fragpipe.nesvilab.org/) for the `search`, `nonquant`, and `quant` stages.

Important note:

- Before running FragPipe, users must manually download the academic-license tools [MSFragger](https://msfragger.nesvilab.org/), [IonQuant](https://ionquant.nesvilab.org/), and [diaTracer](https://diatracer.nesvilab.org/) and place them under the FragPipe `tools/` directory (inferred automatically from `<fragpipe_root>/tools` or supplied explicitly through `-td/--tools-dir`).

### DIA-specific Python runtime

For DIA workflows, the FragPipe Python selected by `-py/--python-bin`, `MSTOCIRC2_FRAGPIPE_PYTHON`, or the current `mstocirc2` interpreter must already provide:

- `fragpipe-speclib`
- `easypqp`
- `lxml`

These packages must be installed by the user in the Python environment that FragPipe will actually use. That interpreter can be different from the one used to run `mstocirc2`.

### Translation-potential scoring

- `DeepCIP` for IRES-related scoring
- bundled `DeepCircM6A` inference assets, which require `torch` in the Python environment running `mstocirc2 eval`

`DeepCIP` is an external dependency and must be installed by the user. If it is unavailable, the main workflow still runs, but translation-potential scoring in `circ_translation_evidence.tsv` is less complete.

`MStoCIRC2` does not require DeepCIP to share the same Python environment as the main CLI. If your DeepCIP installation only works with a separate Python, pass that interpreter through `-dp/--deepcip-python` (or `MSTOCIRC2_DEEPCIP_PYTHON`) and pass the DeepCIP directory via `-dc/--deepcip-path` (or `MSTOCIRC2_DEEPCIP_PATH`).

DeepCIP upstream resources:

- code repository: [DeepCIP](https://github.com/zjupgx/DeepCIP.git)
- ViennaRNA official repository: [ViennaRNA](https://github.com/ViennaRNA/ViennaRNA)
- Seqkit download page: [Seqkit](https://bioinf.shenwei.me/seqkit/download/)

For the full upstream installation guide, use the official DeepCIP repository directly.

## Key Pipeline Features

### Enzyme-aware BSJ ORF cropping and prebuilt databases (`orf`)

- **Protease-aware BSJ cropping (`-ez/--enzyme`, `-fl/--flank-aa-len`)**: For each selected BSJ translation event, `mstocirc2 orf` extends upstream and downstream from the BSJ until at least `4` enzyme cleavage sites are crossed and at least `-fl/--flank-aa-len` amino acids (default: `35`) are covered on each side, falling back to the ORF terminus when fewer sites or residues exist.
- **Multi-enzyme support**: `-ez/--enzyme` accepts one or more comma- or space-separated proteases (default: `trypsin`). When multiple enzymes are supplied, `MStoCIRC2` exports per-enzyme FASTA pairs (`circRNA_bsj_corf_<enzyme>.fasta` and `circRNA_bsj_corf_<enzyme>_nt.fasta`), primary-enzyme compatibility copies (`circRNA_bsj_corf.fasta` and `circRNA_bsj_corf_nt.fasta`, using `trypsin` if included or the first enzyme otherwise), a unified `circRNA_ORF_mapping.tsv`, and `orf_db_manifest.json`.
- **Optional prebuilt FragPipe reference databases (`-rp/--ref-proteome`)**: Kept separate from `-cp/--canonical-protein` (which is used for linear-homology filtering). When `-rp/--ref-proteome` is supplied to `orf`, `nonquant`, or `quant`, `MStoCIRC2` prebuilds ready-to-search target-decoy databases (`decoys-contam-database.fasta` for single-enzyme runs, or `decoys-contam-database_<enzyme>.fasta` for multi-enzyme runs) combining circRNA ORFs, reference proteome sequences, bundled contaminants, and methionine-retaining `rev_` reverse decoys, and records them in `orf_db_manifest.json`.

Supported proteases and aliases for `-ez/--enzyme`:

| Canonical Name | `cut` | `nocut` | `sense` | Accepted Aliases |
| --- | --- | --- | --- | --- |
| `trypsin` | `KR` | `P` | `C` | `trp`, `trypsin`, `stricttrypsin`, `kr` |
| `trypsin_nop` | `KR` | _(none)_ | `C` | `trypsin_nop`, `trypsinnop`, `trypsin_relaxed`, `trypsinrelaxed`, `trypsin/p`, `trypsin_p` |
| `lysc` | `K` | _(none)_ | `C` | `lysc`, `lys-c`, `lys_c`, `k` |
| `legumain` | `ND` | _(none)_ | `C` | `legumain`, `leg`, `nd` |
| `gluc` | `ED` | _(none)_ | `C` | `gluc`, `glu-c`, `glu_c`, `v8`, `ed` |
| `aspn` | `D` | _(none)_ | `N` | `aspn`, `asp-n`, `asp_n`, `d` |
| `chymotrypsin` | `FYWL` | `P` | `C` | `chymo`, `chymotrypsin`, `fywl` |
| `argc` | `R` | _(none)_ | `C` | `argc`, `arg-c`, `arg_c`, `r` |

### Automatic prebuilt database reuse and UniProt header tagging (`search`, `nonquant`, `quant`)

- **Prebuilt database detection**: In `mstocirc2 search`, `-co/--circ-orf` accepts a circRNA ORF FASTA file, an ORF output directory, or a prebuilt reference database FASTA. `MStoCIRC2` reads the protease definition from the active FragPipe `.workflow` file and automatically resolves the matching prebuilt database via `orf_db_manifest.json` (or `decoys-contam-database*.fasta`), skipping duplicate database assembly.
- **Optional `-cp` in `search`**: `-cp/--canonical-protein` is optional in `mstocirc2 search` whenever `-co/--circ-orf` resolves to a prebuilt reference database. When no prebuilt database is available, `-cp/--canonical-protein` is required and `MStoCIRC2` assembles `decoys-contam-database.fasta` in the search output directory using the workflow-matched ORF FASTA.
- **UniProt-order FASTA header tags**: Assembled target-decoy databases normalize existing `PE=` and `SV=` tokens and tag headers in UniProt order: `PE=2 SV=1` for circRNA ORFs (targets and `rev_` decoys) and `PE=1 SV=1` for canonical/reference proteins and bundled contaminants (targets and `rev_` decoys).

### Strict BSJ and cleavage-boundary evaluation (`eval`)

- **Modification and workflow awareness**: `mstocirc2 eval` parses peptide modifications from single-group FragPipe `peptide.tsv`, multi-group `combined_peptide.tsv`, MS-GF+, and summary tables, and discovers nearby FragPipe `.workflow` files to apply workflow protease (`cut`, `nocut`, `sense`), `num_enzyme_termini` (`ntt`), and `clip_nTerm_M` rules.
- **Strict retention criteria**: Retained peptides in `circ_peptide.tsv` and `circ_translation_evidence.tsv` must satisfy `BSJ_Spanning=yes`, have a minimum flanking overhang of `>= 2` amino acids on both sides of the BSJ (`Min_Overhang >= 2`), lack artifactual protein N-terminal acetylation (`42.0106` / `UniMod:1` / `Acetyl`) at an artificial cropped ORF N-terminus, and respect valid proteolytic cleavage boundaries on the full-length source ORF when touching an artificial cropping boundary.
- **Multi-enzyme mapping and filtered-out audit**: Multi-enzyme search ORFs are mapped back to their unified full-length `Source_ORF` via `circRNA_ORF_mapping.tsv`. Every rejected peptide record is logged in `circ_peptide_filtered_out.tsv` with its `BSJ_Spanning` flag, `Min_Overhang`, `Modifications`, and `Filter_Reason`.

## Quick Start

### End-to-end workflows

Non-quantitative integrated workflow (`orf -> search -> eval`):

```bash
mstocirc2 nonquant \
  -cs examples/input/circRNA_sequences.fasta \
  -cp examples/input/canonical_protein.fasta \
  -mf /path/to/manifest.fp-manifest \
  -fb /path/to/fragpipe/bin/fragpipe \
  -py python \
  -o results_nonquant
```

Quantitative integrated workflow (`orf -> search -> eval -> dea`) with optional protease selection and prebuilt search database:

```bash
mstocirc2 quant \
  -cs examples/input/circRNA_sequences.fasta \
  -cp examples/input/canonical_protein.fasta \
  -rp /path/to/reference_proteome.fasta \
  -ez trypsin \
  -mf /path/to/manifest.fp-manifest \
  -fb /path/to/fragpipe/bin/fragpipe \
  -py python \
  -o results_quant
```

### Stage-by-stage examples

ORF prediction with default trypsin cropping (`-fl 35`):

```bash
mstocirc2 orf \
  -cs examples/input/circRNA_sequences.fasta \
  -cp examples/input/canonical_protein.fasta \
  -o results_orf
```

Multi-enzyme ORF prediction with prebuilt FragPipe search reference databases:

```bash
mstocirc2 orf \
  -cs examples/input/circRNA_sequences.fasta \
  -cp examples/input/canonical_protein.fasta \
  -ez trypsin,lysc,legumain \
  -rp /path/to/reference_proteome.fasta \
  -o results_orf_multi
```

Database search assembling `decoys-contam-database.fasta` from ORF FASTA and canonical proteome:

```bash
mstocirc2 search \
  -co results_orf/circRNA_bsj_corf.fasta \
  -cp examples/input/canonical_protein.fasta \
  -mf /path/to/manifest.fp-manifest \
  -fb /path/to/fragpipe/bin/fragpipe \
  -o results_search
```

Database search reusing an ORF-stage prebuilt reference database (`-cp` omitted):

```bash
mstocirc2 search \
  -co results_orf_multi \
  -wf /path/to/custom.workflow \
  -mf /path/to/manifest.fp-manifest \
  -fb /path/to/fragpipe/bin/fragpipe \
  -o results_search_prebuilt
```

Translation evidence evaluation:

```bash
mstocirc2 eval \
  -fi examples/output/orf \
  -ms examples/input/peptide.tsv \
  -cp examples/input/canonical_protein.fasta \
  -o results_eval
```

Downstream differential expression and enrichment analysis:

```bash
mstocirc2 dea \
  -pm examples/input/peptide_matrix.tsv \
  -cr examples/output/eval/circ_translation_evidence.tsv \
  -de examples/input/design.txt \
  -st generic \
  -o results_dea
```

Reference example outputs for the `orf`, `eval`, and `dea` stages are provided under `examples/output/`.

## Documentation

- [Output Reference](docs/output-reference.md): complete guide to directory layouts, output files, manifest schemas, column definitions, and filtering reason codes across all modules.

## License

This project is distributed under the MIT License.

from __future__ import annotations

import argparse
import logging
from pathlib import Path
import re
from typing import Any, List

from ..cli_ui import CLIHelpFormatter, branded_description, help_block, join_blocks
from ..core import CLIUsageError, make_default_module_output_dir, module_file_log
from .bsj_truncator import postprocess_orf_records
from .tis_selection import MUT_ATG_THRESHOLD, archive_tis, choose_starts, group_candidates
from .circular_translator import translate_circ_orfs
from .enzyme_rules import DIGEST_OPTIONS, MIN_OVERHANG, add_digest_options, parse_enzyme_arg
from .genome_extractor import extract_sequences
from .sequence_exporter import (
    cleanup_intermediate_files,
    write_multi_enzyme_outputs,
    write_orf_db_manifest,
)

log = logging.getLogger("ORF")
DEFAULT_START_CODONS = ["ATG", "TTG", "CTG", "GTG"]


def add_orf_subparser(subparsers: argparse._SubParsersAction) -> argparse.ArgumentParser:
    epilog = join_blocks(
        help_block(
            "Input Modes",
            [
                "  Sequence mode: provide '--circ-seq' and optionally '--circ-info'.",
                "  Genome mode: provide '--dna-seq', '--dna-gff', and at least one circRNA source "
                "from '--circ-info', '--find-circ', '--circexplorer', or '--ciri'.",
            ],
        ),
        help_block(
            "Examples",
            [
                "  mstocirc2 orf -cs circ.fasta -cp canonical.fasta -o out_orf",
                "  mstocirc2 orf -cs circ.fasta -cp canonical.fasta -ez trypsin,lysc,legumain -rp proteome.fasta -o out_orf",
                "  mstocirc2 orf -ds genome.fa -dg genome.gtf -fc find_circ.txt -cp canonical.fasta -o out_orf",
            ],
        ),
    )
    parser = subparsers.add_parser(
        "orf",
        help="circRNA ORF prediction and BSJ-aware sequence export",
        formatter_class=CLIHelpFormatter,
        description=branded_description(
            "Predict circRNA ORFs, apply enzyme-aware BSJ truncation and deduplication, and export the FASTA, "
            "mapping, and optional search reference database files required by downstream modules.",
            "mstocirc2 orf [-cp <FILE>] [sequence-mode options | genome-mode options] [options]",
        ),
        epilog=epilog,
    )
    parser.set_defaults(runner=run_orf_prediction)
    parser.add_argument(
        "-o",
        "--output-dir",
        dest="out_circ_file",
        metavar="<DIR>",
        default=None,
        help=(
            "Directory for ORF-stage outputs. If omitted, MStoCIRC2 creates "
            "'MStoCIRC2_orf_YY-MM-DD.N' under the current working directory."
        ),
    )

    req = parser.add_argument_group("Core inputs")
    req.add_argument(
        "-cp",
        "--canonical-protein",
        dest="canonical_protein",
        metavar="<FILE>",
        nargs="+",
        default=None,
        help="One or more canonical linear proteome FASTA files used for homology filtering.",
    )
    req.add_argument(
        "-rp",
        "--ref-proteome",
        dest="ref_proteome",
        metavar="<FILE>",
        nargs="+",
        default=None,
        help=(
            "Optional reference proteome FASTA file(s) used to build ready-to-search target-decoy "
            "reference database(s) alongside ORF FASTA outputs. Separate from '-cp/--canonical-protein'."
        ),
    )
    seq = parser.add_argument_group("Sequence-input mode")
    seq.add_argument(
        "-cs",
        "--circ-seq",
        dest="circ_seq_file",
        metavar="<FILE>",
        default="none",
        help="Path to the full-length mature circRNA FASTA file.",
    )
    seq.add_argument(
        "-ci",
        "--circ-info",
        dest="circ_info",
        metavar="<FILE>",
        default="none",
        help="Path to the circRNA annotation table used for gene and strand annotation.",
    )

    genome = parser.add_argument_group("Genome-based mode")
    genome.add_argument(
        "-ds",
        "--dna-seq",
        dest="dna_seq",
        metavar="<FILE>",
        default=None,
        help="Path to the reference genome FASTA file.",
    )
    genome.add_argument(
        "-dg",
        "--dna-gff",
        dest="dna_gff",
        metavar="<FILE>",
        default=None,
        help="Path to the reference genome GFF or GTF annotation file.",
    )
    genome.add_argument(
        "-fc",
        "--find-circ",
        dest="find_circ",
        metavar="<FILE>",
        default="none",
        help="Path to the find_circ result file.",
    )
    genome.add_argument(
        "-ce",
        "--circexplorer",
        dest="circexplorer",
        metavar="<FILE>",
        default="none",
        help="Path to the CIRCexplorer result file.",
    )
    genome.add_argument(
        "-ciri",
        "--ciri",
        dest="CIRI",
        metavar="<FILE>",
        default="none",
        help="Path to the CIRI result file.",
    )

    opt = parser.add_argument_group("ORF settings")
    opt.add_argument(
        "-ez",
        "--enzyme",
        dest="enzyme",
        metavar="<ENZYME>",
        nargs="+",
        default=None,
        help=(
            "One or more proteases (comma- or space-separated) for enzyme-aware BSJ truncation, "
            "for example 'trypsin,lysc,legumain'. Supported: trypsin, trypsin_nop, lysc, legumain, gluc, aspn, "
            "chymotrypsin, argc. Default: trypsin."
        ),
    )
    opt.add_argument(
        "-sc",
        "--start-codon",
        dest="start_codon",
        metavar="<CODON_LIST>",
        default=None,
        help=(
            "Comma-separated DNA start codons used for ORF prediction, for example "
            f"'ATG,TTG,CTG,GTG'. Default: {','.join(DEFAULT_START_CODONS)}."
        ),
    )
    opt.add_argument(
        "--kingdom",
        choices=("plant", "animal"),
        default="plant",
        help="Genetic code and initiation rules. Default: plant.",
    )
    add_digest_options(opt)
    return parser


def _resolve_output_dir(value: str | None) -> Path:
    if value and value.strip():
        output_dir = Path(value).expanduser()
        output_dir.mkdir(parents=True, exist_ok=True)
        return output_dir
    return make_default_module_output_dir("orf")


def _validate_orf_inputs(args: argparse.Namespace) -> bool:
    use_sequence_mode = args.circ_seq_file != "none"
    if use_sequence_mode:
        return True

    if not args.dna_seq or not args.dna_gff:
        raise CLIUsageError(
            "Genome-based ORF prediction requires '--dna-seq' and '--dna-gff' when '--circ-seq' is not provided."
        )
    if all(getattr(args, name) == "none" for name in ("circ_info", "find_circ", "circexplorer", "CIRI")):
        raise CLIUsageError(
            "Provide at least one circRNA source via '--circ-info', '--find-circ', '--circexplorer', or '--ciri'."
        )
    return False


def _parse_start_codon_list(raw_values: str | None) -> list[str]:
    if raw_values is None:
        return list(DEFAULT_START_CODONS)
    if re.search(r"\s", raw_values):
        raise CLIUsageError(
            "Invalid '--start-codon' value. Use comma-separated DNA codons, for example: ATG,TTG,CTG,GTG."
        )

    start_codons: list[str] = []
    for codon in raw_values.split(","):
        normalized = codon.strip().upper()
        if not normalized:
            continue
        if not re.fullmatch(r"[ACGT]{3}", normalized):
            raise CLIUsageError(
                f"Invalid start codon '{normalized}'. Start codons must be 3-base DNA codons using A/C/G/T."
            )
        if normalized not in start_codons:
            start_codons.append(normalized)

    if not start_codons:
        raise CLIUsageError("At least one valid start codon must be provided via '--start-codon'.")
    return start_codons


def _normalize_ref_proteome_arg(raw_value: Any) -> List[str]:
    if raw_value is None:
        return []
    if isinstance(raw_value, str):
        stripped = raw_value.strip()
        if not stripped or stripped.lower() == "none":
            return []
        return [stripped]
    paths: List[str] = []
    for item in raw_value:
        if item is None:
            continue
        stripped = str(item).strip()
        if stripped and stripped.lower() != "none":
            paths.append(stripped)
    return paths


def run_orf_prediction(args: Any) -> int:
    use_sequence_mode = _validate_orf_inputs(args)
    limits = {k: getattr(args, k, v) for k, v in DIGEST_OPTIONS.items()}
    limits["min_overhang"] = MIN_OVERHANG
    if limits["max_missed_cleavages"] < 0 or not 1 <= limits["min_pep_len"] <= limits["max_pep_len"]:
        raise CLIUsageError("Invalid peptide length or missed cleavage limits.")
    start_codon_list = _parse_start_codon_list(args.start_codon)
    try:
        enzymes = parse_enzyme_arg(getattr(args, "enzyme", None))
    except ValueError as exc:
        raise CLIUsageError(str(exc)) from exc

    ref_proteome_list = _normalize_ref_proteome_arg(getattr(args, "ref_proteome", None))
    for rp_path in ref_proteome_list:
        if not Path(rp_path).expanduser().is_file():
            raise FileNotFoundError(f"Reference proteome FASTA not found: '{rp_path}'.")

    flank = limits["max_pep_len"]
    output_dir = _resolve_output_dir(args.out_circ_file)
    args.out_circ_file = str(output_dir)
    output_prefix = f"{output_dir.as_posix()}/"
    protein_ref_list = _normalize_ref_proteome_arg(args.canonical_protein)

    with module_file_log(output_dir):
        mode_label = "sequence-input mode" if use_sequence_mode else "genome-based mode"
        log.info("ORF stage started in %s", mode_label)
        log.info("Output directory: %s", output_dir.resolve())
        log.info("Start codons: %s", ",".join(start_codon_list))
        log.info("Proteases: %s", ",".join(enzymes))

        log.info("Peptide constraints: %s", limits)
        kingdom = getattr(args, "kingdom", "plant")
        log.info("Kingdom: %s", kingdom)
        circ_meta = extract_sequences(args, output_prefix)

        raw_records = translate_circ_orfs(
            fasta_path=f"{output_prefix}circRNA_full_length.fasta",
            min_orf_len=limits["min_pep_len"],
            start_codons=start_codon_list,
            circ_meta=circ_meta,
            kingdom=kingdom,
            max_pep_len=limits["max_pep_len"],
        )

        groups = group_candidates(raw_records, flank, start_codon_list)
        selected = choose_starts(groups, flank, kingdom)
        archive = output_dir / "circRNA_all_inframe_tis.tsv"
        archive_tis(archive, groups, selected)
        is_multi_enzyme = len(enzymes) > 1
        primary_enzyme = "trypsin" if "trypsin" in enzymes else enzymes[0]
        enzyme_records: dict[str, list[dict[str, Any]]] = {}

        for ez in enzymes:
            tag_enzyme = is_multi_enzyme or (ez != "trypsin")
            log.info("Applying enzyme-aware BSJ truncation (%s).", ez)
            retained = postprocess_orf_records(
                raw_records,
                flank,
                start_codon_list=start_codon_list,
                enzyme_name=ez,
                limits=limits,
                references=protein_ref_list + ref_proteome_list,
                tag_enzyme=tag_enzyme,
                selection=(groups, selected),
            )
            log.info(
                "Retained mappings: %d. Unique sequences: %d",
                len(retained),
                len({r["sequence"] for r in retained}),
            )
            enzyme_records[ez] = retained

        export_info = write_multi_enzyme_outputs(output_prefix, enzyme_records, primary_enzyme)
        extra_kept = list(export_info["kept_files"])
        reference_databases: dict[str, str] = {}

        if ref_proteome_list:
            from ..Search.fasta_assembler import assemble_database

            ref_input: Any = ref_proteome_list[0] if len(ref_proteome_list) == 1 else ref_proteome_list
            for ez in enzymes:
                db_filename = (
                    f"decoys-contam-database_{ez}.fasta" if is_multi_enzyme else "decoys-contam-database.fasta"
                )
                log.info("Building reference search database (%s): %s", ez, db_filename)
                db_path = assemble_database(
                    circ_orf_path=export_info["orf_fastas"][ez],
                    linear_protein_path=ref_input,
                    output_dir=str(output_dir),
                    output_filename=db_filename,
                    enzyme=ez,
                )
                resolved_db = Path(db_path).resolve()
                reference_databases[ez] = str(resolved_db)
                extra_kept.append(resolved_db.name)

        manifest_data = {
            "enzymes": export_info["enzymes"],
            "primary_enzyme": export_info["primary_enzyme"],
            "orf_fastas": export_info["orf_fastas"],
            "orf_nt_fastas": export_info["orf_nt_fastas"],
            "reference_databases": reference_databases,
            "mapping_file": export_info["mapping_file"],
            "all_inframe_tis": str(archive.resolve()),
            "kingdom": kingdom,
            "start_codons": start_codon_list,
            **limits,
            "dna_seq": str(args.dna_seq),
            "window_method": "peptide_envelope",
            "decoy_method": "cleavage_preserving_pseudo_reverse",
            "trypsin_rules": ["KR/P", "KR"],
            "circ_seq": str(args.circ_seq_file),
            "circ_info": str(args.circ_info),
            "dna_gff": str(args.dna_gff),
            "canonical_protein": protein_ref_list,
            "ref_proteome": ref_proteome_list,
            "nuclear_tis": sorted({ev["model"] for ev in selected.values() if ev["entry"]["origin"] == "nuclear"}),
            "mut_atg_threshold": MUT_ATG_THRESHOLD,
            "organelle_tis": "Shine-Dalgarno AGGAGG, 4-12 nt spacer",
        }
        write_orf_db_manifest(output_prefix, manifest_data)
        cleanup_intermediate_files(output_prefix, use_sequence_mode, extra_kept=extra_kept)

        log.info("ORF stage completed: %s", output_dir.resolve())
        return 0

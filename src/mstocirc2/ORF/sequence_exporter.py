from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from .bsj_truncator import (
    deduplicate_orf_headers,
    normalize_orf_record_genes,
    records_have_meaningful_gene,
    strip_gene_from_records,
)

log = logging.getLogger(__name__)


def restore_duplicate_orfs(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    seq_to_records: Dict[str, List[Dict[str, Any]]] = {}
    for r in records:
        seq_to_records.setdefault(r["sequence"], []).append(r)
    dup_seqs = {seq for seq, recs in seq_to_records.items() if len(recs) > 1}
    restored: List[Dict[str, Any]] = []
    for r in records:
        if r["sequence"] in dup_seqs:
            source_h = r.get("source_header", r["header"])
            source_seq = r.get("source_sequence", r["sequence"])
            source_nt = r.get("source_nt_sequence", r.get("nt_sequence", ""))
            restored.append(
                {
                    "header": source_h,
                    "sequence": source_seq,
                    "nt_sequence": source_nt,
                    "order": r["order"],
                    "source_header": source_h,
                    "source_sequence": source_seq,
                    "source_nt_sequence": source_nt,
                }
            )
        else:
            restored.append(r)
    return deduplicate_orf_headers(restored)


def _write_fasta_pair(
    aa_path: Path,
    nt_path: Path,
    records: List[Dict[str, Any]],
) -> None:
    with aa_path.open("w", encoding="utf-8") as f:
        for r in records:
            f.write(">" + r["header"] + "\n" + r["sequence"] + "\n")
    with nt_path.open("w", encoding="utf-8") as f:
        for r in records:
            f.write(">" + r["header"] + "\n" + r.get("nt_sequence", "") + "\n")


def _write_mapping_file(mapping_path: Path, records: List[Dict[str, Any]]) -> None:
    seen_output: set[str] = set()
    with mapping_path.open("w", encoding="utf-8") as f:
        f.write("Output_ORF\tSource_ORF\tSource_AA_Seq\tSource_NT_Seq\n")
        for r in records:
            out_hdr = r["header"]
            if out_hdr in seen_output:
                continue
            seen_output.add(out_hdr)
            f.write(
                f"{out_hdr}\t{r.get('source_header', out_hdr)}\t"
                f"{r.get('source_sequence', r['sequence'])}\t"
                f"{r.get('source_nt_sequence', r.get('nt_sequence', ''))}\n"
            )


def write_final_outputs(out_circ_file: str, final_records: List[Dict[str, Any]]) -> None:
    out_dir = Path(out_circ_file)
    normalized = deduplicate_orf_headers(normalize_orf_record_genes(final_records))
    _write_fasta_pair(
        out_dir / "circRNA_bsj_corf.fasta",
        out_dir / "circRNA_bsj_corf_nt.fasta",
        normalized,
    )
    _write_mapping_file(out_dir / "circRNA_ORF_mapping.tsv", normalized)


def write_multi_enzyme_outputs(
    out_circ_file: str,
    enzyme_records: Dict[str, List[Dict[str, Any]]],
    primary_enzyme: str,
) -> Dict[str, Any]:
    out_dir = Path(out_circ_file)
    has_gene = any(records_have_meaningful_gene(recs) for recs in enzyme_records.values())
    normalized_by_enzyme: Dict[str, List[Dict[str, Any]]] = {}
    for ez, recs in enzyme_records.items():
        cleaned = recs if has_gene else strip_gene_from_records(recs)
        normalized_by_enzyme[ez] = deduplicate_orf_headers(cleaned)

    enzymes = list(normalized_by_enzyme.keys())
    is_multi = len(enzymes) > 1
    orf_fastas: Dict[str, str] = {}
    orf_nt_fastas: Dict[str, str] = {}
    kept_files: List[str] = [
        "circRNA_bsj_corf.fasta",
        "circRNA_bsj_corf_nt.fasta",
        "circRNA_ORF_mapping.tsv",
        "orf_db_manifest.json",
    ]

    if not is_multi:
        ez = enzymes[0]
        aa_path = out_dir / "circRNA_bsj_corf.fasta"
        nt_path = out_dir / "circRNA_bsj_corf_nt.fasta"
        _write_fasta_pair(aa_path, nt_path, normalized_by_enzyme[ez])
        orf_fastas[ez] = str(aa_path.resolve())
        orf_nt_fastas[ez] = str(nt_path.resolve())
    else:
        for ez in enzymes:
            aa_name = f"circRNA_bsj_corf_{ez}.fasta"
            nt_name = f"circRNA_bsj_corf_{ez}_nt.fasta"
            aa_path = out_dir / aa_name
            nt_path = out_dir / nt_name
            _write_fasta_pair(aa_path, nt_path, normalized_by_enzyme[ez])
            orf_fastas[ez] = str(aa_path.resolve())
            orf_nt_fastas[ez] = str(nt_path.resolve())
            kept_files.extend([aa_name, nt_name])
        primary_recs = normalized_by_enzyme[primary_enzyme]
        _write_fasta_pair(
            out_dir / "circRNA_bsj_corf.fasta",
            out_dir / "circRNA_bsj_corf_nt.fasta",
            primary_recs,
        )

    combined_mapping_records: List[Dict[str, Any]] = []
    for ez in enzymes:
        combined_mapping_records.extend(normalized_by_enzyme[ez])
    mapping_path = out_dir / "circRNA_ORF_mapping.tsv"
    _write_mapping_file(mapping_path, combined_mapping_records)

    return {
        "enzymes": enzymes,
        "primary_enzyme": primary_enzyme,
        "orf_fastas": orf_fastas,
        "orf_nt_fastas": orf_nt_fastas,
        "mapping_file": str(mapping_path.resolve()),
        "kept_files": kept_files,
    }


def write_orf_db_manifest(out_circ_file: str, manifest_data: Dict[str, Any]) -> Path:
    manifest_path = Path(out_circ_file) / "orf_db_manifest.json"
    with manifest_path.open("w", encoding="utf-8") as handle:
        json.dump(manifest_data, handle, indent=2, ensure_ascii=True)
        handle.write("\n")
    return manifest_path.resolve()


def cleanup_intermediate_files(
    out_circ_file: str,
    use_sequence_mode: bool,
    extra_kept: Optional[Sequence[str]] = None,
) -> None:
    out_dir = Path(out_circ_file)
    kept = {
        "circRNA_full_length.fasta",
        "circRNA_bsj_corf.fasta",
        "circRNA_bsj_corf_nt.fasta",
        "circRNA_ORF_mapping.tsv",
        "orf_db_manifest.json",
    }
    if not use_sequence_mode:
        kept.add("circ_info_omit.gff")
    if extra_kept:
        kept.update(extra_kept)

    for path in out_dir.iterdir():
        if not path.is_file() or path.name in kept:
            continue
        path.unlink()

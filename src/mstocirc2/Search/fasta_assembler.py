"""FASTA assembly – reading, decoy generation (Met‑retention), header tagging, and merging."""
from __future__ import annotations
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from .header_tagger import tag_header

log = logging.getLogger(__name__)

_DEFAULT_CONTAM_FASTA = Path(__file__).resolve().parent / "contam.fasta"
_DEFAULT_DB_FILENAME = "decoys-contam-database.fasta"
_ORF_MANIFEST_FILENAME = "orf_db_manifest.json"


def _record_title(record: SeqRecord) -> str:
    rid = (record.id or "").strip()
    desc = (record.description or "").strip()
    if not desc or desc == rid:
        return rid
    if desc.startswith(rid + " "):
        return desc
    return f"{rid} {desc}".strip()


def _generate_decoy(record: SeqRecord) -> SeqRecord:
    seq_str = str(record.seq)
    if seq_str.startswith("M"):
        decoy_seq = "M" + seq_str[1:][::-1]
    else:
        decoy_seq = seq_str[::-1]

    title = _record_title(record)
    if title.lower().startswith("rev_"):
        decoy_title = title
    else:
        decoy_title = f"rev_{title}"
    parts = decoy_title.split(None, 1)
    decoy_id = parts[0]
    decoy_desc = parts[1] if len(parts) > 1 else ""
    return SeqRecord(Seq(decoy_seq), id=decoy_id, name=decoy_id, description=decoy_desc)


def _read_records(fasta_path: str) -> List[SeqRecord]:
    if not fasta_path:
        return []
    path = Path(fasta_path)
    if not path.exists():
        log.warning(f"FASTA file not found: {fasta_path}")
        return []
    if path.is_dir():
        log.warning(f"FASTA path is a directory, skipping: {fasta_path}")
        return []
    return list(SeqIO.parse(str(path), "fasta"))


def _read_records_input(
    fasta_input: str | Path | Sequence[str | Path] | None,
) -> List[SeqRecord]:
    if not fasta_input:
        return []
    if isinstance(fasta_input, (str, Path)):
        return _read_records(str(fasta_input))
    records: List[SeqRecord] = []
    for item in fasta_input:
        if item:
            records.extend(_read_records(str(item)))
    return records


def _append_target_decoy(
    merged: List[SeqRecord],
    records: List[SeqRecord],
    pe_tag: str,
    sv_tag: str = "SV=1",
) -> None:
    for rec in records:
        rec.description = tag_header(rec.description, pe_tag, sv_tag)
        merged.append(rec)
        decoy = _generate_decoy(rec)
        decoy.description = tag_header(decoy.description, pe_tag, sv_tag)
        merged.append(decoy)


def _normalize_enzyme_key(name: str) -> str:
    cleaned = str(name).strip()
    if not cleaned:
        return ""
    try:
        from ..ORF.enzyme_rules import normalize_enzyme_name
        return normalize_enzyme_name(cleaned)
    except Exception:
        return cleaned.lower()


def _extract_workflow_enzyme_key(workflow_path: Optional[str]) -> Optional[str]:
    if not workflow_path:
        return None
    wf = Path(str(workflow_path)).expanduser()
    if not wf.is_file():
        return None
    try:
        from ..ORF.enzyme_rules import normalize_enzyme_name, parse_workflow_enzyme
    except Exception:
        return None
    try:
        info = parse_workflow_enzyme(str(wf))
    except Exception as exc:
        log.warning("Failed to parse workflow enzyme from %s: %s", wf, exc)
        return None
    if isinstance(info, str) and info.strip():
        try:
            return normalize_enzyme_name(info)
        except Exception:
            return info.strip().lower()
    if isinstance(info, dict):
        for key in ("normalized_enzyme", "enzyme", "normalized_name", "enzyme_key", "key", "name", "primary_enzyme"):
            val = info.get(key)
            if isinstance(val, str) and val.strip():
                try:
                    return normalize_enzyme_name(val)
                except Exception:
                    return val.strip().lower()
    return None


def _resolve_manifest_file(raw_path: Any, base_dir: Path) -> Optional[Path]:
    if not raw_path or not isinstance(raw_path, (str, Path)):
        return None
    text = str(raw_path).strip()
    if not text:
        return None
    candidate = Path(text).expanduser()
    if not candidate.is_absolute():
        candidate = base_dir / candidate
    if candidate.is_file():
        return candidate.resolve()
    return None


def _load_orf_manifest(manifest_dir: Path) -> Optional[Dict[str, Any]]:
    manifest_path = manifest_dir / _ORF_MANIFEST_FILENAME
    if not manifest_path.is_file():
        return None
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        log.warning("Failed to parse ORF manifest %s: %s", manifest_path, exc)
        return None
    return data if isinstance(data, dict) else None


def _extract_manifest_path_map(raw_map: Any, base_dir: Path) -> Dict[str, Path]:
    resolved: Dict[str, Path] = {}
    if isinstance(raw_map, dict):
        for key, value in raw_map.items():
            path = _resolve_manifest_file(value, base_dir)
            if path is None:
                continue
            norm_key = _normalize_enzyme_key(str(key)) or str(key).strip().lower()
            resolved[norm_key] = path
    return resolved


def _looks_like_prebuilt_db(path: Path) -> bool:
    if not path.is_file():
        return False
    has_header = False
    has_decoy = False
    has_pe1 = False
    headers_seen = 0
    try:
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            for idx, line in enumerate(handle):
                if idx >= 4000 or headers_seen >= 200:
                    break
                if line.startswith(">"):
                    has_header = True
                    headers_seen += 1
                    body = line[1:].lstrip()
                    if body.lower().startswith("rev_"):
                        has_decoy = True
                    if "PE=1" in body:
                        has_pe1 = True
                    if has_decoy and has_pe1:
                        return True
    except OSError:
        return False
    if path.name.lower().startswith("decoys-contam-database") and has_header:
        return True
    return False


def resolve_orf_fasta_for_workflow(
    orf_input: str,
    workflow_path: Optional[str] = None,
) -> Optional[Path]:
    if not orf_input or not str(orf_input).strip():
        return None
    input_path = Path(str(orf_input)).expanduser()
    manifest_dir = input_path if input_path.is_dir() else input_path.parent
    manifest = _load_orf_manifest(manifest_dir)
    if manifest is not None:
        orf_fastas = _extract_manifest_path_map(manifest.get("orf_fastas"), manifest_dir)
        wf_enz = _extract_workflow_enzyme_key(workflow_path)
        if wf_enz and wf_enz in orf_fastas:
            return orf_fastas[wf_enz]
        if len(orf_fastas) == 1:
            return next(iter(orf_fastas.values()))
    if input_path.is_file():
        return input_path.resolve()
    wf_enz = _extract_workflow_enzyme_key(workflow_path)
    if wf_enz:
        enz_orf = manifest_dir / f"circRNA_bsj_corf_{wf_enz}.fasta"
        if enz_orf.is_file():
            return enz_orf.resolve()
    default_orf = manifest_dir / "circRNA_bsj_corf.fasta"
    if default_orf.is_file():
        return default_orf.resolve()
    return None


def resolve_prebuilt_database(
    orf_input: str,
    workflow_path: Optional[str] = None,
) -> Optional[Path]:
    if not orf_input or not str(orf_input).strip():
        return None
    input_path = Path(str(orf_input)).expanduser()
    manifest_dir = input_path if input_path.is_dir() else input_path.parent
    manifest = _load_orf_manifest(manifest_dir)
    ref_dbs = (
        _extract_manifest_path_map(manifest.get("reference_databases"), manifest_dir)
        if manifest is not None
        else {}
    )

    if input_path.is_file():
        resolved_input = input_path.resolve()
        if resolved_input in ref_dbs.values() or _looks_like_prebuilt_db(resolved_input):
            return resolved_input

    wf_enz = _extract_workflow_enzyme_key(workflow_path)

    if manifest is not None:
        if not ref_dbs:
            return None
        if len(ref_dbs) == 1:
            return next(iter(ref_dbs.values()))
        if wf_enz and wf_enz in ref_dbs:
            return ref_dbs[wf_enz]
        if input_path.is_file():
            resolved_input = input_path.resolve()
            orf_fastas = _extract_manifest_path_map(manifest.get("orf_fastas"), manifest_dir)
            for enz, fasta_path in orf_fastas.items():
                if fasta_path == resolved_input and enz in ref_dbs:
                    return ref_dbs[enz]
        if wf_enz is None:
            primary = manifest.get("primary_enzyme")
            if isinstance(primary, str) and primary.strip():
                primary_key = _normalize_enzyme_key(primary)
                if primary_key in ref_dbs:
                    return ref_dbs[primary_key]
            if "trypsin" in ref_dbs:
                return ref_dbs["trypsin"]
            return next(iter(ref_dbs.values()))
        log.warning(
            "Workflow enzyme '%s' has no matching prebuilt database in %s (available: %s)",
            wf_enz,
            manifest_dir / _ORF_MANIFEST_FILENAME,
            sorted(ref_dbs.keys()),
        )
        return None

    if wf_enz:
        enz_db = manifest_dir / f"decoys-contam-database_{wf_enz}.fasta"
        if enz_db.is_file():
            return enz_db.resolve()

    default_db = manifest_dir / _DEFAULT_DB_FILENAME
    if default_db.is_file():
        return default_db.resolve()

    return None


def assemble_database(
    circ_orf_path: str,
    linear_protein_path: str | Path | Sequence[str | Path],
    output_dir: str,
    contam_path: Optional[str] = None,
    output_filename: Optional[str] = None,
) -> Path:
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    filename = (
        output_filename.strip()
        if isinstance(output_filename, str) and output_filename.strip()
        else _DEFAULT_DB_FILENAME
    )
    out_path = out_dir / filename

    merged: List[SeqRecord] = []

    circ_records = _read_records_input(circ_orf_path)
    _append_target_decoy(merged, circ_records, "PE=2", "SV=1")
    log.info(f"circRNA: {len(circ_records)} targets + {len(circ_records)} decoys")

    linear_records = _read_records_input(linear_protein_path)
    _append_target_decoy(merged, linear_records, "PE=1", "SV=1")
    log.info(f"linear proteins: {len(linear_records)} targets + {len(linear_records)} decoys")

    contam_fasta = Path(contam_path) if contam_path else _DEFAULT_CONTAM_FASTA
    if not contam_fasta.exists():
        raise RuntimeError(f"Contaminant FASTA not found: {contam_fasta}")
    contam_records = _read_records(str(contam_fasta))
    if not contam_records:
        raise RuntimeError(f"Contaminant FASTA is empty or unreadable: {contam_fasta}")
    _append_target_decoy(merged, contam_records, "PE=1", "SV=1")
    log.info(f"contaminants: {len(contam_records)} targets + {len(contam_records)} decoys ({contam_fasta})")

    if not merged:
        raise RuntimeError("No sequences to write. At least one input FASTA must be provided.")

    SeqIO.write(merged, str(out_path), "fasta")
    log.info(f"Unified database written -> {out_path} ({len(merged)} total sequences)")
    return out_path.resolve()

from __future__ import annotations

import logging
import re
from typing import Any, Dict, List, Optional, Sequence

from .enzyme_rules import find_enzyme_window, normalize_enzyme_name

log = logging.getLogger(__name__)


HEADER_RE = re.compile(r"^(?P<base>.+)-ORF(?P<orfnum>\d+)(?:_(?P<suffix>[A-Za-z0-9_]+))?\((?P<start>-?\d+),(?P<end>-?\d+)\)(?::(?P<gene>[^:]*))?(?::(?P<bps>.*))?$")

_MEANINGLESS_GENE_VALUES = frozenset({"", "none", "unknown", "na", "nan", "null"})
_START_CODONS = frozenset({"ATG", "TTG", "CTG", "GTG"})


def orf_coords_to_zero_based(start_1based: int, end_1based: int) -> tuple[int, int]:
    start_0 = int(start_1based) - 1
    length = int(end_1based) - int(start_1based) + 1
    if length < 0:
        length = 0
    return start_0, length


def orf_effective_coding_nt_len(header: str, start_1based: int, end_1based: int) -> int:
    _, length = orf_coords_to_zero_based(start_1based, end_1based)
    match = HEADER_RE.match(header.split()[0])
    suffix = (match.group("suffix") or "") if match else ""
    if "RCT" in suffix:
        return length
    if any(part in _START_CODONS for part in suffix.split("_")):
        if length >= 3:
            return length - 3
    return length


def is_meaningful_gene(gene: str) -> bool:
    return (gene or "").strip().lower() not in _MEANINGLESS_GENE_VALUES


def strip_gene_from_orf_header(header: str) -> str:
    match = HEADER_RE.match(header.split()[0])
    if not match:
        return header
    tag = "ORF" + match.group("orfnum")
    suffix = match.group("suffix") or ""
    if suffix:
        tag += "_" + suffix
    rebuilt = f"{match.group('base')}-{tag}({match.group('start')},{match.group('end')})"
    bps = match.group("bps") or ""
    if bps:
        rebuilt += ":" + bps
    return rebuilt


def extract_gene_from_orf_header(header: str) -> str:
    parts = header.split(":")
    if len(parts) >= 3:
        gene = parts[1].strip()
        if is_meaningful_gene(gene):
            return gene
    return "unknown"


def records_have_meaningful_gene(records: List[Dict[str, Any]]) -> bool:
    for record in records:
        for key in ("header", "source_header"):
            header = record.get(key, "")
            if header and is_meaningful_gene(extract_gene_from_orf_header(header)):
                return True
    return False


def strip_gene_from_records(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    normalized: List[Dict[str, Any]] = []
    for record in records:
        updated = dict(record)
        for key in ("header", "source_header"):
            if key in updated and updated[key]:
                updated[key] = strip_gene_from_orf_header(updated[key])
        normalized.append(updated)
    return normalized


def normalize_orf_record_genes(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    if records_have_meaningful_gene(records):
        return records
    return strip_gene_from_records(records)


def deduplicate_orf_headers(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    ordered = sorted(records, key=lambda r: (r.get("order", 0), r.get("header", "")))
    seen: set[str] = set()
    unique: List[Dict[str, Any]] = []
    for rec in ordered:
        hdr = rec.get("header", "")
        if hdr in seen:
            continue
        seen.add(hdr)
        unique.append(rec)
    return unique


def parse_breakpoints_entry(entry: Dict[str, Any]) -> List[Dict[str, Any]]:
    events = []
    aa_no_stop_len = len(entry["aa_no_stop"])
    for token in (entry["breakpoints_raw"] or "").split("|"):
        token = token.strip()
        if not token:
            continue
        parts = token.split(".")
        if len(parts) == 2:
            try:
                aa_idx = int(parts[0])
                bp_type = int(parts[1])
                if 1 <= aa_idx <= aa_no_stop_len:
                    events.append({"entry": entry, "aa_idx": aa_idx, "bp_type": bp_type})
            except ValueError:
                continue
    return events


def choose_best_event(
    events: List[Dict[str, Any]],
    up_max: int,
    down_max: int,
    start_codon_priority: Dict[str, int],
) -> Any:
    best = None
    best_score = None
    for ev in events:
        e = ev["entry"]
        if "X" in e["aa_no_stop"][max(0, ev["aa_idx"] - up_max - 1):ev["aa_idx"] + down_max]:
            continue
        cover = min(up_max, ev["aa_idx"] - 1) + min(down_max, len(e["aa_no_stop"]) - ev["aa_idx"])
        score = (
            cover,
            len(e["aa_no_stop"]),
            start_codon_priority.get(e["codon"], 0),
            -e["start"],
            -e["order"],
            -ev["aa_idx"],
        )
        if best_score is None or score > best_score:
            best_score = score
            best = ev
    return best


def _collect_window_breakpoints(ev: Dict[str, Any], l_1based: int, r_1based: int) -> str:
    e = ev["entry"]
    found: set[tuple[int, int]] = set()
    primary_rel = ev["aa_idx"] - l_1based + 1
    found.add((primary_rel, ev["bp_type"]))
    for other in parse_breakpoints_entry(e):
        aa_idx = other["aa_idx"]
        bp_type = other["bp_type"]
        if bp_type == 3:
            in_win = l_1based <= aa_idx and (aa_idx + 1) <= r_1based
        else:
            in_win = l_1based <= aa_idx <= r_1based
        if in_win:
            found.add((aa_idx - l_1based + 1, bp_type))
    ordered = sorted(found, key=lambda pair: (pair[0], pair[1]))
    return "|".join(f"{pos}.{btype}" for pos, btype in ordered)


def make_window(
    ev: Dict[str, Any],
    up_max: int,
    down_max: int,
    enzyme_name: Optional[str] = "trypsin",
    min_cleavages: int = 4,
) -> List[Any]:
    e = ev["entry"]
    aa_len = len(e["aa_no_stop"])
    if enzyme_name:
        min_flank = max(int(up_max), int(down_max))
        l, r = find_enzyme_window(
            e["aa_no_stop"],
            ev["aa_idx"],
            enzyme_name=enzyme_name,
            min_cleavages=min_cleavages,
            min_flank_aa=min_flank,
        )
    else:
        l = max(1, ev["aa_idx"] - up_max)
        r = min(aa_len, ev["aa_idx"] + down_max)
    start_1based = e["start"] + (l - 1) * 3
    end_1based = e["start"] + r * 3 - 1
    bp_str = _collect_window_breakpoints(ev, l, r)
    return [
        e["aa_no_stop"][l - 1:r],
        e["nt_no_stop"][(l - 1) * 3:r * 3],
        start_1based,
        end_1based,
        bp_str,
    ]


def build_header(base: str, tag: str, s: int, e: int, gene: str, bp: str) -> str:
    h = base + "-" + tag + "(" + str(s) + "," + str(e) + ")"
    h += ":" + (gene if gene else "")
    if bp:
        h += ":" + bp
    return h


def postprocess_orf_records(
    records: List[Dict[str, Any]],
    flank_len: int = 35,
    start_codon_list: Optional[Sequence[str]] = None,
    enzyme_name: Optional[str] = "trypsin",
    min_cleavages: int = 4,
    tag_enzyme: bool = False,
) -> List[Dict[str, Any]]:
    grouped: Dict[str, List[Dict[str, Any]]] = {}
    order_bases: List[str] = []
    order_bases_set: set[str] = set()
    unmatched: List[Dict[str, Any]] = []
    start_codon_list = list(start_codon_list or ["ATG", "TTG", "CTG", "GTG"])
    start_codon_priority = {
        codon: len(start_codon_list) - idx
        for idx, codon in enumerate(start_codon_list)
    }
    norm_enzyme = normalize_enzyme_name(enzyme_name) if enzyme_name else None
    total_recs = len(records)
    for idx_r, rec in enumerate(records):
        if (idx_r + 1) % 500000 == 0 or idx_r + 1 == total_recs:
            log.debug("Grouping ORFs: %d/%d", idx_r + 1, total_recs)
        if "_base" in rec:
            base = rec["_base"]
            gene = rec["_gene"]
            start = rec["_start"]
            end = rec["_end"]
            bps = rec["_bps"]
            suffix = rec["_suffix"]
        else:
            m = HEADER_RE.match(rec["header"])
            if not m:
                unmatched.append(rec)
                continue
            base = m.group("base")
            gene = m.group("gene") or ""
            start = int(m.group("start"))
            end = int(m.group("end"))
            bps = m.group("bps") or ""
            suffix = m.group("suffix") or ""

        aa = rec["sequence"]
        nt = rec.get("nt_sequence", "")
        aa_ns = aa[:-1] if aa.endswith("*") else aa
        nt_ns = nt[:-3] if (aa.endswith("*") and len(nt) >= 3) else nt
        codon = ""
        for p in (suffix or "").split("_"):
            if p in {"ATG", "CTG", "TTG", "GTG"}:
                codon = p
                break
        entry = {
            "raw_header": rec["header"],
            "base": base,
            "start": start,
            "end": end,
            "gene": gene,
            "breakpoints_raw": bps,
            "aa_seq": aa,
            "aa_no_stop": aa_ns,
            "nt_seq": nt,
            "nt_no_stop": nt_ns,
            "codon": codon,
            "order": rec["order"],
        }
        grouped.setdefault(base, []).append(entry)
        if base not in order_bases_set:
            order_bases_set.add(base)
            order_bases.append(base)
    log.info("")
    out: List[Dict[str, Any]] = []
    total_bases = len(order_bases)
    for idx_base, base in enumerate(order_bases):
        if (idx_base + 1) % 5000 == 0 or idx_base + 1 == total_bases:
            log.debug("BSJ selection: %d/%d", idx_base + 1, total_bases)
        entries = grouped[base]
        events: List[Dict[str, Any]] = []
        for e in entries:
            events.extend(parse_breakpoints_entry(e))
        if not events:
            for e in entries:
                out.append(
                    {
                        "header": e["raw_header"],
                        "sequence": e["aa_seq"],
                        "nt_sequence": e["nt_seq"],
                        "order": e["order"],
                        "source_header": e["raw_header"],
                        "source_sequence": e["aa_seq"],
                        "source_nt_sequence": e["nt_seq"],
                    }
                )
            continue
        by_type: Dict[int, List[Dict[str, Any]]] = {1: [], 2: [], 3: []}
        for ev in events:
            by_type[ev["bp_type"]].append(ev)
        selected: Dict[int, Dict[str, Any]] = {}
        for t in (1, 2, 3):
            if by_type[t]:
                best = choose_best_event(
                    by_type[t],
                    flank_len,
                    flank_len,
                    start_codon_priority,
                )
                if best is not None:
                    selected[t] = best
        if not selected:
            for e in entries:
                out.append(
                    {
                        "header": e["raw_header"],
                        "sequence": e["aa_seq"],
                        "nt_sequence": e["nt_seq"],
                        "order": e["order"],
                        "source_header": e["raw_header"],
                        "source_sequence": e["aa_seq"],
                        "source_nt_sequence": e["nt_seq"],
                    }
                )
            continue
        gene = next((e["gene"] for e in entries if e["gene"]), "")
        for t in (1, 2, 3):
            if t not in selected:
                continue
            seq, nt_seq, s, e, bp = make_window(
                selected[t],
                flank_len,
                flank_len,
                enzyme_name=norm_enzyme,
                min_cleavages=min_cleavages,
            )
            tag = f"ORF{t}_{norm_enzyme}" if (tag_enzyme and norm_enzyme) else f"ORF{t}"
            out.append(
                {
                    "header": build_header(base, tag, s, e, gene, bp),
                    "sequence": seq,
                    "nt_sequence": nt_seq,
                    "order": selected[t]["entry"]["order"],
                    "source_header": selected[t]["entry"]["raw_header"],
                    "source_sequence": selected[t]["entry"]["aa_seq"],
                    "source_nt_sequence": selected[t]["entry"]["nt_seq"],
                }
            )
    for rec in unmatched:
        rec.setdefault("source_header", rec["header"])
        rec.setdefault("source_sequence", rec["sequence"])
        rec.setdefault("source_nt_sequence", rec.get("nt_sequence", ""))
        out.append(rec)
    log.info("")
    return deduplicate_orf_headers(out)


def filter_within_circ(records: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    grouped: Dict[str, List[Dict[str, Any]]] = {}
    for rec in records:
        h = rec["header"]
        key = h.split("-ORF")[0] if "-ORF" in h else h.split()[0]
        grouped.setdefault(key, []).append(rec)
    kept: List[Dict[str, Any]] = []
    total_grps = len(grouped)
    for idx_grp, (grp_key, grp) in enumerate(grouped.items()):
        if (idx_grp + 1) % 5000 == 0 or idx_grp + 1 == total_grps:
            log.debug("Deduplication: %d/%d", idx_grp + 1, total_grps)
        by_seq: Dict[str, List[Dict[str, Any]]] = {}
        for r in grp:
            by_seq.setdefault(r["sequence"], []).append(r)
        dups = [sorted(v, key=lambda r: (r["order"], r["header"]))[0] for v in by_seq.values()]
        if len(dups) <= 1:
            kept.extend(dups)
            continue
        surv = sorted(dups, key=lambda r: (-len(r["sequence"]), r["order"], r["header"]))
        rm: set[int] = set()
        for i in range(len(surv)):
            if id(surv[i]) in rm:
                continue
            long_seq = surv[i]["sequence"]
            long_len = len(long_seq)
            k_len = 3
            if long_len >= k_len:
                long_kmers = {long_seq[j:j + k_len] for j in range(long_len - k_len + 1)}
            else:
                long_kmers = None
            for j in range(i + 1, len(surv)):
                if id(surv[j]) in rm:
                    continue
                short_seq = surv[j]["sequence"]
                short_len = len(short_seq)
                if short_len >= long_len:
                    continue
                if long_kmers is not None and short_len >= k_len:
                    skip = False
                    for j2 in range(short_len - k_len + 1):
                        if short_seq[j2:j2 + k_len] not in long_kmers:
                            skip = True
                            break
                    if skip:
                        continue
                if short_seq in long_seq:
                    rm.add(id(surv[j]))
        kid = {id(r) for r in dups}
        kept.extend([r for r in grp if id(r) not in rm and id(r) in kid])
    log.info("")
    return deduplicate_orf_headers(kept)

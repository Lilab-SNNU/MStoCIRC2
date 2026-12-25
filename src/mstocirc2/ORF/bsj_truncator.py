from __future__ import annotations

import logging
import re
from typing import Any, Dict, List

from .enzyme_rules import (
    DIGEST_DEFAULTS,
    digestion_modes,
    eligible_intervals,
    envelope,
    digest,
    get_enzyme_rule,
    normalize_enzyme_name,
    spans_bsj,
)
from .tis_selection import choose_starts, event_key, group_candidates, start_priority

log = logging.getLogger(__name__)


HEADER_RE = re.compile(
    r"^(?P<base>.+)-ORF(?P<orfnum>\d+)(?:_(?P<suffix>[A-Za-z0-9_]+))?\((?P<start>-?\d+),(?P<end>-?\d+)\)(?::(?P<gene>[^:]*))?(?::(?P<bps>.*))?$"
)

_MEANINGLESS_GENE_VALUES = frozenset({"", "none", "unknown", "na", "nan", "null"})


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
    if re.fullmatch("[ACGT]{3}", suffix):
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
    if not bps and re.fullmatch(r"\d+\.[123](?:\|\d+\.[123])*", match.group("gene") or ""):
        return header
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


def build_header(base: str, tag: str, s: int, e: int, gene: str, bp: str) -> str:
    h = base + "-" + tag + "(" + str(s) + "," + str(e) + ")"
    h += ":" + (gene if gene else "")
    if bp:
        h += ":" + bp
    return h


def is_rct_source(header):
    return bool(re.search(r"_RCT(?:\(|$)", header))


def crossing_peptides(seq, bp, enzyme, true_start, true_end=True):
    points = [tuple(map(int, p.split("."))) for p in bp.split("|") if p]
    return {
        pep.replace("I", "L")
        for mode in digestion_modes(enzyme)
        for a, b, pep in digest(seq, mode, true_start, true_end=true_end)
        if any(spans_bsj(a, b, i, t) for i, t in points)
    }


def repeated_digest(seq, enzyme, period=None, true_start=True):
    seen = {}
    for a, b, pep in digest(seq, enzyme, true_start, None):
        key = (pep, a % period) if period else pep
        if key in seen and seen[key] != a:
            return True
        seen[key] = a
    return False


def exposed_nterm(seq, points, enzyme, limits=None):
    opts = limits or DIGEST_DEFAULTS
    if all(i > opts["max_pep_len"] for i, t in points):
        return False
    for a, b, _ in digest(seq, enzyme, True, opts["max_pep_len"], opts["max_missed_cleavages"], opts["min_pep_len"]):
        if a > 1:
            break
        if a == 0 or seq.startswith("M"):
            if any(spans_bsj(a, b, i, t, opts["min_overhang"]) for i, t in points):
                return True
    return False


def safe_bounds(e, points, intervals, enzyme, limits, all_intervals, true_start=True):
    aa = e["aa_no_stop"]
    left, right = envelope(aa, intervals, enzyme)
    period = len(e["circle"])
    if period % 3 == 0:
        period //= 3
    rule = get_enzyme_rule(enzyme)
    modes = digestion_modes(enzyme)
    for l in range(left, 0 if true_start else 1, -1):
        seq = aa[l - 1:right]
        if len(seq) > period and any(repeated_digest(seq, mode, period, False) for mode in modes):
            return None
        if l > 1:
            if any(l - 1 <= x < l + 2 and y <= right for x, y in all_intervals):
                continue
            if rule["sense"] == "N" and any(a in rule["cut"] for a in seq[:3]):
                continue
            local = [(i - l + 1, t) for i, t in points if l <= i <= right]
            if any(exposed_nterm(seq, local, mode, limits) for mode in modes):
                continue
        if len(seq) > period and any(repeated_digest(seq, mode, period) for mode in modes):
            continue
        return l, right
    return None


def make_records(ev, enzyme, limits, tag_enzyme, role, stats, true_start=True, readthrough=None, excluded=None):
    e = ev["entry"]
    aa = e["aa_no_stop"]
    points = [tuple(map(int, bp.split("."))) for bp in e["breakpoints_raw"].split("|")]
    targets = [(i, t) for i, t in points if t == ev["bp_type"]]
    true_end = not (e.get("is_rct") or is_rct_source(e["raw_header"]))
    intervals = eligible_intervals(aa, targets, enzyme, true_start=true_start, true_end=true_end, **limits)
    if readthrough is not None:
        targets = [p for p in targets if p in readthrough]
        intervals = {
            (a, b) for a, b in intervals
            if any(a < offset < b and spans_bsj(a, b, i, t, limits["min_overhang"])
                   for (i, t), offsets in readthrough.items() for offset in offsets)
        }
    if not intervals:
        stats[role + "_empty"] += 1
        return []
    if excluded:
        intervals = {(a, b) for a, b in intervals if aa[a:b].replace("I", "L") not in excluded}
        if not intervals:
            stats[role + "_background"] += 1
            return []
    choices = {}
    for i, t in targets:
        group = {(a, b) for a, b in intervals if spans_bsj(a, b, i, t, limits["min_overhang"])}
        if not group:
            continue
        bounds = safe_bounds(e, points, group, enzyme, limits, intervals, true_start)
        if bounds:
            choices[bounds] = i
            continue
        for a in sorted({x for x, y in group}):
            for b in sorted({y for x, y in group if x >= a}):
                subset = {(x, y) for x, y in group if a <= x and y <= b}
                if subset:
                    safe = safe_bounds(e, points, subset, enzyme, limits, intervals, true_start)
                    if safe:
                        choices[safe] = i
    options = []
    for (l, r), i in choices.items():
        covered = {aa[x:y].replace("I", "L") for x, y in intervals if l - 1 <= x and y <= r}
        options.append(window_record(dict(ev, aa_idx=i), l, r, covered, enzyme, tag_enzyme, role))
    missing = {aa[x:y].replace("I", "L") for x, y in intervals}
    results = []
    while missing and options:
        pick = max(options, key=lambda o: (len(o["covered"] & missing), -len(o["sequence"]), -o["left"]))
        if not pick["covered"] & missing:
            break
        results.append(pick)
        missing -= pick["covered"]
    if missing:
        stats[role + "_excluded_peptides"] += len(missing)
        stats[role + "_incomplete_windows"] += 1
    return results


def window_record(ev, l, r, covered, enzyme, tag_enzyme, role):
    e = ev["entry"]
    aa = e["aa_no_stop"]
    s = e["start"] + 3 * (l - 1)
    end = e["start"] + 3 * r - 1
    bp = _collect_window_breakpoints(ev, l, r)
    tag = f"ORF{ev['bp_type']}"
    if role == "auxiliary":
        tag += "_aux"
    if tag_enzyme:
        tag += "_" + enzyme
    return dict(
        header=build_header(e["base"], tag, s, end, e["gene"], bp),
        sequence=aa[l - 1 : r],
        nt_sequence=e["nt_no_stop"][3 * (l - 1) : 3 * r],
        order=e["order"],
        source_header=e["raw_header"],
        source_sequence=aa,
        source_nt_sequence=e["nt_no_stop"],
        left=l,
        right=r,
        bp=bp,
        role=role,
        anchor=int(e["anchor"]),
        covered=covered,
        phase=ev["bp_type"],
        origin=e["origin"],
        codon=e["codon"],
        enzyme=enzyme,
        base=e["base"],
        gene=e["meta"].get("genes", ""),
    )


def peptides(record):
    if "covered" in record:
        return record["covered"]
    source = record.get("source_sequence")
    if source:
        left = record["left"] - 1
        points = [(int(i) + left, int(t)) for i, t in (p.split(".") for p in record["bp"].split("|"))]
        intervals = eligible_intervals(
            source, points, record["enzyme"], true_start=left == 0,
            true_end=not is_rct_source(record.get("source_header", "")),
        )
        return {source[a:b].replace("I", "L") for a, b in intervals if left <= a and b <= record["right"]}
    return crossing_peptides(record["sequence"], record["bp"], record["enzyme"], record["left"] == 1,
                             true_end=not is_rct_source(record.get("source_header", "")))


def upstream_paths(ev, best, primary):
    e, main = ev["entry"], best["entry"]
    if e["circle"] != main["circle"] or ev["bp_type"] != best["bp_type"]:
        return {}
    size = len(e["circle"])
    distance = (main["start"] - e["start"]) % size
    if not distance:
        return {}
    near = {
        (int(i), int(t)) for rec in primary if rec["left"] == 1
        for i, t in (p.split(".") for p in rec["bp"].split("|")) if int(t) == best["bp_type"]
    }
    paths = {}
    for delta in range(distance, len(e["nt_no_stop"]), size):
        if delta % 3 or e["nt_no_stop"][delta:delta + 3] != main["codon"]:
            continue
        offset = delta // 3
        if "*" in e["aa_no_stop"][:offset]:
            break
        for i, phase in near:
            paths.setdefault((i + offset, phase), set()).add(offset)
    return paths


def postprocess_orf_records(
    records,
    flank_len=35,
    start_codon_list=None,
    enzyme_name="trypsin",
    min_cleavages=None,
    tag_enzyme=False,
    selection=None,
    limits=None,
    references=None,
):
    from collections import Counter
    from pathlib import Path
    from .linear_homology import reference_hits

    limits = {**DIGEST_DEFAULTS, **(limits or {})}
    enzyme = normalize_enzyme_name(enzyme_name or "trypsin")
    if selection is None:
        groups = group_candidates(records, flank_len, start_codon_list)
        selected = choose_starts(groups, flank_len)
    else:
        groups, selected = selection
    stats = Counter()
    paths = list(references or ())
    if references is not None:
        paths.append(Path(__file__).resolve().parents[1] / "Search" / "contam.fasta")
    pre_queries = set()
    if paths:
        for key, best in selected.items():
            main_entry = best["entry"]
            main_aa = main_entry["aa_no_stop"]
            main_points = [tuple(map(int, bp.split("."))) for bp in main_entry["breakpoints_raw"].split("|")]
            main_targets = [(i, t) for i, t in main_points if t == best["bp_type"]]
            main_true_end = not (main_entry.get("is_rct") or is_rct_source(main_entry["raw_header"]))
            main_intervals = eligible_intervals(
                main_aa, main_targets, enzyme, true_start=True, true_end=main_true_end, **limits
            )
            pre_queries.update(main_aa[a:b].replace("I", "L") for a, b in main_intervals)
            size = len(main_entry["circle"])
            for ev in groups[key].values():
                e = ev["entry"]
                if e["circle"] != main_entry["circle"] or ev["bp_type"] != best["bp_type"]:
                    continue
                distance = (main_entry["start"] - e["start"]) % size
                if not distance:
                    continue
                offsets = []
                for delta in range(distance, len(e["nt_no_stop"]), size):
                    if delta % 3 or e["nt_no_stop"][delta:delta + 3] != main_entry["codon"]:
                        continue
                    offset = delta // 3
                    if "*" in e["aa_no_stop"][:offset]:
                        break
                    offsets.append(offset)
                if not offsets:
                    continue
                allow_start = (
                    e["codon"] == "ATG"
                    and start_priority(e) <= start_priority(main_entry)
                )
                aux_aa = e["aa_no_stop"]
                aux_points = [tuple(map(int, bp.split("."))) for bp in e["breakpoints_raw"].split("|")]
                aux_targets = [(i, t) for i, t in aux_points if t == ev["bp_type"]]
                aux_true_end = not (e.get("is_rct") or is_rct_source(e["raw_header"]))
                aux_intervals = eligible_intervals(
                    aux_aa, aux_targets, enzyme, true_start=allow_start, true_end=aux_true_end, **limits
                )
                pre_queries.update(
                    aux_aa[a:b].replace("I", "L")
                    for a, b in aux_intervals
                    if any(a < off < b for off in offsets)
                )
    hits = reference_hits(pre_queries, paths) if paths and pre_queries else set()
    queries = set()
    pending = []
    for key, best in selected.items():
        primary = make_records(best, enzyme, limits, tag_enzyme, "primary", stats, excluded=hits)
        main = set().union(*(peptides(r) for r in primary))
        queries.update(main)
        options = []
        if not any(r["left"] == 1 for r in primary):
            pending.append((primary, options))
            continue
        for ev in groups[key].values():
            paths_map = upstream_paths(ev, best, primary)
            if not paths_map:
                continue
            allow_start = (
                ev["entry"]["codon"] == "ATG"
                and start_priority(ev["entry"]) <= start_priority(best["entry"])
            )
            for aux in make_records(
                ev, enzyme, limits, tag_enzyme, "auxiliary", stats, allow_start, paths_map, excluded=hits
            ):
                new = peptides(aux) - main
                if new:
                    queries.update(new)
                    options.append((new, event_key(ev, flank_len), aux))
        pending.append((primary, options))
    if paths and queries - pre_queries:
        hits = hits | reference_hits(queries - pre_queries, paths)
    output = []
    for primary, options in pending:
        retained_start = False
        for record in primary:
            if peptides(record) - hits:
                output.append(record)
                retained_start |= record["left"] == 1
            else:
                stats["primary_background"] += 1
        if not retained_start:
            continue
        choice = None
        for new, key, aux in options:
            novel = new - hits
            if not novel:
                stats["auxiliary_background"] += 1
                continue
            rank = len(novel), key
            if choice is None or rank > choice[0]:
                aux["new_peptides"] = ";".join(sorted(novel))
                choice = rank, aux
        if choice:
            output.append(choice[1])
    log.info("BSJ envelope statistics (%s): %s", enzyme, dict(stats))
    return output

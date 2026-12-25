import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

from ..ORF.bsj_truncator import (
    HEADER_RE,
    orf_coords_to_zero_based,
    orf_effective_coding_nt_len,
)
from ..ORF.enzyme_rules import (
    check_cleavage_boundary,
    MIN_OVERHANG,
    get_enzyme_rule,
    infer_enzyme_from_header,
)
from .mass_spec_parser import extract_circ_info_id


_COORD_RE = re.compile(r"\((-?\d+),(-?\d+)\)")
_INTERNAL_RESIDUE_MOD_RE = re.compile(r"^\d+[a-z]\(")
_BARE_ACETYL_MASS_RE = re.compile(r"^[\+\[]?42\.01\d*[\]]?$")
_NTERM_ACETYL_RE = re.compile(
    r"(?:n-?term|nterm|^n|^0)[\(\[]\s*[\+\-]?(?:42\.01\d*|acetyl|unimod:1)",
    re.IGNORECASE,
)


def parse_bsj_location(bsj_location_str: str) -> List[float]:
    if not bsj_location_str or str(bsj_location_str).strip() == "0":
        return []
    res = []
    for x in str(bsj_location_str).split("|"):
        x = x.strip()
        if not x:
            continue
        x = x.split()[0]
        if x:
            try:
                res.append(float(x))
            except ValueError:
                pass
    return res


def compute_peptide_bsj_overhang(pep_start_0based: int, pep_end_0based: int, bsj_list: List[float]) -> int:
    if not bsj_list:
        return 0
    best_overhang = 0
    for b_val in bsj_list:
        b_int = int(b_val)
        b_dec = round(b_val - b_int, 1)
        b_0based = b_int - 1
        if b_dec == 0.3:
            if pep_start_0based <= b_0based and pep_end_0based >= b_0based + 2:
                left_aa = b_int - pep_start_0based
                right_aa = pep_end_0based - b_int
                best_overhang = max(best_overhang, min(left_aa, right_aa))
        else:
            if pep_start_0based <= b_0based < pep_end_0based:
                left_aa = b_int - pep_start_0based
                right_aa = pep_end_0based - b_0based
                best_overhang = max(best_overhang, min(left_aa, right_aa))
    return best_overhang


def is_peptide_crossing_bsj(
    pep_start_0based: int,
    pep_end_0based: int,
    bsj_list: List[float],
    min_overhang: int = 1,
) -> bool:
    return compute_peptide_bsj_overhang(pep_start_0based, pep_end_0based, bsj_list) >= min_overhang


def has_protein_nterm_acetylation(mod_values: Iterable[str] | str | None) -> bool:
    if not mod_values:
        return False
    if isinstance(mod_values, str):
        raw_items = [mod_values]
    else:
        raw_items = list(mod_values)
    for item in raw_items:
        for token in re.split(r"[,;]", str(item or "")):
            tok = token.strip()
            if not tok:
                continue
            low = tok.lower()
            if _INTERNAL_RESIDUE_MOD_RE.match(low):
                continue
            if _NTERM_ACETYL_RE.search(tok):
                return True
            if _BARE_ACETYL_MASS_RE.match(tok):
                return True
            if low in {"(unimod:1)", "unimod:1", "(acetyl)", "acetyl"}:
                return True
            if "acetyl" in low and ("n-term" in low or "nterm" in low):
                return True
    return False


def compute_output_orf_window(
    output_header: str,
    source_header: str,
    source_aa_seq: str,
    output_aa_seq: str = "",
) -> Tuple[int, int]:
    full_clean = source_aa_seq.strip("*").upper()
    full_len = len(full_clean)
    if full_len == 0:
        return (0, 0)
    out_match = _COORD_RE.search(str(output_header or ""))
    src_match = _COORD_RE.search(str(source_header or ""))
    if out_match and src_match:
        out_s = int(out_match.group(1))
        out_e = int(out_match.group(2))
        src_s = int(src_match.group(1))
        if (out_s - src_s) % 3 == 0:
            l_0 = (out_s - src_s) // 3
            r_0 = min(full_len, (out_e - src_s + 1) // 3)
            expected = output_aa_seq.strip("*").upper()
            if 0 <= l_0 < r_0 <= full_len and (not expected or full_clean[l_0:r_0] == expected):
                return (l_0, r_0)
    if output_aa_seq:
        out_clean = output_aa_seq.strip("*").upper()
        if out_clean:
            pos = full_clean.replace("I", "L").find(out_clean.replace("I", "L"))
            if pos != -1:
                return (pos, min(full_len, pos + len(out_clean)))
    return (0, full_len)


def resolve_cleavage_rule_spec(
    output_header: str,
    workflow_rule: Optional[Dict[str, Any]] = None,
) -> Any:
    if workflow_rule is not None:
        return workflow_rule
    inferred = infer_enzyme_from_header(output_header)
    if inferred:
        return get_enzyme_rule(inferred)
    return get_enzyme_rule("trypsin")


def evaluate_peptide_on_orf(
    peptide: str,
    source_aa_seq: str,
    bsj_list: List[float],
    output_window: Tuple[int, int],
    mod_values: Iterable[str] | str | None,
    rule_spec: Any,
    min_overhang: int = MIN_OVERHANG,
    true_end: bool = True,
) -> Tuple[bool, str, bool, int]:
    full_clean = source_aa_seq.strip("*").upper()
    full_len = len(full_clean)
    full_il = full_clean.replace("I", "L")
    pep_clean = peptide.strip().upper()
    pep_il = pep_clean.replace("I", "L")
    if not full_len or not pep_clean:
        return (False, "non_bsj", False, 0)

    occurrences: List[Tuple[int, int]] = []
    start = 0
    while True:
        idx = full_il.find(pep_il, start)
        if idx == -1:
            break
        occurrences.append((idx, idx + len(pep_clean)))
        start = idx + 1

    if not occurrences:
        return (False, "non_bsj", False, 0)

    l_0, r_0 = output_window
    in_window = [(idx, end) for idx, end in occurrences if l_0 <= idx and end <= r_0]
    if not in_window:
        return (False, "non_bsj", False, 0)
    exact = [(a, b) for a, b in in_window if full_clean[a:b] == pep_clean]
    eval_occurrences = exact or in_window

    overhangs = [(idx, end, compute_peptide_bsj_overhang(idx, end, bsj_list)) for idx, end in eval_occurrences]
    best_overhang = max(ov for _, _, ov in overhangs)
    if best_overhang == 0:
        return (False, "non_bsj", False, 0)
    min_overhang = max(MIN_OVERHANG, min_overhang)
    if best_overhang < min_overhang:
        return (False, f"min_ov_lt_{min_overhang}", True, best_overhang)

    passing_ov = [(idx, end, ov) for idx, end, ov in overhangs if ov >= min_overhang]
    has_nterm_ac = has_protein_nterm_acetylation(mod_values)
    clip_m = bool(rule_spec.get("clip_nterm_m", True)) if isinstance(rule_spec, dict) else True

    saw_trunc_nterm_acetyl = False
    for idx, end, ov in passing_ov:
        if not true_end and end == full_len:
            continue
        pseudo_clip = l_0 > 0 and clip_m and idx == l_0 + 1 and full_clean[l_0] == "M"
        n_truncated_touch = (l_0 > 0 and idx == l_0) or pseudo_clip
        c_truncated_touch = (r_0 < full_len) and (end == r_0)
        if n_truncated_touch and has_nterm_ac:
            saw_trunc_nterm_acetyl = True
            continue
        if n_truncated_touch or c_truncated_touch:
            alternatives = rule_spec.get("alternatives", [rule_spec]) if isinstance(rule_spec, dict) else [rule_spec]
            if not any(
                check_cleavage_boundary(full_clean, idx, end, rule, true_end=true_end, require_n_cut=pseudo_clip)
                for rule in alternatives
            ):
                continue
        return (True, "", True, ov)

    if saw_trunc_nterm_acetyl:
        return (False, "truncated_nterm_acetylation", True, best_overhang)
    return (False, "invalid_cleavage_boundary", True, best_overhang)


def is_standard_bsj_string(bsj: str | None) -> bool:
    if not bsj or str(bsj).strip() == "0":
        return False
    for token in str(bsj).split("|"):
        token = token.strip()
        if token and re.match(r"^[\d.|]+$", token) and "." in token:
            return True
    return False


def extract_bsj_token_from_header(header: str) -> str | None:
    header_token = header.split()[0]
    match = HEADER_RE.match(header_token)
    if match:
        bps = (match.group("bps") or "").strip()
        if bps and re.match(r"^[\d.|]+$", bps) and "." in bps:
            return bps
    parts = header.split(":")
    if len(parts) < 2:
        return None
    candidates: List[str] = []
    if len(parts) >= 3:
        candidates.extend([parts[2], parts[-1]])
    else:
        candidates.append(parts[1])
    for candidate in candidates:
        if candidate and re.match(r"^[\d.|]+$", candidate) and "." in candidate:
            return candidate
    return None


def compute_bsj_from_coords(header_str: str, dic_circ_len: Dict[str, int]) -> str | None:
    match = re.search(r"\((-?\d+),(-?\d+)\)", header_str)
    if not match:
        return None
    orf_start_1based = int(match.group(1))
    orf_end_1based = int(match.group(2))
    orf_start_0, orf_nt_len = orf_coords_to_zero_based(orf_start_1based, orf_end_1based)
    if orf_nt_len <= 0:
        return "0"
    base_id = header_str.split("(")[0]
    circ_id_local = base_id.split("-ORF")[0] if "-ORF" in base_id else base_id
    circ_id_stripped = extract_circ_info_id(circ_id_local)
    circ_len = dic_circ_len.get(circ_id_local, 0) or dic_circ_len.get(circ_id_stripped, 0)
    if circ_len <= 0:
        return None
    if orf_start_0 + orf_nt_len <= circ_len:
        return "0"
    effective_nt_len = orf_effective_coding_nt_len(header_str, orf_start_1based, orf_end_1based)
    breakpoints: List[str] = []
    j1_dist = circ_len - (orf_start_0 % circ_len)
    current_j_dist = j1_dist
    while current_j_dist < effective_nt_len:
        aa_idx = (current_j_dist // 3) + 1
        rem = current_j_dist % 3
        if aa_idx <= 0:
            aa_idx = 1
        bp_str = f"{aa_idx - 1}.3" if rem == 0 else f"{aa_idx}.{rem}"
        breakpoints.append(bp_str)
        current_j_dist += circ_len
    return "|".join(breakpoints) if breakpoints else "0"


def _load_circ_len_map(circ_seq: str | None) -> Dict[str, int]:
    if not circ_seq:
        return {}
    circ_seq_path = Path(circ_seq)
    if not circ_seq_path.exists():
        return {}
    lengths: Dict[str, int] = {}
    current_name: str | None = None
    with circ_seq_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current_name = line[1:].split()[0].split(":")[0]
                lengths[current_name] = 0
            elif current_name is not None:
                lengths[current_name] = lengths.get(current_name, 0) + len(line)
    return lengths


def _resolve_bsj_for_header(
    header: str,
    dic_circ_len: Dict[str, int],
    force_compute_all: bool,
) -> str:
    if force_compute_all:
        computed = compute_bsj_from_coords(header, dic_circ_len)
        return computed if computed is not None else "0"
    token = extract_bsj_token_from_header(header)
    if token:
        return token
    computed = compute_bsj_from_coords(header, dic_circ_len)
    if computed is not None:
        return computed
    return "0"


def build_source_bsj_location(
    circ_orf: str,
    circ_mapping: str,
    circ_seq: str | None = None,
) -> Dict[str, str]:
    dic_circ_len = _load_circ_len_map(circ_seq)
    header_samples: List[str] = []
    circ_mapping_path = Path(circ_mapping) if circ_mapping else None
    if circ_mapping_path and circ_mapping_path.exists():
        with circ_mapping_path.open("r", encoding="utf-8", errors="ignore") as handle:
            handle.readline()
            for line in handle:
                cols = line.strip("\n").split("\t")
                if len(cols) >= 2:
                    header_samples.append(cols[1].split()[0])
    else:
        circ_orf_path = Path(circ_orf)
        if circ_orf_path.exists():
            with circ_orf_path.open("r", encoding="utf-8", errors="ignore") as handle:
                for line in handle:
                    if line.startswith(">"):
                        header_samples.append(line.strip()[1:].split()[0])

    standard_count = sum(
        1 for header in header_samples if is_standard_bsj_string(extract_bsj_token_from_header(header))
    )
    force_compute_all = bool(header_samples) and standard_count == 0

    dic_bsj: Dict[str, str] = {}
    if circ_mapping_path and circ_mapping_path.exists():
        with circ_mapping_path.open("r", encoding="utf-8", errors="ignore") as handle:
            handle.readline()
            for line in handle:
                cols = line.strip("\n").split("\t")
                if len(cols) < 2:
                    continue
                source_header = cols[1].split()[0]
                source_base = source_header.split("(")[0]
                src_bsj = _resolve_bsj_for_header(source_header, dic_circ_len, force_compute_all)
                if src_bsj is not None:
                    dic_bsj[source_header] = src_bsj
                    dic_bsj[source_base] = src_bsj
                elif source_base not in dic_bsj:
                    out_base = cols[0].split("(")[0]
                    fallback_bsj = dic_bsj.get(out_base, "0")
                    dic_bsj[source_header] = fallback_bsj
                    dic_bsj[source_base] = fallback_bsj
                out_base = cols[0].split("(")[0]
                if out_base not in dic_bsj and source_base in dic_bsj:
                    dic_bsj[out_base] = dic_bsj[source_base]
    else:
        circ_orf_path = Path(circ_orf)
        if circ_orf_path.exists():
            with circ_orf_path.open("r", encoding="utf-8", errors="ignore") as handle:
                for line in handle:
                    if line.startswith(">"):
                        header = line.strip()[1:].split()[0]
                        base_id = header.split("(")[0]
                        resolved = _resolve_bsj_for_header(header, dic_circ_len, force_compute_all)
                        dic_bsj[header] = resolved
                        dic_bsj[base_id] = resolved
    return dic_bsj

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


ENZYME_RULES: Dict[str, Dict[str, str]] = {
    "trypsin": {"name": "trypsin", "cut": "KR", "nocut": "P", "sense": "C"},
    "trypsin_nop": {"name": "trypsin_nop", "cut": "KR", "nocut": "", "sense": "C"},
    "lysc": {"name": "lysc", "cut": "K", "nocut": "", "sense": "C"},
    "legumain": {"name": "legumain", "cut": "ND", "nocut": "", "sense": "C"},
    "gluc": {"name": "gluc", "cut": "ED", "nocut": "", "sense": "C"},
    "aspn": {"name": "aspn", "cut": "D", "nocut": "", "sense": "N"},
    "chymotrypsin": {"name": "chymotrypsin", "cut": "FYWL", "nocut": "P", "sense": "C"},
    "argc": {"name": "argc", "cut": "R", "nocut": "", "sense": "C"},
}

ENZYME_ALIASES: Dict[str, str] = {
    "trp": "trypsin",
    "trypsin": "trypsin",
    "stricttrypsin": "trypsin",
    "kr": "trypsin",
    "trypsin_nop": "trypsin_nop",
    "trypsinnop": "trypsin_nop",
    "trypsin_relaxed": "trypsin_nop",
    "trypsinrelaxed": "trypsin_nop",
    "trypsin/p": "trypsin_nop",
    "trypsin_p": "trypsin_nop",
    "lysc": "lysc",
    "lys-c": "lysc",
    "lys_c": "lysc",
    "k": "lysc",
    "legumain": "legumain",
    "leg": "legumain",
    "nd": "legumain",
    "gluc": "gluc",
    "glu-c": "gluc",
    "glu_c": "gluc",
    "v8": "gluc",
    "ed": "gluc",
    "aspn": "aspn",
    "asp-n": "aspn",
    "asp_n": "aspn",
    "d": "aspn",
    "chymo": "chymotrypsin",
    "chymotrypsin": "chymotrypsin",
    "fywl": "chymotrypsin",
    "argc": "argc",
    "arg-c": "argc",
    "arg_c": "argc",
    "r": "argc",
}

_VALIDATION_OVERRIDES: Dict[str, Dict[str, str]] = {
    "stricttrypsin": {"name": "stricttrypsin", "cut": "KR", "nocut": "", "sense": "C"},
}

_CUT_SIGNATURE_TO_ENZYME: Dict[Tuple[frozenset[str], str], str] = {
    (frozenset("KR"), "C"): "trypsin",
    (frozenset("K"), "C"): "lysc",
    (frozenset("ND"), "C"): "legumain",
    (frozenset("ED"), "C"): "gluc",
    (frozenset("D"), "N"): "aspn",
    (frozenset("FYWL"), "C"): "chymotrypsin",
    (frozenset("R"), "C"): "argc",
}

_HEADER_SUFFIX_RE = re.compile(r"-ORF\d+_([A-Za-z0-9_]+)\(")


def normalize_enzyme_name(name: str) -> str:
    raw = str(name or "").strip().lower()
    if not raw:
        raise ValueError("Enzyme name cannot be empty.")
    if raw in ENZYME_ALIASES:
        return ENZYME_ALIASES[raw]
    compact = raw.replace(" ", "").replace("-", "").replace("_", "")
    if compact in ENZYME_ALIASES:
        return ENZYME_ALIASES[compact]
    supported = ", ".join(sorted(ENZYME_RULES.keys()))
    raise ValueError(f"Unknown enzyme '{name}'. Supported enzymes: {supported}")


def parse_enzyme_arg(value: Any) -> List[str]:
    if value is None:
        return ["trypsin"]
    tokens: List[str] = []
    if isinstance(value, str):
        parts = [p.strip() for p in re.split(r"[,\s]+", value) if p.strip()]
        tokens.extend(parts)
    elif isinstance(value, (list, tuple, set)):
        for item in value:
            if item is None:
                continue
            parts = [p.strip() for p in re.split(r"[,\s]+", str(item)) if p.strip()]
            tokens.extend(parts)
    else:
        parts = [p.strip() for p in re.split(r"[,\s]+", str(value)) if p.strip()]
        tokens.extend(parts)
    if not tokens:
        return ["trypsin"]
    result: List[str] = []
    for token in tokens:
        norm = normalize_enzyme_name(token)
        if norm not in result:
            result.append(norm)
    return result


def get_enzyme_rule(name: str) -> Dict[str, str]:
    norm = normalize_enzyme_name(name)
    return dict(ENZYME_RULES[norm])


def _get_validation_rule_by_name(name: str) -> Dict[str, str]:
    raw = str(name or "").strip().lower().replace(" ", "").replace("-", "").replace("_", "")
    if raw in _VALIDATION_OVERRIDES:
        return dict(_VALIDATION_OVERRIDES[raw])
    return get_enzyme_rule(name)


def is_cleavage_site(aa_seq: str, bond_after_0: int, rule: Dict[str, Any]) -> bool:
    seq_len = len(aa_seq)
    if bond_after_0 < 0 or bond_after_0 >= seq_len - 1:
        return False
    cut = str(rule.get("cut", "") or "").upper()
    if not cut:
        return False
    nocut = str(rule.get("nocut", "") or "").upper()
    sense = str(rule.get("sense", "C") or "C").strip().upper()
    left_aa = aa_seq[bond_after_0].upper()
    right_aa = aa_seq[bond_after_0 + 1].upper()
    if sense == "N":
        return right_aa in cut and (not nocut or left_aa not in nocut)
    return left_aa in cut and (not nocut or right_aa not in nocut)


def find_enzyme_window(
    aa_seq: str,
    bp_1based: int,
    enzyme_name: str = "trypsin",
    min_cleavages: int = 4,
    min_flank_aa: int = 35,
) -> Tuple[int, int]:
    clean_seq = aa_seq[:-1] if aa_seq.endswith("*") else aa_seq
    seq_len = len(clean_seq)
    if seq_len == 0:
        return (1, 0)
    bp = max(1, min(seq_len, int(bp_1based)))
    req_cleavages = max(1, int(min_cleavages))
    req_flank = max(0, int(min_flank_aa))
    rule = get_enzyme_rule(enzyme_name)

    left_1based = 1
    up_cleavages = 0
    for bond_1based in range(bp - 1, 0, -1):
        if is_cleavage_site(clean_seq, bond_1based - 1, rule):
            up_cleavages += 1
            cand_l = bond_1based + 1
            if up_cleavages >= req_cleavages and (bp - cand_l) >= req_flank:
                left_1based = cand_l
                break

    right_1based = seq_len
    down_cleavages = 0
    for bond_1based in range(bp, seq_len):
        if is_cleavage_site(clean_seq, bond_1based - 1, rule):
            down_cleavages += 1
            cand_r = bond_1based
            if down_cleavages >= req_cleavages and (cand_r - bp) >= req_flank:
                right_1based = cand_r
                break

    return (left_1based, right_1based)


def _infer_normalized_from_rules(enzymes: List[Dict[str, Any]]) -> Optional[str]:
    active = [e for e in enzymes if e.get("cut")]
    if not active:
        return None
    senses = {str(e.get("sense", "C")).upper() for e in active}
    if len(senses) == 1:
        sense = next(iter(senses))
        union_cut = frozenset("".join(str(e.get("cut", "")).upper() for e in active))
        if (union_cut, sense) in _CUT_SIGNATURE_TO_ENZYME:
            return _CUT_SIGNATURE_TO_ENZYME[(union_cut, sense)]
    for enz in active:
        raw_name = str(enz.get("name", "") or "").strip()
        if raw_name:
            try:
                return normalize_enzyme_name(raw_name)
            except ValueError:
                continue
    return None


def _parse_bool_flag(raw: Optional[str], default: bool = True) -> bool:
    if raw is None:
        return default
    val = raw.strip().lower()
    if val in {"1", "true", "yes"}:
        return True
    if val in {"0", "false", "no"}:
        return False
    return default


def _parse_int_flag(raw: Optional[str], default: int) -> int:
    if raw is None or not str(raw).strip():
        return default
    try:
        return int(float(str(raw).strip()))
    except ValueError:
        return default


def parse_workflow_enzyme(workflow_path: str) -> Dict[str, Any]:
    path = Path(workflow_path)
    kv: Dict[str, str] = {}
    if path.exists() and path.is_file():
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                stripped = line.strip()
                if not stripped or stripped.startswith("#") or "=" not in stripped:
                    continue
                key, value = stripped.split("=", 1)
                kv[key.strip()] = value.strip()

    enzymes: List[Dict[str, Any]] = []
    for slot in ("1", "2"):
        raw_name = kv.get(f"msfragger.search_enzyme_name_{slot}", "")
        if not raw_name:
            raw_name = kv.get(f"msfragger.misc.fragger.enzyme-dropdown-{slot}", "")
        cut_key = f"msfragger.search_enzyme_cut_{slot}"
        nocut_key = f"msfragger.search_enzyme_nocut_{slot}"
        sense_key = f"msfragger.search_enzyme_sense_{slot}"
        amc_key = f"msfragger.allowed_missed_cleavage_{slot}"

        cut = kv.get(cut_key, "").upper()
        nocut_present = nocut_key in kv
        nocut = kv.get(nocut_key, "").upper()
        sense = kv.get(sense_key, "").upper()
        amc = _parse_int_flag(kv.get(amc_key), 2)

        name_lower = raw_name.strip().lower()
        if slot == "2" and name_lower in {"", "null", "none"} and not cut:
            continue
        if name_lower in {"null", "none"} and not cut:
            continue

        if not cut and raw_name and name_lower not in {"nonspecific", "unspecific"}:
            try:
                inferred = _get_validation_rule_by_name(raw_name)
                cut = inferred["cut"]
                if not nocut_present:
                    nocut = inferred["nocut"]
                if not sense:
                    sense = inferred["sense"]
            except ValueError:
                pass

        if not sense:
            sense = "C"

        if raw_name or cut:
            enzymes.append(
                {
                    "name": raw_name or "custom",
                    "cut": cut,
                    "nocut": nocut,
                    "sense": sense,
                    "allowed_missed_cleavage": amc,
                }
            )

    if not enzymes:
        enzymes.append(
            {
                "name": "stricttrypsin",
                "cut": "KR",
                "nocut": "",
                "sense": "C",
                "allowed_missed_cleavage": 2,
            }
        )

    num_enzyme_termini = _parse_int_flag(kv.get("msfragger.num_enzyme_termini"), 2)
    clip_nterm_m = _parse_bool_flag(kv.get("msfragger.clip_nTerm_M"), True)
    max_amc = max(int(e.get("allowed_missed_cleavage", 2)) for e in enzymes)
    normalized = _infer_normalized_from_rules(enzymes)

    return {
        "workflow_path": str(workflow_path),
        "normalized_enzyme": normalized,
        "enzymes": enzymes,
        "num_enzyme_termini": num_enzyme_termini,
        "allowed_missed_cleavage": max_amc,
        "clip_nterm_m": clip_nterm_m,
    }


def _normalize_rule_spec(rule_spec: Any) -> Tuple[List[Dict[str, Any]], int, bool]:
    if rule_spec is None:
        return ([get_enzyme_rule("trypsin")], 2, True)
    if isinstance(rule_spec, str):
        return ([_get_validation_rule_by_name(rule_spec)], 2, True)
    if isinstance(rule_spec, dict):
        ntt = _parse_int_flag(str(rule_spec.get("num_enzyme_termini", 2)), 2)
        clip_m = bool(rule_spec.get("clip_nterm_m", True))
        if "enzymes" in rule_spec and isinstance(rule_spec["enzymes"], list):
            return (list(rule_spec["enzymes"]), ntt, clip_m)
        return ([rule_spec], ntt, clip_m)
    return ([get_enzyme_rule("trypsin")], 2, True)


def check_cleavage_boundary(
    source_aa: str,
    pep_start_0: int,
    pep_end_0: int,
    rule_spec: Any,
) -> bool:
    clean_seq = source_aa[:-1] if source_aa.endswith("*") else source_aa
    seq_len = len(clean_seq)
    if pep_start_0 < 0 or pep_end_0 > seq_len or pep_start_0 >= pep_end_0:
        return False

    enzymes, ntt, clip_nterm_m = _normalize_rule_spec(rule_spec)
    if ntt <= 0 or ntt >= 3:
        return True

    active_enzymes = [e for e in enzymes if str(e.get("cut", "") or "").strip()]
    if not active_enzymes:
        return True

    if pep_start_0 == 0 or (clip_nterm_m and pep_start_0 == 1 and clean_seq[0].upper() == "M"):
        n_valid = True
    else:
        n_valid = any(is_cleavage_site(clean_seq, pep_start_0 - 1, enz) for enz in active_enzymes)

    if pep_end_0 == seq_len:
        c_valid = True
    else:
        c_valid = any(is_cleavage_site(clean_seq, pep_end_0 - 1, enz) for enz in active_enzymes)

    if ntt >= 2:
        return n_valid and c_valid
    return n_valid or c_valid


def infer_enzyme_from_header(header: str) -> Optional[str]:
    token = str(header or "").split()[0]
    match = _HEADER_SUFFIX_RE.search(token)
    if not match:
        return None
    suffix = match.group(1)
    low_suffix = suffix.lower()
    if low_suffix in ENZYME_RULES:
        return low_suffix
    for ez in sorted(ENZYME_RULES.keys(), key=len, reverse=True):
        if low_suffix.endswith("_" + ez):
            return ez
    parts = suffix.split("_")
    for part in reversed(parts):
        low = part.lower()
        if low in ENZYME_RULES:
            return low
    return None

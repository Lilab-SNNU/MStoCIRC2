from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


MIN_OVERHANG = 2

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
    "stricttrypsin": "trypsin_nop",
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


def buffered_start(seq, bond, rule):
    if rule["sense"] == "N":
        if bond < 3 or any(aa in rule["cut"] for aa in seq[bond - 3 : bond]):
            return 1
    return max(1, bond - 2)


def cleavage_bonds(seq, enzyme):
    rule = get_enzyme_rule(enzyme)
    if rule["sense"] == "N":
        return [i for i in range(1, len(seq)) if seq[i] in rule["cut"] and seq[i-1] not in rule["nocut"]]
    return [i for i in range(1, len(seq)) if seq[i-1] in rule["cut"] and seq[i] not in rule["nocut"]]


def digest(seq, enzyme, true_start=True, max_length=35, missed=2, min_length=7, true_end=True):
    cuts = cleavage_bonds(seq, enzyme)
    if true_end:
        cuts.append(len(seq))
    if not cuts:
        return
    starts = []
    if true_start:
        starts.append((0, 0))
        if seq.startswith("M") and cuts[0] > 1:
            starts.append((0, 1))
    starts.extend((i + 1, k) for i, k in enumerate(cuts[:-1]))
    for i, a in starts:
        for b in cuts[i : i + missed + 1]:
            if b - a >= min_length and (max_length is None or b - a <= max_length):
                yield a, b, seq[a:b]


def spans_bsj(a, b, idx, phase, minimum=MIN_OVERHANG):
    return min(idx - a, b - idx + int(phase != 3)) >= minimum


def digestion_modes(enzyme):
    name = normalize_enzyme_name(enzyme)
    return ("trypsin", "trypsin_nop") if name == "trypsin" else (name,)


DIGEST_OPTIONS = dict(max_missed_cleavages=2, min_pep_len=7, max_pep_len=35)
DIGEST_DEFAULTS = dict(DIGEST_OPTIONS, min_overhang=MIN_OVERHANG)


def add_digest_options(parser):
    for name, default in DIGEST_OPTIONS.items():
        parser.add_argument("--" + name.replace("_", "-"), type=int, default=default,
                            help=f"BSJ peptide {name.replace('_', ' ')}. Default: {default}.")


def eligible_intervals(seq, points, enzyme, max_missed_cleavages=2, min_pep_len=7, max_pep_len=35,
                       min_overhang=MIN_OVERHANG, true_start=True, true_end=True):
    return {
        (a, b)
        for mode in digestion_modes(enzyme)
        for a, b, _ in digest(seq, mode, true_start, max_pep_len, max_missed_cleavages, min_pep_len, true_end)
        if any(spans_bsj(a, b, i, t, min_overhang) for i, t in points)
    }


def envelope(seq, intervals, enzyme):
    if not intervals:
        return (1, 0)
    bond = min(a for a, b in intervals)
    left = max(0, bond - 3)
    rule = get_enzyme_rule(enzyme)
    if rule["sense"] == "N":
        while left and any(aa in rule["cut"] for aa in seq[left:left + 3]):
            left -= 1
    return left + 1, max(b for a, b in intervals)


def find_enzyme_window(aa_seq, bp_1based, enzyme_name="trypsin", phase=3, **options):
    seq = aa_seq.rstrip("*")
    intervals = eligible_intervals(seq, [(bp_1based, phase)], enzyme_name, **options)
    return envelope(seq, intervals, enzyme_name)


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
    true_end: bool = True,
    require_n_cut: bool = False,
) -> bool:
    clean_seq = source_aa[:-1] if source_aa.endswith("*") else source_aa
    seq_len = len(clean_seq)
    if pep_start_0 < 0 or pep_end_0 > seq_len or pep_start_0 >= pep_end_0:
        return False

    if not true_end and pep_end_0 == seq_len:
        return False
    enzymes, ntt, clip_nterm_m = _normalize_rule_spec(rule_spec)
    if require_n_cut and not any(is_cleavage_site(clean_seq, pep_start_0 - 1, enz) for enz in enzymes):
        return False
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

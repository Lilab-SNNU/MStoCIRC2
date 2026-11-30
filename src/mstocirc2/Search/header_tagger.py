"""Regex-based PE tag processing: strip existing PE=\\d+, normalise spaces, append new PE tag."""
from __future__ import annotations
import re

_PE_PATTERN = re.compile(r"\bPE=\d+")
_SV_PATTERN = re.compile(r"\bSV=\d+")
_SPACES = re.compile(r"\s+")


def tag_header(header: str, pe_tag: str, sv_tag: str = "SV=1") -> str:
    header = _PE_PATTERN.sub("", header)
    header = _SV_PATTERN.sub("", header)
    header = _SPACES.sub(" ", header).strip()
    suffix = " ".join(part for part in (pe_tag.strip(), sv_tag.strip()) if part)
    if not header:
        return suffix
    if not suffix:
        return header
    return f"{header} {suffix}"

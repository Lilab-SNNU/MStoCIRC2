from __future__ import annotations

from collections import defaultdict
import logging
from pathlib import Path

from Bio.SeqIO.FastaIO import SimpleFastaParser

from .bsj_truncator import peptides

log = logging.getLogger(__name__)


def reference_hits(queries, references, kmer_size=6):
    indices = defaultdict(list)
    short = set()
    for q in queries:
        if len(q) < kmer_size:
            short.add(q)
        else:
            indices[q[:kmer_size]].append(q)
    hits = set()
    seen = set()
    for path in dict.fromkeys(references):
        if not path or path == "none":
            continue
        with Path(path).expanduser().open(encoding="utf-8") as handle:
            for _, raw in SimpleFastaParser(handle):
                seq = raw.upper().replace("I", "L")
                if seq in seen:
                    continue
                seen.add(seq)
                hits.update(q for q in short if q in seq)
                if short:
                    short.difference_update(hits)
                for i in range(len(seq) - kmer_size + 1):
                    key = seq[i : i + kmer_size]
                    if key in indices:
                        pending = []
                        for q in indices[key]:
                            if seq.startswith(q, i):
                                hits.add(q)
                            else:
                                pending.append(q)
                        if pending:
                            indices[key] = pending
                        else:
                            del indices[key]
    return hits


def filter_by_references(records, ref_fastas, kmer_size=6):
    contaminant = Path(__file__).resolve().parents[1] / "Search" / "contam.fasta"
    paths = list(ref_fastas)
    if contaminant.is_file():
        paths.append(str(contaminant))
    candidates = [peptides(r) if r.get("bp") else set() for r in records]
    windows = [r["sequence"].upper().replace("I", "L") for r in records]
    queries = set(windows)
    for group in candidates:
        queries.update(group)
    hits = reference_hits(queries, paths, kmer_size)
    kept = []
    contained = exhausted = 0
    for rec, seq, group in zip(records, windows, candidates):
        if seq in hits:
            contained += 1
        elif group and group.issubset(hits):
            exhausted += 1
        else:
            kept.append(rec)
    log.info("I/L-equivalent background matches: %d windows, %d additional peptide sets", contained, exhausted)
    return kept

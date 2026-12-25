from __future__ import annotations

import re
import gzip
from Bio.Seq import reverse_complement
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

_ORIGINS = {
    "nuclear": "nuclear",
    "nucleus": "nuclear",
    "chrc": "chloroplast",
    "chrpt": "chloroplast",
    "pt": "chloroplast",
    "chloroplast": "chloroplast",
    "plastid": "chloroplast",
    "chrm": "mitochondrion",
    "chrmt": "mitochondrion",
    "mt": "mitochondrion",
    "chrmit": "mitochondrion",
    "mitochondrion": "mitochondrion",
    "mitochondrial": "mitochondrion",
}
_ORIGINS.update(c="chloroplast", m="mitochondrion")
_TOKEN = re.compile(
    r"(?<![A-Za-z0-9])(chrc|chrm|chrpt|chrmt|chrmit|chloroplast|plastid|mitochondrion|mitochondrial)(?![A-Za-z0-9])",
    re.I,
)
_LOCUS = re.compile(r"(?:^|[\s;|])locus=([^\s:;|]+)(?::(\d+)-(\d+)(?:\(([+-])\))?)?", re.I)


def header_fields(header):
    meta = {
        k.lower(): v
        for k, v in re.findall(r"(?:^|[\s;|])(origin|genes|strand|chr|chrom|chromosome|start|end)=([^\s;]+)", header.lstrip(">"), re.I)
    }
    for key in ("chrom", "chromosome"):
        if key in meta:
            meta.setdefault("chr", meta.pop(key))
    if "chr" in meta:
        meta["chr"] = meta["chr"].split("|")[0]
    locus = _LOCUS.search(header.lstrip(">"))
    if locus:
        chrom, start, end, strand = locus.groups()
        meta["chr"] = chrom
        if start and end:
            meta.update(start=int(start), end=int(end), locus=locus.group(0).strip())
        if strand:
            meta["strand"] = strand
    if "origin" in meta:
        meta["origin"] = meta["origin"].split("|")[0]
    if "chr" not in meta:
        match = _TOKEN.search(re.sub(r"\b\w+=\S+", "", header))
        if match:
            meta["chr"] = match.group()
    return meta


def detect_genome_origin(header, meta=None):
    for data in (meta or {}, header_fields(header)):
        for key in ("origin", "chr", "chrom", "chromosome", "locus"):
            value = str(data.get(key, "")).strip().lower()
            if key == "locus":
                value = value.removeprefix("locus=").split(":")[0]
            if value in _ORIGINS:
                return _ORIGINS[value]
    return "nuclear"


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8-sig")
    return Path(path).open(encoding="utf-8-sig")


def read_ci(path):
    rows = {}
    names = {}
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                continue
            keys = [v.lower().lstrip("#") for v in fields]
            if "start" in keys and "end" in keys and any(k in keys for k in ("id", "circ_id", "circrna_id")):
                names = dict(zip(keys, range(len(keys))))
                continue
            if line.startswith("#"):
                continue
            m = header_fields(line)
            if names:
                data = {k: fields[i] for k, i in names.items() if i < len(fields)}
                ident = next(data[k] for k in ("id", "circ_id", "circrna_id") if k in data)
                for k in ("chr", "chromosome", "chrom", "start", "end", "strand", "origin", "gene", "genes", "host_gene_id"):
                    if data.get(k):
                        m[{"chromosome": "chr", "chrom": "chr", "gene": "genes"}.get(k, k)] = data[k]
                if data.get("exon_blocks_1based"):
                    blocks = sorted(tuple(map(int, b.split("-"))) for b in data["exon_blocks_1based"].strip(";").split(";"))
                    if (blocks[0][0] != int(m["start"]) or blocks[-1][1] != int(m["end"])
                            or any(a < 1 or b < a for a, b in blocks)
                            or any(x[1] >= y[0] for x, y in zip(blocks, blocks[1:]))
                            or int(data.get("exon_count", len(blocks))) != len(blocks)):
                        raise ValueError(f"Invalid exon coordinates: {ident}")
                    m["blocks"] = blocks
                    m["locus"] = f'{m["chr"]}:{m["start"]}-{m["end"]}({m["strand"]})'
            elif (
                len(fields) >= 9
                and fields[3].isdigit()
                and fields[4].isdigit()
                and fields[6] in ("+", "-", ".")
                and "=" in fields[8]
            ):
                attrs = attributes(fields[8])
                ident = attrs.get("ID", attrs.get("circ_id", ""))
                m.update(
                    chr=fields[0],
                    start=int(fields[3]),
                    end=int(fields[4]),
                    strand=fields[6],
                    genes=attrs.get("gene", attrs.get("genes", "")),
                )
            elif len(fields) >= 12 and fields[3].isdigit() and fields[4].isdigit():
                ident = fields[0]
                m.update(
                    chr=fields[2], start=int(fields[3]), end=int(fields[4]), genes=fields[7], strand=fields[8]
                )
            elif len(fields) >= 4 and fields[1].isdigit() and fields[2].isdigit():
                ident = fields[3]
                m.update(
                    chr=fields[0],
                    start=int(fields[1]) + 1,
                    end=int(fields[2]),
                    strand=fields[5] if len(fields) > 5 else ".",
                )
                if len(fields) >= 12 and fields[9].isdigit():
                    m["blocks"] = [
                        (int(fields[1]) + int(i) + 1, int(fields[1]) + int(i) + int(n))
                        for i, n in zip(fields[11].rstrip(",").split(","), fields[10].rstrip(",").split(","))
                    ]
            elif len(fields) >= 4 and fields[2].isdigit() and fields[3].isdigit():
                ident = fields[0]
                m.update(chr=fields[1], start=int(fields[2]), end=int(fields[3]))
                for field in fields[4:]:
                    if field in ("+", "-"):
                        m["strand"] = field
                    elif field.lower() in _ORIGINS and len(field) > 2:
                        m["origin"] = field
                    elif "=" not in field and field not in ("", ".", "NA"):
                        m.setdefault("genes", field)
            else:
                continue
            if ident:
                rows[ident] = m
    return rows


def attributes(text):
    return {k: v for k, v in re.findall(r'(?:^|;)\s*([^;=\s]+)[=\s]+"?([^";]+)', text)}


def chrom_key(chrom):
    origin = detect_genome_origin("", {"chr": chrom})
    return origin if origin != "nuclear" else chrom.lower().removeprefix("chr")


def splice(genome, chrom, strand, blocks):
    dna = genome[chrom]
    if not blocks or blocks[0][0] < 1 or blocks[-1][1] > len(dna) or strand not in ("+", "-"):
        raise ValueError(f"Invalid splice coordinates for {chrom} {strand}")
    seq = "".join(dna[a - 1:b] for a, b in blocks)
    return seq if strand == "+" else reverse_complement(seq)


def project(blocks, strand, pos):
    offset = 0
    for a, b in sorted(blocks, reverse=strand == "-"):
        if a <= pos <= b:
            return offset + (pos - a if strand == "+" else b - pos) + 1
        offset += b - a + 1
    return None


def assign_cds(meta, gff, genome=None):
    if not gff or gff == "none":
        return
    coding = defaultdict(list)
    explicit = defaultdict(set)
    parents = {}
    exons = defaultdict(list)
    with open_text(gff) as handle:
        for line in handle:
            f = line.rstrip().split("\t")
            if len(f) != 9 or line.startswith("#") or f[6] not in ("+", "-"):
                continue
            kind = f[2].lower()
            if kind not in {"cds", "start_codon", "transcript", "mrna", "exon"}:
                continue
            a = attributes(f[8])
            if kind in ("mrna", "transcript"):
                parents[a.get("ID", "")] = a.get("Parent", a.get("gene_id", ""))
                continue
            chrom, strand = chrom_key(f[0]), f[6]
            start, end = int(f[3]), int(f[4])
            pos = start if strand == "+" else end
            for tx in (a.get("transcript_id") or a.get("Parent") or a.get("gene_id") or a.get("ID") or "").split(
                ","
            ):
                if not tx:
                    continue
                k = chrom, strand, tx
                if a.get("gene_id"):
                    parents[tx] = a["gene_id"]
                if kind == "exon":
                    exons[k].append((start, end))
                elif kind == "start_codon":
                    explicit[k].update(range(start, end + 1))
                else:
                    coding[k].append((start, end, f[7]))
    index = defaultdict(list)
    for key in coding.keys() | explicit.keys():
        chrom, strand, tx = key
        reverse = strand == "-"
        positions = sorted(explicit[key], reverse=reverse)
        if not positions:
            cds = sorted(coding[key], reverse=reverse)
            if cds[0][2] not in (".", "0"):
                continue
            for a, b, phase in cds:
                positions.extend(range(b, max(a - 1, b - 3), -1) if reverse else range(a, min(b + 1, a + 3)))
                if len(positions) >= 3:
                    break
            positions = positions[:3]
        if len(positions) == 3:
            index[chrom, strand].append((positions[0], tx, positions))
    for group in index.values():
        group.sort()

    def gene_key(x):
        return x.split(":")[-1].split(".")[0].lower()

    for m in meta.values():
        strand = m.get("strand")
        if strand not in ("+", "-") or not all(m.get(k) is not None for k in ("chr", "start", "end", "length")):
            continue
        chrom = chrom_key(m["chr"])
        lo, hi = int(m["start"]), int(m["end"])
        length = m["length"]
        seq = m.get("sequence")
        genes = {
            gene_key(x)
            for x in re.split("[,|;]", m.get("host_gene_id") or m.get("genes", ""))
            if x.lower() not in ("", ".", "none", "na", "-")
        }
        group = index[chrom, strand]
        for pos, tx, positions in group[bisect_left(group, (lo,)) : bisect_left(group, (hi + 1,))]:
            if genes and not genes.intersection({gene_key(tx), gene_key(parents.get(tx, ""))}):
                continue
            paths = set()
            if m.get("blocks"):
                paths.add(tuple(sorted(m["blocks"])))
            else:
                for left in ([lo, lo + 1] if m.get("locus") or hi - lo == length else [lo]):
                    if left < 1:
                        continue
                    if hi - left + 1 == length:
                        paths.add(((left, hi),))
                    blocks = tuple(sorted({(max(a, left), min(b, hi)) for a, b in exons[chrom, strand, tx] if b >= left and a <= hi}))
                    if blocks and blocks[0][0] == left and blocks[-1][1] == hi:
                        paths.add(blocks)
            for blocks in paths:
                if sum(b - a + 1 for a, b in blocks) != length:
                    continue
                offsets = [project(blocks, strand, p) for p in positions]
                start = offsets[0]
                if not start or offsets != [start, start + 1, start + 2]:
                    continue
                if seq:
                    codon = seq[start - 1:start + 2]
                    if genome is not None:
                        if chrom not in genome or splice(genome, chrom, strand, blocks) != seq:
                            continue
                    elif codon != "ATG":
                        continue
                m.setdefault("cds_starts", set()).add(start)
                m.setdefault("cds_evidence", {}).setdefault(start, set()).add(
                    f"{tx}@{m['chr']}:{','.join(map(str, positions))}({strand})"
                )

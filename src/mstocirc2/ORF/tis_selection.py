from __future__ import annotations

from collections import defaultdict
import csv
from hashlib import sha256
import logging

from .translationai import score_sites

log = logging.getLogger(__name__)

MUT_ATG_THRESHOLD = 1e-4
KOZAK_PWM = {
    "plant": {
        2: {"A": 1.0, "C": 0.5},
        3: {"A": 3.0, "G": 2.0},
        4: {"A": 1.0, "C": 1.0},
        5: {"A": 1.0, "C": 0.5},
        9: {"G": 2.5},
        10: {"C": 1.5},
    },
    "animal": {
        0: {"G": 1.0},
        1: {"C": 1.0},
        2: {"C": 1.0},
        3: {"A": 3.0, "G": 2.5},
        4: {"C": 1.0},
        5: {"C": 1.0},
        9: {"G": 2.0},
    },
}
KOZAK_MAX = {k: sum(max(w.values()) for w in pwm.values()) for k, pwm in KOZAK_PWM.items()}


def circular_context(seq, start, size):
    pos = start % len(seq)
    return (seq * ((pos + size + len(seq) - 1) // len(seq)))[pos : pos + size]


def kozak_score(seq, pos, kingdom="plant"):
    window = circular_context(seq, pos - 6, 12).upper()
    score = sum(weights.get(window[i], 0.0) for i, weights in KOZAK_PWM[kingdom].items())
    return score / KOZAK_MAX[kingdom]


def mutate_start(seq, pos):
    bases = list(seq)
    for offset, base in enumerate("ATG"):
        bases[(pos + offset) % len(seq)] = base
    return "".join(bases)


def sd_score(seq, pos):
    return (
        max(sum(a == b for a, b in zip(circular_context(seq, pos - gap - 6, 6), "AGGAGG")) for gap in range(4, 13))
        / 6.0
    )


def event_key(ev, flank):
    entry = ev["entry"]
    length = entry.get("ranking_len", len(entry["aa_no_stop"]))
    i = min(ev["aa_idx"], length)
    cover = min(flank, i - 1) + min(flank, length - i)
    context = entry["context"]
    return cover, length, context, entry["junction_context"]


def group_candidates(records, flank, codons):
    groups = defaultdict(dict)
    for record in records:
        aa = record["sequence"].rstrip("*")
        nt = record["nt_sequence"][: len(aa) * 3]
        start = record["_start"]
        circle = record["_circle"]
        sc = nt[:3]
        if sc not in record.get("_starts", codons):
            raise ValueError(f"Unknown start codon for {record['header']}: {sc}")
        context = circular_context(circle, start - 1, len(circle))
        rolling = "_RCT(" in record["header"]
        length = min(len(aa), len(circle)) if rolling else len(aa)
        ranking_bps = "|".join(
            bp for bp in record["_bps"].split("|")
            if int(bp.split(".")[0]) + int(bp.endswith(".3")) <= length
        )
        e = dict(
            ranking_len=length,
            is_rct=rolling,
            base=record["_base"],
            raw_header=record["header"],
            start=start,
            end=record["_end"],
            gene=record["_gene"],
            aa_no_stop=aa,
            nt_no_stop=nt,
            codon=sc,
            order=record["order"],
            breakpoints_raw=record["_bps"],
            circle=circle,
            origin=record["_origin"],
            anchor=record["_anchor"],
            meta=record["_meta"],
            context=sha256(context.encode("ascii")).hexdigest(),
            junction_context=sha256((context + "|" + ranking_bps).encode("ascii")).hexdigest(),
        )
        for bp in record["_bps"].split("|"):
            i, t = map(int, bp.split("."))
            ev = dict(entry=e, aa_idx=i, bp_type=t, model="not_required", score=None)
            group = groups[e["base"], t]
            if start not in group or event_key(ev, flank) > event_key(group[start], flank):
                group[start] = ev
    return groups


def start_priority(entry):
    return 1 if entry["anchor"] else 2 if entry["codon"] == "ATG" else 3


def choose_starts(groups, flank, kingdom="plant"):
    pending = set()
    pools = {}
    for key, group in groups.items():
        for ev in group.values():
            e = ev["entry"]
            ev.update(model="not_required", score=None, raw_score=None)
            ev["tier"] = start_priority(e)
        tier = min(ev["tier"] for ev in group.values())
        pool = [ev for ev in group.values() if ev["tier"] == tier]
        pools[key] = pool
        if len(pool) < 2:
            continue
        for ev in pool:
            e = ev["entry"]
            site = e["circle"], e["start"] - 1
            if e["origin"] != "nuclear":
                ev["model"] = "Shine-Dalgarno"
                ev["score"] = sd_score(*site)
            else:
                if tier == 3:
                    site = mutate_start(*site), site[1]
                ev["model"] = "TranslationAI_mutATG" if tier == 3 else "TranslationAI"
                ev["site"] = site
                pending.add(site)
    log.info("Candidate groups: %d. Distinct nuclear sites requiring inference: %d", len(groups), len(pending))
    try:
        scores = score_sites(pending) if pending else {}
    except (ImportError, OSError) as exc:
        log.warning("TranslationAI unavailable, using %s Kozak PWM: %s", kingdom, exc)
        scores = None
    selected = {}
    fallback = 0
    for key, pool in pools.items():
        if "site" in pool[0]:
            for ev in pool:
                site = ev.pop("site")
                if scores is not None:
                    ev["score"] = ev["raw_score"] = scores[site]
            if scores is None or (
                pool[0]["tier"] == 3 and max(ev["score"] for ev in pool) < MUT_ATG_THRESHOLD
            ):
                fallback += 1
                for ev in pool:
                    e = ev["entry"]
                    ev.update(model="Kozak_fallback", score=kozak_score(e["circle"], e["start"] - 1, kingdom))
        selected[key] = max(pool, key=lambda ev: (ev["score"] or 0.0, event_key(ev, flank)))
    log.info("Kozak fallback groups: %d", fallback)
    return selected


def archive_tis(path, groups, selected):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(
            "circRNA_ID Origin bp_type Start_1based End_1based Codon Parent_CDS Priority Model Score Winner Source_ORF BSJ Source_AA_Seq Source_NT_Seq Locus Genes CDS_Evidence TranslationAI_Raw".split()
        )
        for key, group in groups.items():
            for ev in group.values():
                e = ev["entry"]
                m = e["meta"]
                writer.writerow(
                    [
                        e["base"],
                        e["origin"],
                        key[1],
                        e["start"],
                        e["end"],
                        e["codon"],
                        int(e["anchor"]),
                        ev["tier"],
                        ev["model"],
                        ev["score"] if ev["score"] is not None else "NA",
                        int(ev is selected[key]),
                        e["raw_header"],
                        e["breakpoints_raw"],
                        e["aa_no_stop"],
                        e["nt_no_stop"],
                        m.get("locus", ""),
                        m.get("genes", ""),
                        ";".join(sorted(m.get("cds_evidence", {}).get(e["start"], ()))),
                        ev["raw_score"] if ev.get("raw_score") is not None else "NA",
                    ]
                )

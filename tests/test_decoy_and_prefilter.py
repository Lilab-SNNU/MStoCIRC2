import unittest
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import SeqIO

from mstocirc2.ORF.bsj_truncator import (
    DIGEST_DEFAULTS,
    exposed_nterm,
    group_candidates,
    postprocess_orf_records,
)
from mstocirc2.ORF.enzyme_rules import eligible_intervals
from mstocirc2.ORF.tis_selection import choose_starts
from mstocirc2.Search.fasta_assembler import assemble_database, decoy_sequence


def digest_with_rules(seq, rules, max_missed=2, min_len=7, max_len=35):
    cuts = {0, len(seq)}
    for r in rules:
        cut = r["cut"]
        nocut = r["nocut"]
        if r["sense"] == "N":
            for i in range(1, len(seq)):
                if seq[i] in cut and (not nocut or seq[i - 1] not in nocut):
                    cuts.add(i)
        else:
            for i in range(1, len(seq)):
                if seq[i - 1] in cut and (not nocut or seq[i] not in nocut):
                    cuts.add(i)
    ordered = sorted(cuts)
    out = []
    for idx, a in enumerate(ordered[:-1]):
        for b in ordered[idx + 1 : idx + 2 + max_missed]:
            if min_len <= b - a <= max_len:
                out.append(seq[a:b])
    return out


class TestCleavagePreservingDecoy(unittest.TestCase):
    def setUp(self):
        self.samples = [
            "MGGASDFGHRTVQWYLKPAFGHMNLKRSTVWYADEPQLR",
            "AMKTLPQWNVSRGYHDFCEIKPQRVMLTASWDFK",
            "MKLPVWASDFGRTHNMYLKPRQSTVDEFWGKAAAR",
            "QWNVLDASFGTRPKLMPQERSTYWKDPAVFLMN",
            "MAAAAKBBBBKCCCCPDDDDREEEEKFFFFRGGGG",
            "MABABAKCDCDEFRGHGHPRIJKLMDNDPQRS",
            "MSDFGAKPQRTVWYLMKRPSWDEFLK",
            "KPWDFGMRLPTNVASK",
            "MALPALAK",
        ]

    def _assert_symmetry(self, build_rules, eval_rule_sets, label):
        for eval_rules in eval_rule_sets:
            t_all = d_all = t_noncut = d_noncut = 0
            t_lens = Counter()
            d_lens = Counter()
            cut_union = "".join(r["cut"] for r in eval_rules)
            sense = eval_rules[0]["sense"]
            for s in self.samples:
                ds = decoy_sequence(s, cleavage_rules=build_rules)
                self.assertEqual(Counter(ds), Counter(s), label)
                if s.startswith("M"):
                    self.assertTrue(ds.startswith("M"), label)
                else:
                    self.assertFalse(ds.startswith("M"), label)
                t_peps = digest_with_rules(s, eval_rules)
                d_peps = digest_with_rules(ds, eval_rules)
                t_all += len(t_peps)
                d_all += len(d_peps)
                for p in t_peps:
                    t_lens[min(len(p), 11)] += 1
                    term = p[0] if sense == "N" else p[-1]
                    if term not in cut_union:
                        t_noncut += 1
                for p in d_peps:
                    d_lens[min(len(p), 11)] += 1
                    term = p[0] if sense == "N" else p[-1]
                    if term not in cut_union:
                        d_noncut += 1
            self.assertEqual(d_all, t_all, label)
            self.assertEqual(d_noncut, t_noncut, label)
            self.assertEqual(d_lens, t_lens, label)

    def test_single_and_dual_enzymes(self):
        cases = [
            ("trypsin_union", [{"cut": "KR", "nocut": "P", "sense": "C"}], [
                [{"cut": "KR", "nocut": "P", "sense": "C"}],
                [{"cut": "KR", "nocut": "", "sense": "C"}],
            ]),
            ("trypsin_nop", [{"cut": "KR", "nocut": "", "sense": "C"}], [
                [{"cut": "KR", "nocut": "", "sense": "C"}],
            ]),
            ("dual_k_rnop", [
                {"cut": "KR", "nocut": "P", "sense": "C"},
                {"cut": "K", "nocut": "", "sense": "C"},
            ], [
                [
                    {"cut": "KR", "nocut": "P", "sense": "C"},
                    {"cut": "K", "nocut": "", "sense": "C"},
                ],
            ]),
            ("aspn", [{"cut": "D", "nocut": "", "sense": "N"}], [
                [{"cut": "D", "nocut": "", "sense": "N"}],
            ]),
            ("chymotrypsin", [{"cut": "FLYW", "nocut": "P", "sense": "C"}], [
                [{"cut": "FLYW", "nocut": "P", "sense": "C"}],
            ]),
            ("gluc", [{"cut": "ED", "nocut": "", "sense": "C"}], [
                [{"cut": "ED", "nocut": "", "sense": "C"}],
            ]),
        ]
        for label, build_rules, eval_sets in cases:
            with self.subTest(label=label):
                self._assert_symmetry(build_rules, eval_sets, label)

    def test_guards_and_palindrome(self):
        rules_krp = [{"cut": "KR", "nocut": "P", "sense": "C"}]
        self.assertEqual(decoy_sequence("KALPR", cleavage_rules=rules_krp), "KLPAR")
        self.assertEqual(decoy_sequence("AMK", cleavage_rules=rules_krp), "AMK")
        self.assertEqual(decoy_sequence("MA", cleavage_rules=rules_krp), "MA")
        pal = "MABAK"
        dpal = decoy_sequence(pal, cleavage_rules=rules_krp)
        self.assertNotEqual(dpal, pal)
        self.assertEqual(Counter(dpal), Counter(pal))
        for bad_seq in ("MKALPR", "KAVLPQR", "RPLVAK", "QMLPKR"):
            d = decoy_sequence(bad_seq, cleavage_rules=rules_krp)
            self.assertEqual(Counter(d), Counter(bad_seq))
            orig_pairs = {(i, bad_seq[i : i + 2]) for i in range(len(bad_seq) - 1) if bad_seq[i] in "KR" and bad_seq[i + 1] == "P"}
            decoy_pairs = {(i, d[i : i + 2]) for i in range(len(d) - 1) if d[i] in "KR" and d[i + 1] == "P"}
            self.assertEqual(decoy_pairs, orig_pairs)
        self.assertEqual(decoy_sequence("M", cleavage_rules=rules_krp), "M")
        self.assertEqual(decoy_sequence("", cleavage_rules=rules_krp), "")
        self.assertEqual(decoy_sequence("AMKLPQ", cleavage_rules=[]), "QPLKMA")

    def test_assemble_database_wiring(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            circ = root / "circ.fa"
            lin = root / "lin.fa"
            contam = root / "contam.fa"
            wf = root / "search.workflow"
            circ.write_text(">c1\nMKALPRQDFGWY\n", encoding="utf-8")
            lin.write_text(">sp|P1|TEST\nMDFGLKWYPQAR\n", encoding="utf-8")
            contam.write_text(">contam_1\nMNPQDAFGKLDR\n", encoding="utf-8")
            wf.write_text(
                "msfragger.search_enzyme_name_1=aspn\n"
                "msfragger.search_enzyme_cut_1=D\n"
                "msfragger.search_enzyme_nocut_1=\n"
                "msfragger.search_enzyme_sense_1=N\n",
                encoding="utf-8",
            )
            db_ez = assemble_database(str(circ), str(lin), str(root / "o1"), str(contam), enzyme="trypsin")
            with db_ez.open(encoding="utf-8") as handle:
                recs_ez = {r.id: str(r.seq) for r in SeqIO.parse(handle, "fasta")}
            self.assertEqual(recs_ez["rev_c1"], decoy_sequence("MKALPRQDFGWY", enzyme="trypsin"))
            self.assertEqual(recs_ez["rev_sp|P1|TEST"], decoy_sequence("MDFGLKWYPQAR", enzyme="trypsin"))

            db_wf = assemble_database(str(circ), str(lin), str(root / "o2"), str(contam), workflow_path=wf)
            with db_wf.open(encoding="utf-8") as handle:
                recs_wf = {r.id: str(r.seq) for r in SeqIO.parse(handle, "fasta")}
            aspn_rules = [{"cut": "D", "nocut": "", "sense": "N"}]
            self.assertEqual(recs_wf["rev_c1"], decoy_sequence("MKALPRQDFGWY", cleavage_rules=aspn_rules))
            self.assertEqual(recs_wf["rev_contam_1"], decoy_sequence("MNPQDAFGKLDR", cleavage_rules=aspn_rules))

            dual = [
                {"cut": "KR", "nocut": "P", "sense": "C"},
                {"cut": "K", "nocut": "", "sense": "C"},
            ]
            db_cr = assemble_database(str(circ), str(lin), str(root / "o3"), str(contam), cleavage_rules=dual)
            with db_cr.open(encoding="utf-8") as handle:
                recs_cr = {r.id: str(r.seq) for r in SeqIO.parse(handle, "fasta")}
            self.assertEqual(recs_cr["rev_c1"], decoy_sequence("MKALPRQDFGWY", cleavage_rules=dual))


class TestCpPrefilter(unittest.TestCase):
    def _make_record(self, aa, bp_idx, bp_type=3, header="c1-ORF1_ATG(1,90):g:10.3"):
        nt = "ATG" + "GCT" * (len(aa) - 1)
        circle = "ATG" + "GCT" * (bp_idx - 1)
        return dict(
            header=header,
            sequence=aa,
            nt_sequence=nt,
            order=(0, 1),
            _start=1,
            _end=len(nt),
            _base="c1",
            _gene="g",
            _circle=circle,
            _starts=["ATG"],
            _origin="nuclear",
            _anchor=True,
            _meta={"genes": "g"},
            _bps=f"{bp_idx}.{bp_type}",
        )

    def test_prefilter_shrinks_window_and_drops_all_background(self):
        aa = "MASDFGHLQWEK"
        bp_idx = 6
        rec = self._make_record(aa, bp_idx, 3, f"c1-ORF1_ATG(1,{3*len(aa)}):g:{bp_idx}.3")
        groups = group_candidates([rec], 35, ["ATG"])
        selected = choose_starts(groups, 35)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            empty_ref = root / "empty.fa"
            empty_ref.write_text(">none\nZZZZZZZZZZ\n", encoding="utf-8")
            full_rows = postprocess_orf_records([], selection=(groups, selected), references=[str(empty_ref)])
            self.assertEqual(len(full_rows), 1)
            bg_ref = root / "bg.fa"
            bg_ref.write_text(f">lin\n{aa.replace('L', 'I')}\n", encoding="utf-8")
            all_intervals = eligible_intervals(aa, [(bp_idx, 3)], "trypsin", true_start=True, true_end=True, **DIGEST_DEFAULTS)
            self.assertTrue(all_intervals)
            with self.assertLogs("mstocirc2.ORF.bsj_truncator", level="INFO") as cm:
                kept_all_bg = postprocess_orf_records([], selection=(groups, selected), references=[str(bg_ref)])
            self.assertEqual(kept_all_bg, [])
            self.assertTrue(any("'primary_background': 1" in line for line in cm.output))

        aa2 = "MAAAAGGGGGKLLKQQWWYYFKVVNNCCPPQGK"
        bp2 = 19
        rec2 = self._make_record(aa2, bp2, 3, f"c2-ORF1_ATG(1,{3*len(aa2)}):g:{bp2}.3")
        groups2 = group_candidates([rec2], 35, ["ATG"])
        selected2 = choose_starts(groups2, 35)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref_none = root / "none.fa"
            ref_none.write_text(">none\nZZZZZZZZZZ\n", encoding="utf-8")
            ref_bg = root / "bg.fa"
            ref_bg.write_text(f">lin\n{aa2[:22]}\n", encoding="utf-8")
            no_filter = postprocess_orf_records([], selection=(groups2, selected2), references=[str(ref_none)])
            filtered = postprocess_orf_records([], selection=(groups2, selected2), references=[str(ref_bg)])
            self.assertEqual(len(no_filter), 1)
            self.assertEqual(len(filtered), 1)
            self.assertLess(len(filtered[0]["covered"]), len(no_filter[0]["covered"]))
            self.assertNotIn(aa2[:22].replace("I", "L"), filtered[0]["covered"])
            if filtered[0]["left"] > 1:
                local_pts = [(int(i), int(t)) for i, t in (p.split(".") for p in filtered[0]["bp"].split("|"))]
                self.assertFalse(exposed_nterm(filtered[0]["sequence"], local_pts, "trypsin", DIGEST_DEFAULTS))

        aa3 = "MASDFGHKQQWWYYFFKTTLLSSAAKGGHHDDPPKVVNNCCPPQGKAA"
        bp_a = 6
        bp_b = 40
        nt3 = "ATG" + "GCT" * (len(aa3) - 1)
        rec3 = dict(
            header=f"c3-ORF1_ATG(1,{3*len(aa3)}):g:{bp_a}.3|{bp_b}.3",
            sequence=aa3,
            nt_sequence=nt3,
            order=(0, 1),
            _start=1,
            _end=len(nt3),
            _base="c3",
            _gene="g",
            _circle=nt3,
            _starts=["ATG"],
            _origin="nuclear",
            _anchor=True,
            _meta={"genes": "g"},
            _bps=f"{bp_a}.3|{bp_b}.3",
        )
        groups3 = group_candidates([rec3], 35, ["ATG"])
        selected3 = choose_starts(groups3, 35)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref_none = root / "none.fa"
            ref_none.write_text(">none\nZZZZZZZZZZ\n", encoding="utf-8")
            ref_bg = root / "bg.fa"
            ref_bg.write_text(f">lin\n{aa3[:26]}\n", encoding="utf-8")
            no_filter3 = postprocess_orf_records([], selection=(groups3, selected3), references=[str(ref_none)])
            filtered3 = postprocess_orf_records([], selection=(groups3, selected3), references=[str(ref_bg)])
            self.assertEqual(len(no_filter3), 2)
            self.assertEqual(len(filtered3), 1)
            self.assertLess(
                sum(len(r["sequence"]) for r in filtered3),
                sum(len(r["sequence"]) for r in no_filter3),
            )
            self.assertGreater(filtered3[0]["left"], 1)
            pts3 = [(int(i), int(t)) for i, t in (p.split(".") for p in filtered3[0]["bp"].split("|"))]
            self.assertFalse(exposed_nterm(filtered3[0]["sequence"], pts3, "trypsin", DIGEST_DEFAULTS))


if __name__ == "__main__":
    unittest.main()

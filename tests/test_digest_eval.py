import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from mstocirc2 import integrated_pipeline
from mstocirc2.cli import build_parser
from mstocirc2.Eval.evidence_scorer import evaluate_peptide_on_orf
from mstocirc2.Eval.mass_spec_parser import is_excluded_protein, process_ms_directory
from mstocirc2.Eval.paper_pipeline import filter_and_map_peptides_to_source_orfs, load_mapping_context
from mstocirc2.ORF import command_runner
from mstocirc2.ORF.enzyme_rules import get_enzyme_rule


class OrfSettings(unittest.TestCase):
    def test_build_limits(self):
        for options, expected in (([], (2, 7, 35)), (["--max-missed-cleavages", "3", "--min-pep-len", "8",
                                                     "--max-pep-len", "50"], (3, 8, 50))):
            with self.subTest(options=options), TemporaryDirectory() as tmp:
                d = Path(tmp)
                f = d / "test.fa"
                f.write_text(">x\n" + "GCC"*6 + "TAA" + "ATG" + "GCC"*4 + "\n")
                args = build_parser().parse_args(["orf", "-cs", str(f), "-o", str(d/"result"), *options])
                args.min_overhang = 1
                with patch.object(command_runner, "translate_circ_orfs", wraps=command_runner.translate_circ_orfs) as translate, \
                     patch.object(command_runner, "choose_starts", wraps=command_runner.choose_starts) as choose:
                    self.assertEqual(command_runner.run_orf_prediction(args), 0)
                self.assertEqual(translate.call_args.kwargs["min_orf_len"], expected[1])
                self.assertEqual(choose.call_args.args[1], expected[2])
                data = json.loads((d/"result"/"orf_db_manifest.json").read_text())
                self.assertEqual(tuple(data[k] for k in ("max_missed_cleavages", "min_pep_len", "max_pep_len")), expected)
                self.assertEqual(data["min_overhang"], 2)
                self.assertIn("nuclear_tis", data)
                self.assertFalse({"min_orf_len", "flank_aa_len", "tis_scorer"} & data.keys())

    def test_integrated_options_forwarded(self):
        args = build_parser().parse_args(["orf", "-cs", "x.fa", "-cp", "cp.fa", "--max-missed-cleavages", "3",
                                          "--min-pep-len", "9", "--max-pep-len", "40"])
        with patch.object(integrated_pipeline, "run_orf_prediction", return_value=0) as run:
            integrated_pipeline._run_orf_stage(args, "example")
        values = vars(run.call_args.args[0])
        self.assertEqual([values[k] for k in ("max_missed_cleavages", "min_pep_len", "max_pep_len")], [3, 9, 40])
        self.assertFalse({"min_orf_len", "flank_aa_len", "min_overhang", "tis_scorer"} & values.keys())


class EvalWindows(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.manifest = self.root / "orf_db_manifest.json"
        self.manifest.write_text(json.dumps(dict(window_method="peptide_envelope", max_missed_cleavages=2,
                                                 min_pep_len=7, max_pep_len=35, min_overhang=2)))

    def evaluate(self, peptide, before="QQK", after="GG", left=1, right_trim=1, mods="", workflow=None):
        full = before + peptide + after
        right = len(full) - right_trim
        bp = len(before) + len(peptide)//2
        src = f"tr_circ_01-ORF1_ATG(1,{3*len(full)+3}):g:{bp}.3"
        out = f"tr_circ_01-ORF3({left*3+1},{right*3}):g:{bp-left}.3"
        mp = self.root / "circRNA_ORF_mapping.tsv"
        mp.write_text("Output_ORF\tSource_ORF\tSource_AA_Seq\tWindow_Start_1based\tWindow_End_1based\n"
                      f"{out}\t{src}\t{full}\t{left+1}\t{right}\n")
        mapping, sources, _ = load_mapping_context(str(mp))
        folder = self.root / "input"
        folder.mkdir(exist_ok=True)
        (folder/"summary.tsv").write_text("MS_ID\tpeptide\tcORF_ID\tModifications\n"
                                          f"sample\t{peptide}\t{out}\t{mods}\n")
        wf = folder / "fragpipe.workflow"
        if workflow is not None:
            wf.write_text(workflow)
        modifications, workflows = {}, {}
        hits = process_ms_directory(str(folder), str(self.root/"out"), "none", modifications, workflows)
        self.assertEqual(workflows, {"sample": str(wf)} if workflow is not None else {})
        self.assertIn(out, hits)
        accepted, _, failed, _ = filter_and_map_peptides_to_source_orfs(
            hits, mapping, sources, {src: f"{bp}.3"}, {out: full[left:right]}, modifications, workflows
        )
        if src in accepted:
            self.assertFalse(failed)
            return "accepted"
        self.assertEqual(len(failed), 1)
        return next(value for value in failed[0] if value in ("invalid_cleavage_boundary", "truncated_nterm_acetylation"))

    def test_interior_no_workflow(self):
        cases = [
            ("AAKAAKAAKAAK", "QQK"),
            ("A"*37 + "R", "QQK"),
            ("ACDEFGHK", "QQA"),
            ("ACDFGHIE", "QQE"),
        ]
        with patch("mstocirc2.Eval.evidence_scorer.check_cleavage_boundary", side_effect=AssertionError):
            for peptide, before in cases:
                with self.subTest(peptide=peptide):
                    self.assertEqual(self.evaluate(peptide, before=before), "accepted")

    def test_interior_with_workflow(self):
        self.manifest.unlink()
        wf = "msfragger.search_enzyme_name_1=trypsin\nmsfragger.allowed_missed_cleavage_1=0\n"
        self.assertEqual(self.evaluate("AKAKAKAK", workflow=wf), "accepted")

    def test_left_acetylation(self):
        self.assertEqual(self.evaluate("ACDEFGHK", left=3, mods="42.0106"), "truncated_nterm_acetylation")
        self.assertEqual(self.evaluate("ACDEFGHK", before="QQM", left=2, mods="42.0106"),
                         "truncated_nterm_acetylation")

    def test_left_boundary(self):
        self.assertEqual(self.evaluate("ACDEFGHK", before="QQA", left=3), "invalid_cleavage_boundary")
        self.assertEqual(self.evaluate("ACDEFGHK", before="QQK", left=3), "accepted")

    def test_artificial_m_clip(self):
        self.assertEqual(self.evaluate("ACDEFGHK", before="QQM", left=2), "invalid_cleavage_boundary")
        wf = "msfragger.search_enzyme_name_1=trypsin\nmsfragger.num_enzyme_termini=1\n"
        self.assertEqual(self.evaluate("ACDEFGHK", before="QQM", left=2, workflow=wf),
                         "invalid_cleavage_boundary")

    def test_real_m_clip(self):
        self.assertEqual(self.evaluate("ACDEFGHK", before="M", left=0, mods="42.0106"), "accepted")

    def test_valid_cut_after_internal_m(self):
        wf = "msfragger.search_enzyme_cut_1=M\nmsfragger.search_enzyme_sense_1=C\n"
        self.assertEqual(self.evaluate("ACDEFGHM", before="QQM", left=2, workflow=wf), "accepted")

    def test_right_boundary(self):
        self.assertEqual(self.evaluate("ACDEFGHA", right_trim=2), "invalid_cleavage_boundary")
        self.assertEqual(self.evaluate("AAKAAKAAKAAK", right_trim=2), "accepted")

    def test_proline_and_discovered_workflow(self):
        self.assertEqual(self.evaluate("ACDEFGHK", after="PA", right_trim=2), "accepted")
        wf = "msfragger.search_enzyme_cut_1=KR\nmsfragger.search_enzyme_nocut_1=P\n"
        self.assertEqual(self.evaluate("ACDEFGHK", after="PA", right_trim=2, workflow=wf),
                         "invalid_cleavage_boundary")

    def test_bsj_and_overhang(self):
        for bp, reason in [([1.3], "non_bsj"), ([5.3], "min_ov_lt_2")]:
            result = evaluate_peptide_on_orf("ACDEFGHK", "AAAAACDEFGHKGG", bp, (1, 13), [], get_enzyme_rule("trypsin"),
                                             min_overhang=1)
            self.assertEqual(result[1], reason)


class ProteinPrefixes(unittest.TestCase):
    def test_excluded(self):
        for name in ("contam_P001", "CONTAM_sp|P001", "rev_CIRC_1", "sp|P12345|TEST_ARATH",
                     "tr|Q99999|TEST_ARATH", "SP|X", "TR|X", "REV_CIRC"):
            self.assertTrue(is_excluded_protein(name), name)

    def test_retained(self):
        for name in ("tr_circ_001", "traes_circ_002", "sp_circ_003", "rev1_circ_004", "CIRC_001", "contamination"):
            self.assertFalse(is_excluded_protein(name), name)


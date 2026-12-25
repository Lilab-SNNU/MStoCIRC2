import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from mstocirc2.cli import build_parser
from mstocirc2.ORF.tis_selection import choose_starts, kozak_score, mutate_start
from mstocirc2.ORF.tis_selection import sd_score
from mstocirc2.ORF.enzyme_rules import digest, eligible_intervals, check_cleavage_boundary
from mstocirc2.ORF.origin import detect_genome_origin, read_ci
from mstocirc2.ORF.circular_translator import translate_circ_orfs
from mstocirc2.ORF.bsj_truncator import group_candidates, postprocess_orf_records, upstream_paths
from mstocirc2.Eval.evidence_scorer import evaluate_peptide_on_orf
from mstocirc2.Eval.paper_pipeline import filter_and_map_peptides_to_source_orfs

SCORE = "mstocirc2.ORF.tis_selection.score_sites"
WRAP = "TACGACCCGGTGCCTCGCACATGAGTAGTGTCACTGAAACGGCGTACCAGTCTGA"


def tied(s="GTGCCCCCTTGCCC", origin="nuclear", anchor=False):
    group = {}
    for pos in (0, 8):
        entry = dict(circle=s, start=1+pos, codon=s[pos:pos+3], origin=origin, anchor=anchor,
                     aa_no_stop="M" + "V"*15, context=str(pos), junction_context=s)
        group[pos+1] = dict(entry=entry, aa_idx=8, bp_type=3)
    return {("x",3):group}


def select(groups, **kw):
    return choose_starts(groups, 35, **kw)["x",3]


def translated(seq):
    with TemporaryDirectory() as d:
        f = Path(d)/"circle.fa"
        f.write_text(">x:none\n"+seq+"\n")
        records = translate_circ_orfs(str(f), 7, ["ATG", "GTG"])
    groups = group_candidates(records,35,["ATG","GTG"])
    with patch(SCORE, side_effect=lambda sites: dict.fromkeys(sites, 0.0)):
        selected = choose_starts(groups, 35)
    return groups,selected,postprocess_orf_records(records,selection=(groups,selected))


class Scoring(unittest.TestCase):
    def test_cli(self):
        commands = build_parser()._subparsers._group_actions[0].choices
        for name in ("orf", "quant", "nonquant"):
            options = commands[name]._option_string_actions
            for flag in ("-ml", "--min-orf-len", "-fl", "--flank-aa-len", "--min-overhang", "--tis-scorer"):
                self.assertNotIn(flag, options)
            for flag, default in (("--max-missed-cleavages", 2), ("--min-pep-len", 7), ("--max-pep-len", 35)):
                self.assertEqual(options[flag].default, default)

    def test_mutations_are_independent(self):
        g = tied()
        def mock(sites):
            self.assertEqual(sites,{("ATGCCCCCTTGCCC",0),("GTGCCCCCATGCCC",8)})
            return {site:0.3 if site[1] else 0.1 for site in sites}
        with patch(SCORE,side_effect=mock):
            w = select(g)
        self.assertEqual((w["model"],w["entry"]["start"],w["entry"]["codon"]),("TranslationAI_mutATG",9,"TTG"))
        self.assertEqual(w["entry"]["circle"],"GTGCCCCCTTGCCC")

    def test_mutate_across_bsj(self):
        self.assertEqual(mutate_start("TGCCCG",5),"TGCCCA")
        self.assertEqual(mutate_start("GCCCGT",4),"GCCCAT")

    def test_native_atg_and_parent(self):
        seq="ATGCCCCCATGCCC"
        for anchor in (False,True):
            with patch(SCORE,side_effect=lambda sites:dict.fromkeys(sites,0.25)) as score:
                w=select(tied(seq,anchor=anchor))
            self.assertEqual(score.call_args.args[0],{(seq,0),(seq,8)})
            self.assertEqual((w["model"],w["tier"]),("TranslationAI",1 if anchor else 2))

    def test_no_inference_for_single_top(self):
        with patch(SCORE,side_effect=AssertionError):
            w=select(tied("ATGCCCCCTTGCCC"))
        self.assertEqual((w["model"],w["entry"]["start"]),("not_required",1))

    def test_pwm(self):
        for kingdom,seq,pos in [("plant","AACAATGGC",4),("animal","GCCACCATGG",6)]:
            self.assertEqual(kozak_score(seq,pos,kingdom),1)
            self.assertEqual(kozak_score(seq[pos:]+seq[:pos],0,kingdom),1)
            self.assertEqual(kozak_score("NNN",1,kingdom),0)
        self.assertNotEqual(kozak_score("AACAATGGC",4,"plant"),kozak_score("AACAATGGC",4,"animal"))

    def test_plant_purines(self):
        scores = [kozak_score("A" + base + "CAATGGC", 4, "plant") for base in "AGTC"]
        self.assertEqual(scores, [1.0, 0.9, 0.7, 0.7])

    def test_animal_purines(self):
        scores = [kozak_score("GCC" + base + "CCATGG", 6, "animal") for base in "AGTC"]
        self.assertEqual(scores, [1.0, 0.95, 0.7, 0.7])

    def test_start_triplet_is_unscored(self):
        for kingdom in ("plant", "animal"):
            for flank in ("CCAACA", "GCCGCC", "NNNNNN"):
                scores = {kozak_score(flank + codon + "GCA", 6, kingdom) for codon in ("ATG", "CTG", "GTG", "TTG")}
                self.assertEqual(len(scores), 1)
        self.assertEqual(kozak_score("NNCCCCGTGGCA", 6), 0.6)

    def test_low_group(self):
        for kingdom in ("plant","animal"):
            g=tied()
            with patch(SCORE,side_effect=lambda sites:dict.fromkeys(sites,1e-7)):
                select(g,kingdom=kingdom)
            for ev in g["x",3].values():
                e=ev["entry"]
                self.assertEqual(ev["model"],"Kozak_fallback")
                self.assertEqual(ev["raw_score"],1e-7)
                self.assertEqual(ev["score"],kozak_score(e["circle"],e["start"]-1,kingdom))

    def test_threshold_inclusive(self):
        with patch(SCORE,side_effect=lambda sites:{s:1e-4 if s[1] else 1e-8 for s in sites}):
            self.assertEqual(select(tied())["model"],"TranslationAI_mutATG")
        with patch(SCORE,side_effect=lambda sites:dict.fromkeys(sites,1e-12)):
            self.assertEqual(select(tied("ATGCCCCCATGCCC"))["model"],"TranslationAI")

    def test_missing_torch(self):
        with patch.dict(sys.modules,{"torch":None}):
            for kingdom in ("animal","plant"):
                with self.assertLogs("mstocirc2.ORF.tis_selection", level="WARNING") as logs:
                    self.assertEqual(select(tied(), kingdom=kingdom)["model"], "Kozak_fallback")
                self.assertIn("TranslationAI unavailable", logs.output[0])

    def test_missing_weights(self):
        with patch(SCORE, side_effect=FileNotFoundError("Missing model weights")):
            with self.assertLogs("mstocirc2.ORF.tis_selection", level="WARNING"):
                winner = select(tied("ATGCCCCCATGCCC"))
        self.assertEqual(winner["model"], "Kozak_fallback")
        self.assertIsNone(winner["raw_score"])

    def test_organelles(self):
        with patch(SCORE,side_effect=AssertionError):
            for org in ("chloroplast","mitochondrion"):
                w=select(tied(origin=org))
                self.assertEqual(w["model"],"Shine-Dalgarno")
                self.assertEqual(w["score"],sd_score(w["entry"]["circle"],w["entry"]["start"]-1))


class Boundaries(unittest.TestCase):
    def test_no_synthetic_terminus(self):
        s="MAAAAAAA"
        self.assertTrue(eligible_intervals(s,[(4,3)],"trypsin"))
        self.assertFalse(eligible_intervals(s,[(4,3)],"trypsin",true_end=False))
        self.assertEqual(list(digest(s,"trypsin",true_end=False)),[])
        self.assertFalse(check_cleavage_boundary(s,0,len(s),"trypsin",true_end=False))
        self.assertTrue(check_cleavage_boundary(s,0,len(s),"trypsin"))
        self.assertFalse(check_cleavage_boundary(s+"K",0,len(s)+1,"trypsin",true_end=False))

    def test_internal_cut(self):
        s="MAAAAAAKAAAAAAARAAAAAAA"
        pairs=eligible_intervals(s,[(11,3)],"trypsin",true_start=False,true_end=False)
        self.assertEqual(pairs,{(8,16)})
        self.assertTrue(check_cleavage_boundary(s,8,16,"trypsin",true_end=False))

    def test_eval_terminal(self):
        s="MAAAAAAA"
        for rule in ({"cut":"KR","sense":"C"},{"cut":"KR","sense":"C","constraints":dict(min_pep_len=7,max_pep_len=35,max_missed_cleavages=2)}):
            args=(s,s,[4.3],(0,len(s)),[],rule)
            self.assertTrue(evaluate_peptide_on_orf(*args)[0])
            self.assertEqual(evaluate_peptide_on_orf(*args,true_end=False)[1],"invalid_cleavage_boundary")

    def test_eval_source_specific(self):
        s="MAAAAAAA"
        out="x-ORF3(1,24):g:4.3"
        a="x-ORF1_ATG_RCT(1,24):g:4.3"
        b="y-ORF1_ATG(1,27):g:4.3"
        hit,_,failed,_=filter_and_map_peptides_to_source_orfs(
            {out:"s###MAAAAAAA###1"},{out:[a,b]},{a:s,b:s},{a:"4.3",b:"4.3"},{out:s},{},{})
        self.assertEqual(set(hit),{b})
        self.assertTrue(any("invalid_cleavage_boundary" in row for row in failed))

    def test_rct_translation(self):
        _,_,rows=translated("ATG"+"GCC"*5+"AAA"+"GAC"*7+"AAA"+"GCC"*7)
        self.assertTrue(rows)
        for r in rows:
            self.assertIn("_RCT(",r["source_header"])
            self.assertIn(r["sequence"][-1],"KR")
            self.assertLess(r["right"],len(r["source_sequence"]))
        self.assertFalse(translated("ATG"+"GCC"*12)[2])

    def test_suppressed_start(self):
        _,_,rows=translated("GCC"*6+"TAA"+"GTG"+"GCC"*8+"ATG"+"GCC"*2)
        self.assertTrue(rows)
        self.assertFalse(any(r["role"]=="auxiliary" for r in rows))

    def test_readthrough(self):
        g,w,rows=translated(WRAP)
        aux=next(r for r in rows if r["role"]=="auxiliary" and r["phase"]==2)
        best=w["x",2]
        self.assertEqual(best["entry"]["start"],21)
        self.assertEqual(g["x",2][28]["entry"]["codon"],"GTG")
        self.assertGreater(aux["left"],1)
        self.assertTrue(aux["new_peptides"])
        self.assertTrue(any(r["phase"]==2 and r["role"]=="primary" and r["left"]==1 for r in rows))
        ev=g["x",2][28]
        ev["entry"]["aa_no_stop"]="M*"+ev["entry"]["aa_no_stop"][2:]
        self.assertFalse(upstream_paths(ev,best,[dict(left=1,bp="12.2")]))

    def test_internal_primary_disables_aux(self):
        g,w,_=translated(WRAP)
        with patch("mstocirc2.ORF.bsj_truncator.make_records",return_value=[dict(left=2,covered={"PEPTIDE"})]), \
             patch("mstocirc2.ORF.bsj_truncator.upstream_paths",side_effect=AssertionError):
            rows=postprocess_orf_records([],selection=(g,w))
        self.assertEqual(len(rows),len(w))

    def test_lower_tier_readthrough(self):
        _,_,rows=translated("GCC"*6+"TAA"+"GTG"+"GCC"*2+"AAA"*4+"GCC"*3+"ATG"+"GCC"*2)
        aux=next(r for r in rows if r["role"]=="auxiliary" and r["phase"]==3)
        self.assertEqual(aux["codon"],"GTG")
        self.assertGreater(aux["left"],1)
        self.assertTrue(aux["new_peptides"])

    def test_rct_last_phase_has_downstream_context(self):
        g,_,_=translated("ATG"+"GCC"*10+"C")
        e=g["x",3][1]["entry"]
        self.assertIn("_RCT(",e["raw_header"])
        self.assertGreaterEqual(len(e["aa_no_stop"])-len(e["circle"]),35)
        self.assertEqual(e["ranking_len"],len(e["circle"]))

    def test_organelle_ties_ignore_extension(self):
        with TemporaryDirectory() as tmp:
            f=Path(tmp)/"circle.fa"
            f.write_text(">x origin=ChrC\nATG"+"GCC"*8+"ATG"+"GCC"*4+"\n")
            starts=[]
            for length in (7,35,80):
                records=translate_circ_orfs(str(f),7,["ATG"],max_pep_len=length)
                groups=group_candidates(records,35,["ATG"])
                starts.append(select(groups)["entry"]["start"])
            self.assertEqual(len(set(starts)),1)


class Origins(unittest.TestCase):
    def test_free_text(self):
        for name in ["circ_MT_001","AT1G01010_PT_2","hsa_circ_PT_005","x pt mt","x chr=MT_001","x origin=PT_2"]:
            self.assertEqual(detect_genome_origin(name),"nuclear")
        for name in ["ChrC","ChrPt","chloroplast","plastid"]:
            self.assertEqual(detect_genome_origin("x_"+name+"_2"),"chloroplast")
        for name in ["ChrM","ChrMt","ChrMit","mitochondrion","mitochondrial"]:
            self.assertEqual(detect_genome_origin("x "+name),"mitochondrion")

    def test_structured(self):
        for key in ["origin","chr","chrom","chromosome","locus"]:
            for value,expected in [("C","chloroplast"),("M","mitochondrion"),("Pt","chloroplast"),("Mt","mitochondrion")]:
                suffix=":1-90(+)" if key=="locus" else ""
                self.assertEqual(detect_genome_origin(f"x {key}={value}{suffix}"),expected)
                self.assertEqual(detect_genome_origin("",{key:value+suffix}),expected)
        self.assertEqual(detect_genome_origin("x ChrM",{"origin":"Nuclear"}),"nuclear")

    def test_ci(self):
        with TemporaryDirectory() as d:
            p=Path(d)/"ci.tsv"
            for key in ["chr","chrom","chromosome"]:
                p.write_text(f"id\t{key}\tstart\tend\nx\tPt\t1\t10\ny\tMt\t1\t20\n")
                data=read_ci(p)
                self.assertEqual(detect_genome_origin("",data["x"]),"chloroplast")
                self.assertEqual(detect_genome_origin("",data["y"]),"mitochondrion")


if __name__ == "__main__":
    unittest.main()


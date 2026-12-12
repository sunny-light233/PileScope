"""Behavioral checks for mechanisms adapted from the local r1.10 source."""
import tempfile
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from pilescope.calling import decide, metrics, score, vcf
from pilescope.cascade import cascade, route
from pilescope.examples import Criteria, labels, load, make, encode
from pilescope.formats import project
from pilescope.overlap import compatible, blocks
from pilescope.regions import ConfidentRegions


def row(pos, ref="A", chrom="sim"):
    return dict(pos=pos, chrom=chrom, ref=ref, alt="C" if len(ref)==1 else ref[0],
                kind="SNP" if len(ref)==1 else "DEL", ad=[4,6], dp=10)


class Encoding(TestCase):
    def test_type_specific_cutoffs(self):
        c = Criteria(snp_count=3, indel_fraction=.2)
        self.assertTrue(c.accepts(True, 3, 30))
        self.assertFalse(c.accepts(True, 2, 10))
        self.assertTrue(c.accepts(False, 2, 10))
        self.assertFalse(c.accepts(False, 3, 30))
        for args in ({"snp_count":0}, {"indel_fraction":1.01}, {"snp_fraction":-1}):
            with self.assertRaises(ValueError):
                Criteria(**args)

    def test_query_runs_and_compressed_gap(self):
        read = project("AACCGG",1,"2M3I4M","AAATTCCTG","I"*9)
        self.assertEqual(read.homopolymer,{1,2})
        self.assertEqual(read.identity,100*5//7)
        r = project("ACGT",1,"1S4M","AAAGT","IIIII")
        self.assertEqual(r.homopolymer,{1,2})

    def test_channels_and_both_alleles(self):
        ref = "ACGT"
        a = project(ref,1,"4M","AAAT","????",True,30)
        b = project(ref,1,"4M",ref,"IIII",False,60)
        m,x,s = encode("sim",ref,2,("C","A"),[a,a,b])
        self.assertEqual(x.shape,(48,21,11))
        self.assertEqual(x[0,10,8:].tolist(),[1,50,1])
        self.assertEqual(m["ref_bq"],40)
        self.assertEqual(s[6:10],[1,1,0,1])
        self.assertEqual(s[10],1/3)

    def test_bed_reference_span(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root)/"regions.bed"
            p.write_text("sim\t3\t5\nsim\t1\t3\nsim\t7\t8\n")
            refs={"sim":"A"*8}
            r=ConfidentRegions(p,refs)
            self.assertTrue(r.contains("sim",2,"AAAA","A"))
            self.assertFalse(r.contains("sim",1,"A","C"))
            self.assertFalse(r.contains("sim",5,"AA","A"))
            self.assertTrue(r.contains("sim",8,"A","ATG"))
            self.assertFalse(r.contains("other",2,"A","C"))
            p.write_text("sim\t0\t9\n")
            with self.assertRaises(ValueError):
                ConfidentRegions(p,refs)

    def test_bed_unlabeled_and_unseen_truth(self):
        with tempfile.TemporaryDirectory() as root:
            p=Path(root)
            (p/"ref").write_text(">sim\nAAAAA\n")
            (p/"sam").write_text("r\t0\tsim\t1\t50\t5M\t*\t0\t0\tCAACA\tIIIII\n"*2)
            (p/"bed").write_text("sim\t0\t3\n")
            (p/"truth").write_text("sim\t3\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n"
                                   "sim\t4\t.\tA\tC\t.\tPASS\t.\tGT\t1/1\n")
            make(p/"ref",p/"sam",p/"archive",p/"truth",confident_bed=p/"bed")
            data,_,_=load(p/"archive")
            self.assertEqual(labels(data).tolist(),[0,-1])
            probs=np.array([[.98,.01,.01],[.01,.01,.98]])
            calls=decide(data["rows"],probs,5)
            summary=score(data,calls,None,probs)
            self.assertEqual(summary["excluded"],1)
            self.assertEqual(summary["model"]["fn"],1)
            self.assertEqual(summary["model"]["fp"],0)
            self.assertEqual(summary["truth_count"],1)
            self.assertEqual(calls[1]["status"],"PASS")
            self.assertEqual(calls[1]["result"],"Excluded")
            self.assertNotIn("truth",calls[1])


class Routing(TestCase):
    def test_gq_is_not_qual(self):
        probs=np.array([[.98,.01,.01],[.01,.98,.01],[.001,.51,.489]])
        fast,_=route([dict(row(2),ad=[8,2]),row(3,"AA"),row(4)],probs,15,20)
        self.assertEqual(fast.tolist(),[True,False,False])
        with self.assertRaises(ValueError):
            route([],np.empty((0,3)),100,20)

    @patch("pilescope.cascade.predict")
    def test_only_uncertain_images_and_correct_order(self, mock):
        small=np.array([[.99,.01,0],[.2,.4,.4],[0,0,1]])
        mock.side_effect=[(small,{"mode":"stats"}),(np.array([[.1,.8,.1]]),{"mode":"fusion"})]
        rows=[row(i) for i in (1,2,3)]
        rows[0]["ad"]=[9,1]
        rows[2]["ad"]=[1,9]
        x=np.arange(3)[:,None]
        y,_,_=cascade(rows,x,x,"main","small","cpu",15,20)
        self.assertEqual(mock.call_args.args[1].tolist(),[[1]])
        self.assertEqual(y.argmax(1).tolist(),[0,1,2])
        self.assertEqual([r["source"] for r in rows],["stats","fusion","stats"])
        self.assertEqual(route([],np.empty((0,3)),15,20)[0].size,0)


class Overlaps(TestCase):
    def test_touching_spans_and_chromosomes(self):
        rows=[row(1,"AAA"),row(3,"AA"),row(5),row(1,chrom="z")]
        self.assertEqual([len(b) for b in blocks(rows)],[2,1,1])
        self.assertTrue(compatible(rows[:2],[1,1]))
        self.assertFalse(compatible(rows[:2],[2,1]))

    def test_joint_correction_and_vcf(self):
        rows=[row(2,"AAA"),row(3)]
        probs=np.array([[.01,.90,.09],[.02,.48,.50]])
        calls=decide(rows,probs,5)
        self.assertEqual([c["gt"] for c in calls],[1,1])
        self.assertEqual(calls[1]["raw_gt"],2)
        self.assertTrue(all(c["status"]=="PASS" for c in calls))
        self.assertAlmostEqual(sum(calls[0]["prob"]),1)
        self.assertIn("RESOLVE=joint",vcf({"sim":10},calls,5))
        self.assertEqual(metrics(calls,{})["fp"],2)

    def test_ambiguous_or_long_block(self):
        for n in (2,8):
            rows=[row(i,"AA") for i in range(1,n+1)]
            calls=decide(rows, np.tile([0.,0.,1.],(n,1)),5)
            accepted=[r for r in calls if r["status"]=="PASS"]
            self.assertEqual(len(accepted),n//2)
            self.assertTrue(compatible(accepted,[r["gt"] for r in accepted]))
            self.assertTrue(any(c["status"]=="Overlap" for c in calls))

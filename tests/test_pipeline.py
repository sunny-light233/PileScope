"""Run with python -m unittest discover -s tests -v."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import torch

from pilescope.calling import call, decide, metrics, phred, vcf
from pilescope.examples import make, load, labels, scan
from pilescope.formats import fasta, project, truth_vcf
from pilescope.model import PileNet, predict, train
from pilescope.simulate import simulate


class AlignmentTests(unittest.TestCase):
    def test_soft_clip_insertion_and_mismatch(self):
        r = project("ACGTACGT", 2, "1S2M2I3M1H", "NCGAATAT", "IIIIIIII", True)
        self.assertEqual(r.events, {3:("G","GAA"),6:("C","T")})
        self.assertEqual(r.cells[3], ("G",40,2))
        self.assertTrue(r.reverse)

    def test_deletion_skip_and_padding(self):
        r = project("ACGTACGTA",1,"2=2D1M2N1P2M","ACATA","IIIII")
        self.assertEqual(r.events, {2:("CGT","C")})
        self.assertEqual(list(r.cells),[1,2,5,8,9])
        self.assertEqual(r.cells[2][-1],-2)

    def test_bad_cigar(self):
        for cigar in ["0M", "3M1Z", "4M", "1M10D2M"]:
            with self.subTest(cigar=cigar), self.assertRaises(ValueError):
                project("ACG",1,cigar,"ACG","III")

    def test_edges_filters_and_sort_order(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"tiny.sam"
            def sam(pos, flag=0, mq=60):
                return f"r\t{flag}\tx\t{pos}\t{mq}\t3M\t*\t0\t0\tTAT\tIII\n"
            p.write_text(sam(1)*2+sam(1,1024)+sam(1,256)+sam(1,2048)+sam(1,0,9))
            rows = list(scan({"x":"AAAA"},p))
            self.assertEqual([r[0]["pos"] for r in rows],[1,3])
            self.assertEqual(rows[0][0]["dp"],2)
            self.assertFalse(rows[0][1][:,:10].any())
            p.write_text(sam(2)+sam(1))
            with self.assertRaisesRegex(ValueError,"排序"):
                list(scan({"x":"AAAA"},p))

    def test_fasta_duplicate(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"tiny.fa"
            p.write_text(">c\nACG\n>c\nGGG\n")
            with self.assertRaises(ValueError):
                fasta(p)

    def test_wrong_reference_in_truth(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"truth.vcf"
            p.write_text("x\t1\t.\tT\tA\t.\tPASS\t.\tGT\t1/1\n")
            with self.assertRaises(ValueError):
                truth_vcf(p,{"x":"ACA"})


class Decisions(unittest.TestCase):
    def test_conflict_lowqual_and_reference(self):
        rows = [dict(chrom="x",pos=p,ref="A",alt=a,dp=9,ad=[5,4])
                for p,a in [(2,"C"),(2,"T"),(3,"G"),(4,"C")]]
        probs = np.array([[.08,.9,.02],[.001,.01,.989],[.39,.6,.01],[.99,.005,.005]])
        calls = decide(rows,probs,5)
        self.assertEqual([c["status"] for c in calls],["Conflict","PASS","LowQual","Ref"])
        lines = [l for l in vcf({"x":9},calls,5).splitlines() if not l.startswith("#")]
        self.assertEqual(len(lines),3)
        self.assertTrue(all(len(l.split("\t"))==10 for l in lines))

    def test_end_to_end_counts_include_absent_candidate(self):
        calls = [dict(chrom="x",pos=1,ref="A",alt="C",gt=1,status="PASS")]
        m = metrics(calls,{("x",1,"A","C"):2,("x",2,"C","T"):1})
        self.assertEqual(m["fn"],1)
        self.assertEqual(m["recall"],.5)
        self.assertEqual(m["concordance"],0)
        self.assertEqual(m["genotype_f1"],0)
        self.assertEqual(m["matrix"][1][0],1)
        self.assertIsNone(metrics([], {})["precision"])

    def test_phred(self):
        self.assertEqual(phred(0),90)
        self.assertEqual(phred(.01),20)
        self.assertEqual(phred(1),0)

    def test_row_order_invariance(self):
        torch.set_num_threads(2)
        net = PileNet().eval()
        x = torch.randint(0,4,(2,48,21,11))
        x[:,:20,:,-1]=1
        x[:,20:]=0
        from pilescope.examples import FEATURES
        s = torch.randn(2,len(FEATURES))
        with torch.no_grad():
            torch.testing.assert_close(net(x,s),net(x[:,torch.randperm(48)],s))


class Pipeline(unittest.TestCase):
    def test_train_infer_replay_and_empty(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for seed in (31,32):
                simulate(root,100,seed)
                make(root/"reference.fa",root/"reads.sam",root/f"{seed}.npz",root/"truth.vcf")
            data,x,s=load(root/"32.npz")
            self.assertEqual(set(labels(data)),{0,1,2})
            make(root/"reference.fa",root/"reads.sam",root/"blind.npz")
            blind,xx,ss=load(root/"blind.npz")
            self.assertIsNone(blind["truth"])
            np.testing.assert_array_equal(xx,x)
            np.testing.assert_array_equal(ss,s)
            model=root/"model.pt"
            train(root/"31.npz",root/"32.npz",model,epochs=1)
            p,_=predict(model,x,s)
            np.testing.assert_allclose(p.sum(1),1,atol=1e-6)
            call(root/"blind.npz",model,root/"blind")
            call(root/"32.npz",model,root/"known")
            self.assertEqual((root/"blind/calls.vcf").read_bytes(),(root/"known/calls.vcf").read_bytes())
            self.assertNotIn("model",json.loads((root/"blind/metrics.json").read_text()))
            (root/"reads.sam").write_text("")
            make(root/"reference.fa",root/"reads.sam",root/"empty.npz",root/"truth.vcf")
            m=call(root/"empty.npz",model,root/"empty")
            self.assertEqual(m["model"]["fn"],m["truth_count"])
            self.assertTrue((root/"empty/report.html").is_file())


if __name__=="__main__":
    unittest.main()

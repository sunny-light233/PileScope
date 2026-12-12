"""Long event boundaries, context correctness and calibration behavior."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from pilescope.examples import Criteria, FEATURES, encode, scan
from pilescope.formats import project
from pilescope.calibration import fit, review_reason
from pilescope.cascade import route, cascade
from pilescope.context import entropy, repeat_span
from pilescope.model import train
from pilescope.policy import digest, policy_for


def example(size,deletion):
    seq="A"*10+("C"*size if not deletion else "")+"G"*10
    cigar=f"10M{size}{'D' if deletion else 'I'}10M"
    ref="A"*10+("C"*size if deletion else "")+"G"*10
    return ref,seq,cigar


class LongEvents(unittest.TestCase):
    def test_both_directions_and_cigar_lengths(self):
        for k in [1,5,6,10,21,50,51]:
            for deletion in (False,True):
                ref,seq,cigar=example(k,deletion)
                r=project(ref,1,cigar,seq,"I"*len(seq))
                allele=r.events[10]
                result=encode("x",ref,10,allele,[r,r])
                if k==51:
                    self.assertIsNone(result)
                    continue
                m,x,s=result
                self.assertEqual(m["length"],k)
                self.assertEqual(x[0,10,3 if deletion else 2],k)
                self.assertEqual(m["bridge"],1)
                self.assertEqual(len(s),len(FEATURES))
                self.assertAlmostEqual(s[5],(-1 if deletion else 1)*k/50)
                self.assertTrue(np.isfinite(s).all())
                if k>5:
                    self.assertIsNone(encode("x",ref,10,allele,[r,r],Criteria(max_indel=5)))

    def test_nonspanning_support(self):
        ref,seq,_=example(50,True)
        r=project(ref,1,"10M50D2M",seq[:12],"I"*12)
        m,_,_=encode("x",ref,10,r.events[10],[r,r])
        self.assertEqual(m["bridge"],0)

    def test_indel_limit_through_scanner(self):
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"test.sam"
            for deletion in (False,True):
                ref,seq,cigar=example(50,deletion)
                path.write_text(f"r\t0\tx\t1\t60\t{cigar}\t*\t0\t0\t{seq}\t{'I'*len(seq)}\n"*2)
                self.assertEqual(len(list(scan({"x":ref},path))),1)
                self.assertFalse(list(scan({"x":ref},path,Criteria(max_indel=49))))
        for k in (0,51):
            with self.assertRaises(ValueError):
                Criteria(max_indel=k)

    def test_complexity_features(self):
        self.assertEqual(repeat_span("G"+"AT"*6+"C",5),12)
        self.assertEqual(entropy("NNN"),0)
        self.assertAlmostEqual(entropy("ACGT"),1.)
        self.assertAlmostEqual(entropy("AAAA"),0.)
        ref = "A"*25
        r=project(ref,1,"1S25M","G"+"A"*9+"CAG"+"A"*13,"I"*26)
        m,_,s=encode("x",ref,10,r.events[10],[r,r])
        self.assertEqual((m["nearby"],m["clipped"]),(1.,1.))
        self.assertEqual(s[FEATURES.index("alt_clean_flanks")],0)


class Confidence(unittest.TestCase):
    def test_high_gq_must_not_override_conflicts(self):
        rows=[dict(kind="SNP",dp=10,ad=[4,6]),dict(kind="SNP",dp=10,ad=[4,6]),
              dict(kind="DEL",length=10),dict(kind="INS",repeat=12),
              dict(kind="SNP",nearby=.5),dict(kind="SNP",bridge=.2)]
        pred=np.eye(3)[[0,2,1,0,2,1]]
        ok,quality=route(rows,pred,10,10)
        self.assertFalse(ok.any())
        self.assertTrue(np.allclose(quality,90.))
        self.assertEqual([review_reason(r,g) for r,g in zip(rows,pred.argmax(1))],
                         ["discordant","discordant","long_indel","repeat","competing","weak_flanks"])

    def test_temperature_and_independent_cutoffs(self):
        data=[({"kind":"SNP"},[6,0,0],0)]*200+[({"kind":"INS"},[0,6,0],1)]*20
        info=fit(data,"stats")
        self.assertLessEqual(info["nll_after"],info["nll_before"])
        self.assertFalse(info["snp"]["fallback"])
        self.assertTrue(info["indel"]["fallback"])
        with self.assertRaisesRegex(ValueError,"校准集"):
            train("a","b","out",calibrate=["a"])

    @patch("pilescope.cascade.predict")
    def test_too_few_examples_go_to_fusion(self, predict):
        rows=[{"kind":"SNP"},{"kind":"INS"}]
        x=np.array([[1],[2]])
        cal=dict(snp=dict(gq=12,fallback=False),indel=dict(gq=15,fallback=True))
        predict.side_effect=[(np.array([[0.,1.,0.],[0.,1.,0.]]),dict(mode="stats",calibration=cal)),
                             (np.array([[0.,0.,1.]]),dict(mode="fusion"))]
        p,info,_=cascade(rows,x,x,"main","small","cpu")
        self.assertEqual(info["disabled"],["indel"])
        self.assertEqual(p.argmax(1).tolist(),[1,2])
        self.assertEqual(rows[1]["route_reason"],"uncalibrated")

    def test_policy_is_bound_to_both_models(self):
        with TemporaryDirectory() as tmp:
            a,b=Path(tmp)/"a.pt",Path(tmp)/"b.pt"
            a.write_bytes(b"a")
            b.write_bytes(b"b")
            b.with_suffix(".policy.json").write_text(json.dumps(dict(stats=digest(b),fusion=digest(a),threshold=3)))
            self.assertEqual(policy_for(a,b)["threshold"],3)
            a.write_bytes(b"different")
            self.assertIsNone(policy_for(a,b))

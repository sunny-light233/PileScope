"""Tiny independent fixtures for the portable reader, plus frozen real artifacts."""
import csv
import gzip
import json
import struct
import tempfile
import unittest
from pathlib import Path

from pilescope.bam import sequential, sample_name
from pilescope.formats import project, truth_vcf
from pilescope.regions import ConfidentRegions


def packed_bam(sample="T1", other=""):
    text = (f"@RG\tID:r1\tSM:{sample}\n"+other).encode()
    header = b"BAM\x01"+struct.pack("<I",len(text))+text+struct.pack("<II",1,2)+b"x\0"+struct.pack("<I",10)
    # 1-based position 3, reverse strand. CIGAR 2M1I2M, sequence ACGTN.
    record = struct.pack("<iiBBHHHIiii",0,2,2,53,0,3,16,5,-1,-1,0)
    record += b"a\0"+struct.pack("<III",32,17,32)+bytes([0x12,0x48,0xf0])
    record += bytes([40,35,30,25,20])+b"NMi"+struct.pack("<i",1)
    return header+struct.pack("<I",len(record))+record


class RealInputs(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.bam = self.root/"input.bam"
        self.refs = {"x":"AAACTAAAAA"}

    def test_odd_sequence_insertion_and_flags(self):
        self.bam.write_bytes(gzip.compress(packed_bam()))
        self.assertEqual(sample_name(self.bam),"T1")
        raw, = sequential(self.bam,self.refs)
        fields = raw.split("\t")
        self.assertEqual(fields[:6],["a","16","x","3","53","2M1I2M"])
        self.assertEqual(fields[9],"ACGTN")
        self.assertEqual([ord(c)-33 for c in fields[10]],[40,35,30,25,20])
        r = project(self.refs["x"],3,fields[5],fields[9],fields[10])
        self.assertEqual(r.events[4],("C","CG"))
        self.assertEqual(r.cells[4][1],30)

    def test_mismatched_length_and_truncation(self):
        self.bam.write_bytes(gzip.compress(packed_bam()))
        with self.assertRaisesRegex(ValueError,"长度不符"):
            list(sequential(self.bam,{"x":"A"}))
        self.bam.write_bytes(gzip.compress(packed_bam()[:-4]))
        with self.assertRaisesRegex(ValueError,"截断"):
            list(sequential(self.bam,self.refs))

    def test_multisample(self):
        self.bam.write_bytes(gzip.compress(packed_bam(other="@RG\tID:r2\tSM:T2\n")))
        with self.assertRaisesRegex(ValueError,"多个样本"):
            sample_name(self.bam)

    def test_vcf_scope_checked_before_allele(self):
        path = self.root/"truth.vcf"
        path.write_text("x\t2\t.\tA\tAA,AG\t.\tPASS\t.\tGT\t1|2\n"
                        "x\t3\t.\tA\tT\t.\tPASS\t.\tGT\t1|0\n")
        bed = self.root/"scope.bed"
        bed.write_text("x\t2\t4\n")
        inside = ConfidentRegions(bed,self.refs)
        self.assertEqual(truth_vcf(path,self.refs,inside),{("x",3,"A","T"):1})
        bed.write_text("x\t1\t4\n")
        with self.assertRaisesRegex(ValueError,"x:2"):
            truth_vcf(path,self.refs,ConfidentRegions(bed,self.refs))

    def test_na12878_bundle(self):
        out = Path(__file__).resolve().parents[1]/"validation/NA12878"
        log = json.loads((out/"audit.json").read_text(encoding="utf8"))
        self.assertEqual((log["bam_records"],log["bed_bp"],log["truth_scored"]),(52035,8999,49))
        self.assertEqual(log["quickstart"]["truth"],48)
        self.assertEqual((out/"blind.vcf").read_bytes(),(out/"calls.vcf").read_bytes())
        with (out/"review.tsv").open(encoding="utf8") as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        self.assertEqual(len(rows),49)
        self.assertEqual([sum(r["result"]==k for r in rows) for k in ("TP","FN","FP","GT")],[46,1,0,2])
        recovered=next(r for r in rows if r["pos"]=="10004769")
        self.assertEqual((recovered["source"],recovered["result"],recovered["pass_gt"]),("fusion","TP","0/1"))
        self.assertEqual(log["fixed_qual5"]["fn"],2)

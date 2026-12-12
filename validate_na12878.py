"""Frozen-weight validation on the chr20 quick-start bundle in DeepVariant r1.10."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

import numpy as np
import torch

from pilescope import __version__
from pilescope.bam import header, number, exact
from pilescope.calling import call, decide, metrics
from pilescope.examples import load, make
from pilescope.formats import GT, reader
from pilescope.model import predict


ROOT = Path(__file__).resolve().parent
SIBLING = ROOT.parent/"参考项目：DeepVariant"/"deepvariant-r1.10"/"deepvariant"/"testdata"/"input"
DEFAULT = ROOT/"validation/input" if (ROOT/"validation/input").is_dir() else SIBLING


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit_bam(path):
    count = 0
    with gzip.open(path, "rb") as f:
        header(f)
        while f.peek(1):
            exact(f, number(f))
            count += 1
    return count


def check(condition, message):
    if not condition:
        raise ValueError(message)


def evaluate(input_dir, out):
    bam = input_dir/"NA12878_S1.chr20.10_10p1mb.bam"
    ref = input_dir/"ucsc.hg19.chr20.unittest.fasta.gz"
    truth = input_dir/"test_nist.b37_chr20_100kbp_at_10mb.vcf.gz"
    bed = input_dir/"test_nist.b37_chr20_100kbp_at_10mb.bed"
    net, small = ROOT/"demo/fusion.pt", ROOT/"demo/stats.pt"
    out.mkdir(parents=True, exist_ok=True)
    files = [bam, ref, truth, bed, net, small, small.with_suffix(".policy.json")]
    for file in files:
        check(file.is_file(), f"缺少 {file}")
    settings = dict(model=net, small=small, compare=small)
    with tempfile.TemporaryDirectory() as tmp:
        blind = Path(tmp)
        make(ref, bam, blind/"blind.npz")
        call(blind/"blind.npz", out=blind, **settings)
        shutil.copyfile(blind/"calls.vcf", out/"blind.vcf")
        make(ref, bam, out/"examples.npz", truth, confident_bed=bed)
        summary = call(out/"examples.npz", out=out, **settings)
        check(summary["sample"]=="NA12878", "BAM SM 字段与 NA12878 不符")
        check((out/"blind.vcf").read_bytes()==(out/"calls.vcf").read_bytes(), "两次 VCF 不一致")
        d0, x0, s0 = load(blind/"blind.npz")
        data, x, s = load(out/"examples.npz")
        check(d0["truth"] is None and np.array_equal(x,x0) and np.array_equal(s,s0),
              "盲推理与评估张量不一致")

    # Recount the PASS calls directly from the output VCF, independently of
    # the candidate table and of the metrics calculated in the inference path.
    with reader(bed) as f:
        intervals = [(c,int(a),int(b)) for c,a,b,*_ in
                     (line.split() for line in f if line.strip() and not line.startswith("#"))]

    def records(path):
        with reader(path) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                c,p,_,a,b,_,flt,_,fmt,value=line.rstrip().split("\t")
                if flt in ("PASS","."):
                    gt = value.split(":")[fmt.split(":").index("GT")].replace("|","/")
                    yield (c,int(p),a,b), "/".join(sorted(gt.split("/")))

    def inside(k):
        c,p,a,_ = k
        return any(chrom==c and l<=p-1 and p-1+len(a)<=r for chrom,l,r in intervals)

    expected = dict(records(truth))
    observed = dict(records(out/"calls.vcf"))
    t = {k:v for k,v in expected.items() if inside(k) and v!="0/0"}
    p = {k:v for k,v in observed.items() if inside(k)}
    overlap = t.keys() & p.keys()
    correct = sum(t[k]==p[k] for k in overlap)
    m = summary["model"]
    check((len(overlap), len(p)-len(overlap), len(t)-len(overlap), correct) ==
          (m["tp"], m["fp"], m["fn"], m["matrix"][1][1]+m["matrix"][2][2]),
          "直接 VCF 核算与主流程不一致")

    with (out/"candidates.tsv").open(encoding="utf8") as f:
        candidates = {(r["chrom"],int(r["pos"]),r["ref"],r["alt"]):r
                      for r in csv.DictReader(f,delimiter="\t")}
    with (out/"review.tsv").open("w",newline="",encoding="utf8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["chrom","pos","ref","alt","truth","pass_gt","result","status","source","dp","ad"])
        for k in sorted(t.keys() | p.keys()):
            row = candidates.get(k,{})
            outcome = "FP" if k not in t else "FN" if k not in p else "GT" if t[k]!=p[k] else "TP"
            writer.writerow([*k,t.get(k,"0/0"),p.get(k,"."),outcome,row.get("status","NoCandidate"),
                             row.get("source","."),row.get("dp","."),row.get("ad",".")])

    # Secondary comparison with the interval in the upstream quick-start guide.
    def in_window(k):
        return k[0]=="chr20" and 10_000_000 <= k[1] and k[1]+len(k[2])-1 <= 10_010_000
    quick_t = {k:GT.index(v) for k,v in t.items() if in_window(k)}
    quick_p = [dict(chrom=k[0],pos=k[1],ref=k[2],alt=k[3],gt=GT.index(v),status="PASS")
               for k,v in p.items() if in_window(k)]
    quick = metrics(quick_p, quick_t)
    quick.pop("matrix")  # Only PASS rows are available in this independent recount.
    probs, _ = predict(net,x,s)
    full = metrics(decide(data["rows"],probs,summary["threshold"]),{k:GT.index(v) for k,v in t.items()})
    log = dict(project=__version__, sample=summary["sample"], torch=str(torch.__version__),
               numpy=np.__version__, device="cpu", bam_records=audit_bam(bam),
               input_sha256={f.name:digest(f) for f in files},
               bed_intervals=len(intervals), bed_bp=summary["confident_bases"],
               truth_pass=len(expected), truth_scored=len(t), pass_all=len(observed),
               pass_scored=len(p), exact_alleles=len(overlap), correct_genotypes=correct,
               outside_multiallelic=[list(k) for k in expected if "," in k[3] and not inside(k)],
               vcf_sha256=digest(out/"calls.vcf"), blind_sha256=digest(out/"blind.vcf"),
               identical_tensors=True, independent_recount=True, full_fusion=full,
               threshold=summary["threshold"], fixed_qual5=summary["sweep"][5],
               quickstart=dict(region="chr20:10000000-10010000",truth=len(quick_t),**quick))
    (out/"audit.json").write_text(json.dumps(log,indent=2),encoding="utf8")
    print("PASS: verified identical blind VCF, features, images and independent counts.")
    print(out/"report.html")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description="NA12878 chr20 离线验证")
    parser.add_argument("--input",type=Path,default=DEFAULT)
    parser.add_argument("--out",type=Path,default=ROOT/"runs/NA12878")
    args=parser.parse_args()
    evaluate(args.input,args.out)

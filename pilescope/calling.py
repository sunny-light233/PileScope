"""Genotype decisions, VCF and end-to-end exact allele evaluation."""
from collections import Counter
import csv
import json
import math
from pathlib import Path
from .formats import GT, vcf_header
from .examples import key, load
from .model import predict
from .cascade import cascade
from .overlap import resolve
from .policy import policy_for


def phred(p):
    return round(-10*math.log10(max(1e-9, min(1., p))), 2)


def decide(rows, probs, threshold):
    """Emit one accepted alternative per anchor. Keep the rest for review."""
    def classify(prob):
        gt = max(range(3), key=prob.__getitem__)
        quality = phred(float(prob[0]))
        status = "Ref" if not gt else "LowQual" if quality < threshold else "PASS"
        return dict(prob=list(map(float,prob)), gt=gt, qual=quality,
                    gq=round(phred(1-float(prob[gt]))), status=status)

    calls, winners = [], {}
    for row, prob in zip(rows, probs, strict=True):
        c = dict(row, **classify(prob))
        calls.append(c)
        if c["status"] != "PASS":
            continue
        loc = key(row)[:2]
        old = winners.get(loc)
        if old is None or (c["qual"], c["gq"], c["ad"][1]) > (old["qual"], old["gq"], old["ad"][1]):
            if old is not None:
                old["status"] = "Conflict"
            winners[loc] = c
        else:
            c["status"] = "Conflict"
    resolve(calls, classify)
    return calls


def baseline(rows):
    calls = []
    for r in rows:
        af = r["ad"][1]/r["dp"]
        g = 2 if af >= .8 else 1 if af >= .2 else 0
        calls.append(dict(r, gt=g, status="PASS" if g else "Ref"))
    winners = {}
    for c in sorted(calls, key=lambda r: -r["ad"][1]):
        if c["gt"] and winners.setdefault(key(c)[:2], c) is not c:
            c["status"] = "Conflict"
    return calls


def metrics(calls, truth):
    calls = [r for r in calls if r.get("confident", True)]
    pred = {key(r): r["gt"] for r in calls if r["status"]=="PASS"}
    found = truth.keys() & pred.keys()
    correct = sum(truth[k] == pred[k] for k in found)
    tp, fp, fn = len(found), len(pred)-len(found), len(truth)-len(found)
    def div(n, d):
        return round(n/d, 6) if d else None
    matrix = [[0]*3 for _ in range(3)]
    for k in truth.keys() | {key(r) for r in calls}:
        matrix[truth.get(k,0)][pred.get(k,0)] += 1
    return dict(tp=tp, fp=fp, fn=fn, precision=div(tp,len(pred)), recall=div(tp,len(truth)),
                f1=div(2*tp,len(pred)+len(truth)), concordance=div(correct,tp),
                genotype_f1=div(2*correct,len(pred)+len(truth)), matrix=matrix)


def score(data, calls, ablated, probabilities):
    summary = dict(candidates=len(calls), filters=dict(Counter(r["status"] for r in calls)))
    if data["truth"] is None:
        return summary
    truth = {tuple(t[:4]): t[4] for t in data["truth"]}
    known = {key(r) for r in calls if r.get("confident", True)}
    summary["excluded"] = len(calls)-len(known)
    missing = sorted(truth.keys()-known)
    for r in calls:
        if not r.get("confident", True):
            r["result"] = "Excluded"
            continue
        t = r["truth"] = truth.get(key(r), 0)
        g = r["gt"] if r["status"] == "PASS" else 0
        r["result"] = ("GT" if t and g and t != g else "TP" if t and g else "FN" if t
                       else "FP" if g else "TN")
    summary.update(truth_count=len(truth), missed=[[*k, truth[k]] for k in missing],
                   model=metrics(calls, truth), baseline=metrics(baseline(data["rows"]), truth))
    if ablated is not None:
        summary["ablation"] = metrics(ablated, truth)
    summary["by_type"] = {}
    for kind in ("SNP", "INS", "DEL"):
        sub = {k:v for k,v in truth.items()
               if ("INS" if len(k[2])<len(k[3]) else "DEL" if len(k[2])>len(k[3]) else "SNP")==kind}
        summary["by_type"][kind] = metrics([r for r in calls if r["kind"]==kind], sub)
    summary["by_length"] = {}
    for lo,hi in ((1,5),(6,10),(11,20),(21,50),(51,float("inf"))):
        sub = {k:v for k,v in truth.items() if lo <= abs(len(k[2])-len(k[3])) <= hi}
        group = [r for r in calls if lo <= abs(len(r["ref"])-len(r["alt"])) <= hi]
        if group or sub:
            summary["by_length"][f"{lo}–{hi} bp" if lo<51 else ">50 bp"] = metrics(group,sub)
    if any("small_gt" in r for r in calls):
        reviewed = [r for r in calls if r["source"]=="fusion" and "truth" in r]
        summary["review"] = dict(scored=len(reviewed),
            corrected=sum(r["small_gt"]!=r["truth"]==r["gt"] for r in reviewed),
            worsened=sum(r["small_gt"]==r["truth"]!=r["gt"] for r in reviewed))
    summary["sweep"] = {q: metrics(decide(data["rows"], probabilities, q), truth)
                        for q in (0, 3, 5, 10, 15, 20, 30, 40)}
    return summary


def vcf(lengths, calls, threshold, sample="SAMPLE"):
    header = vcf_header(lengths, sample,
        f'##FILTER=<ID=LowQual,Description="QUAL below {threshold}">\n'
        '##FILTER=<ID=Conflict,Description="Higher ranked ALT at same anchor">\n'
        '##FILTER=<ID=Overlap,Description="Incompatible overlapping diploid calls">\n'
        '##INFO=<ID=MODEL,Number=1,Type=String,Description="Originating inference model">\n'
        '##INFO=<ID=RESOLVE,Number=1,Type=String,Description="Overlap resolution method">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth after filters">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">\n')
    rank = {k:i for i,k in enumerate(lengths)}
    lines = [header]
    for r in sorted(calls, key=lambda r: (rank[r["chrom"]],r["pos"])):
        if not r["gt"]:
            continue
        chrom, pos, ref, alt = key(r)
        gp = ",".join(f"{v:.7g}" for v in r["prob"])
        ad = ",".join(map(str,r["ad"]))
        info = "MODEL="+r["source"] if "source" in r else "."
        if "resolution" in r:
            info = (info+";" if info != "." else "")+"RESOLVE="+r["resolution"]
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t{r['qual']:.2f}\t{r['status']}\t{info}\t"
                     f"GT:DP:AD:GQ:GP\t{GT[r['gt']]}:{r['dp']}:{ad}:{r['gq']}:{gp}\n")
    return "".join(lines)


def call(examples, model, out, threshold=None, compare=None, device="cpu",
         small=None, snp_gq=None, indel_gq=None):
    source = "manual"
    if threshold is None:
        policy = policy_for(model,small) if snp_gq is None and indel_gq is None else None
        threshold = policy["threshold"] if policy else 5.
        source = "validation" if policy else "default"
    if not 0 <= threshold <= 90:
        raise ValueError("min-qual 应在 0 到 90 之间")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    data, x, s = load(examples)
    if small:
        probs, info, initial = cascade(data["rows"], x, s, model, small, device, snp_gq, indel_gq)
    else:
        probs, info = predict(model, x, s, device)
        for row in data["rows"]:
            row["source"] = info["mode"]
    calls = decide(data["rows"], probs, threshold)
    ablated = None
    if compare:
        if small and Path(small).resolve() == Path(compare).resolve():
            alt_probs = initial
        else:
            alt_probs, aux = predict(compare, x, s, device)
            if aux["mode"] != "stats":
                raise ValueError("消融对照应为 stats 模型")
        ablated = decide(data["rows"], alt_probs, threshold)
    summary = score(data, calls, ablated, probs)
    summary.update(threshold=threshold, threshold_source=source, network="cascade" if small else info["mode"],
                   simulation=data.get("simulation"), criteria=data["criteria"],
                   has_bed=data["has_bed"], routing=dict(Counter(r["source"] for r in calls)),
                   resolved=dict(Counter(r["resolution"] for r in calls if "resolution" in r)))
    if small:
        summary.update(snp_gq=info["snp_gq"], indel_gq=info["indel_gq"],
                       small_calibration=info["small_calibration"],disabled=info["disabled"],
                       reasons=dict(Counter(r["route_reason"] for r in calls)))
    summary["calibration"] = info.get("calibration",{})
    for field in ("sample", "confident_bases"):
        if field in data:
            summary[field] = data[field]
    text = vcf(data["lengths"], calls, threshold, data.get("sample", "SAMPLE"))
    (out/"calls.vcf").write_text(text, encoding="utf8")
    (out/"metrics.json").write_text(json.dumps(summary,indent=2),encoding="utf8")
    with (out/"candidates.tsv").open("w", newline="", encoding="utf8") as f:
        fields = ("chrom pos ref alt kind dp ad bq mq ref_bq ref_mq skew qual gq gt prob status "
                  "length repeat bridge nearby other clipped source small_gq small_gt route_reason "
                  "resolution raw_gt raw_prob truth result").split()
        writer = csv.DictWriter(f, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for c in calls:
            writer.writerow(dict(c, gt=GT[c["gt"]], small_gt=GT[c["small_gt"]] if "small_gt" in c else ".",
                                 raw_gt=GT[c["raw_gt"]] if "raw_gt" in c else ".",
                                 truth=GT[c["truth"]] if "truth" in c else "."))
    from .report import render
    render(out/"report.html", calls, x, summary, info, text)
    print(out, summary.get("model", summary["filters"]), flush=True)
    return summary

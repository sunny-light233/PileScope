"""Sweep coordinate-sorted alignments, holding only overlapping reads."""
import heapq
import json
from dataclasses import dataclass, asdict
from pathlib import Path
import numpy as np
from .formats import BASES, fasta, reads, reader, truth_vcf
from .regions import ConfidentRegions
from .context import CONTEXT, context

HEIGHT, WIDTH = 48, 21
CHANNELS = ("base", "mismatch", "insert", "delete", "BQ", "MQ", "strand", "alt",
            "homopolymer", "identity", "covered")
FEATURES = ("depth", "fraction", "alt_bq", "alt_mq", "strand_skew", "indel_size",
            "ref_bq", "ref_mq", "ref_reverse", "alt_reverse", "ref_fraction",
            "biallelic_fraction", "ref_depth", "alt_depth") + CONTEXT
SCHEMA = 3
MAX_INDEL = 50


@dataclass(frozen=True)
class Criteria:
    snp_count: int = 2
    indel_count: int = 2
    snp_fraction: float = .08
    indel_fraction: float = .08
    max_indel: int = MAX_INDEL

    def __post_init__(self):
        if not 1 <= self.max_indel <= MAX_INDEL:
            raise ValueError(f"最大 INDEL 长度应在 1 到 {MAX_INDEL} bp 之间")
        if min(self.snp_count, self.indel_count) < 1 or not all(
                0 <= x <= 1 for x in (self.snp_fraction, self.indel_fraction)):
            raise ValueError("候选支持数必须为正，比例应在 0 到 1 之间")

    def accepts(self, snp, n, dp):
        count = self.snp_count if snp else self.indel_count
        fraction = self.snp_fraction if snp else self.indel_fraction
        return n >= count and n/dp >= fraction


def encode(chrom, ref, pos, allele, group, criteria=Criteria()):
    a, b = allele
    if abs(len(a)-len(b)) > criteria.max_indel:
        return
    support = [r for r in group if r.events.get(pos) == allele]
    n, dp = len(support), len(group)
    if not criteria.accepts(len(a)==len(b), n, dp):
        return
    q = sum(r.cells[pos][1] for r in support)/n
    mq = sum(r.mq for r in support)/n
    skew = abs(2*sum(r.reverse for r in support)/n-1)
    stats = [min(dp/HEIGHT, 1), n/dp, min(q/40, 1), min(mq/60, 1), skew, (len(b)-len(a))/MAX_INDEL]
    ref_reads = [r for r in group if pos not in r.events and r.cells[pos][0] == a[0]]
    ad0 = len(ref_reads)
    denom = max(1, ad0)
    ref_q = sum(r.cells[pos][1] for r in ref_reads)/denom
    ref_mq = sum(r.mq for r in ref_reads)/denom
    stats.extend([min(ref_q/40, 1), min(ref_mq/60, 1),
                  sum(r.reverse for r in ref_reads)/denom, sum(r.reverse for r in support)/n,
                  ad0/dp, n/(ad0+n), min(ad0/HEIGHT, 1), min(n/HEIGHT, 1)])
    meta = dict(chrom=chrom, pos=pos, ref=a, alt=b, dp=dp, ad=[ad0, n],
                kind="SNP" if len(a)==len(b) else "INS" if len(b)>len(a) else "DEL",
                bq=round(q, 1), mq=round(mq, 1), skew=round(skew, 3),
                ref_bq=round(ref_q, 1) if ad0 else None, ref_mq=round(ref_mq, 1) if ad0 else None)
    extra, details = context(ref,pos,allele,group,support,ref_reads)
    stats.extend(extra)
    meta.update(details)
    group = sorted(group, key=lambda r: (r.events.get(pos) != allele, r.reverse, -r.mq))
    if dp > HEIGHT:
        group = [group[int((i+.5)*dp/HEIGHT)] for i in range(HEIGHT)]
    image = np.zeros((HEIGHT, WIDTH, len(CHANNELS)), dtype=np.uint8)
    start = pos-WIDTH//2
    meta["window"] = "".join(ref[p-1] if 1 <= p <= len(ref) else "-"
                             for p in range(start, start+WIDTH))
    for i, r in enumerate(group):
        alt = int(r.events.get(pos) == allele)
        for j in range(WIDTH):
            p = start+j
            if p not in r.cells:
                continue
            base, qual, gap = r.cells[p]
            image[i, j] = (BASES.find(base)+1, int(base != ref[p-1]), min(MAX_INDEL, max(0, gap)),
                           min(MAX_INDEL, max(0, -gap)), min(qual, 40), min(r.mq, 60),
                           int(r.reverse), alt, int(p in r.homopolymer), r.identity, 1)
    return meta, image, stats


def scan(refs, path, criteria=Criteria()):
    current, last = None, 0
    seen = set()
    active, pending, queue = [], set(), []

    def flush(before):
        while queue and queue[0] < before:
            pos = heapq.heappop(queue)
            pending.remove(pos)
            group = [r for end, r in active if pos in r.cells and
                     r.cells[pos][1] >= 6 and r.cells[pos][0] in BASES]
            alleles = {r.events[pos] for r in group if pos in r.events}
            for allele in sorted(alleles):
                result = encode(current, refs[current], pos, allele, group, criteria)
                if result:
                    yield result

    for chrom, r in reads(path, refs):
        if not r.cells:
            continue
        # An alignment starting with a skipped region may have a later first
        # aligned base. The sweep must use SAM POS, not the first aligned base.
        start = r.start
        if chrom != current:
            yield from flush(float("inf"))
            if chrom in seen:
                raise ValueError("请按染色体和坐标排序 SAM/BAM")
            seen.add(chrom)
            active.clear()
            current, last = chrom, 0
        if start < last:
            raise ValueError("请按染色体和坐标排序 SAM/BAM")
        if start > last:
            yield from flush(start)
            active[:] = [(end, old) for end, old in active if end >= start]
        last = start
        active.append((max(r.cells), r))
        for pos in r.events:
            if pos not in pending:
                heapq.heappush(queue, pos)
                pending.add(pos)
    yield from flush(float("inf"))


def key(row):
    return tuple(row[k] for k in ("chrom", "pos", "ref", "alt"))


def make(reference, alignments, out, truth=None, criteria=Criteria(), confident_bed=None):
    refs = fasta(reference)
    sample = "SAMPLE"
    if Path(alignments).suffix.lower() == ".bam":
        from .bam import sample_name
        sample = sample_name(alignments)
    regions = None
    if confident_bed:
        if not truth:
            raise ValueError("置信区间需与真值 VCF 一起使用")
        regions = ConfidentRegions(confident_bed, refs)
    labels = truth_vcf(truth, refs, regions) if truth else {}
    meta, images, features = [], [], []
    for m, x, s in scan(refs, alignments, criteria):
        if regions:
            m["confident"] = regions.contains(*key(m))
        meta.append(m)
        images.append(x)
        features.append(s)
    data = dict(schema=SCHEMA, lengths={k: len(v) for k,v in refs.items()},
                criteria=asdict(criteria), has_bed=bool(regions),
                truth=[[*k, v] for k,v in labels.items()] if truth else None, rows=meta)
    if regions:
        data["confident_bases"] = sum(b-a for starts, ends in regions.index.values()
                                      for a,b in zip(starts,ends))
    if Path(alignments).suffix.lower() == ".bam":
        data["sample"] = sample
    else:
        with reader(alignments) as f:
            for line in f:
                if not line.startswith("@"):
                    break
                if line.startswith("@CO\tPileScope simulation "):
                    data["simulation"] = line.split()[-1]
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, "wb") as f:
        np.savez_compressed(f, metadata=json.dumps(data),
                            images=np.asarray(images, dtype=np.uint8).reshape(-1, HEIGHT, WIDTH, len(CHANNELS)),
                            features=np.asarray(features, dtype=np.float32).reshape(-1, len(FEATURES)))
    print(f"{out}  {len(meta)} candidates", flush=True)


def load(path):
    with np.load(path, allow_pickle=False) as f:
        data = json.loads(str(f["metadata"]))
        x, s = f["images"], f["features"]
    n = len(data["rows"])
    if (data["schema"] != SCHEMA or x.shape != (n, HEIGHT, WIDTH, len(CHANNELS))
            or s.shape != (n, len(FEATURES))):
        raise ValueError("样本版本或维度不匹配，请用 3.0 的 make 从原始输入重新生成 NPZ")
    return data, x, s


def labels(data):
    if data["truth"] is None:
        raise ValueError("训练和验证样本需要真值")
    truth = {tuple(t[:4]): t[4] for t in data["truth"]}
    return np.array([truth.get(key(r), 0) if r.get("confident", True) else -1
                     for r in data["rows"]], dtype=np.int64)

"""Small single-sample regions. Coordinates are 1-based throughout."""
from dataclasses import dataclass
from pathlib import Path
import gzip
import re
from . import __version__

BASES = "ACGT"
GT = ("0/0", "0/1", "1/1")
CIGAR = re.compile(r"([1-9][0-9]*)([MIDNSHP=X])")


def reader(path):
    return (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8-sig")


def fasta(path):
    chunks = {}
    with reader(path) as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()
                if not name or name[0] in chunks:
                    raise ValueError("FASTA 序列名为空或重复")
                seq = chunks[name[0]] = []
            elif chunks and set(line.upper()) <= set("ACGTN"):
                seq.append(line.upper())
            else:
                raise ValueError("FASTA 格式错误，仅支持 ACGTN")
    if not chunks or not all(chunks.values()):
        raise ValueError("FASTA 缺少序列")
    return {k: "".join(v) for k, v in chunks.items()}


def truth_vcf(path, refs, regions=None):
    truth = {}
    with reader(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 10:
                raise ValueError("真值 VCF 需要且仅支持一个样本")
            chrom, pos, _, ref, alt, _, filt, _, fmt, sample = fields
            pos = int(pos)
            if filt not in (".", "PASS"):
                continue
            if pos < 1 or chrom not in refs or refs[chrom][pos-1:pos-1+len(ref)] != ref:
                raise ValueError(f"真值和参考不符 {chrom}:{pos}")
            # Exclude unscored records before interpreting ALT and GT. Never
            # silently turn an unsupported in-scope genotype into 0/0.
            if regions is not None and not regions.contains(chrom,pos,ref,alt):
                continue
            if (not alt or not ref or ref == alt or set(ref+alt)-set(BASES)
                    or min(len(ref), len(alt)) != 1
                    or (len(ref) != len(alt) and ref[0] != alt[0])):
                raise ValueError(f"{chrom}:{pos} 仅支持双等位 SNP 和左锚定简单 INDEL")
            gt = dict(zip(fmt.split(":"), sample.split(":"))).get("GT", "").replace("|", "/")
            if gt == "1/0":
                gt = "0/1"
            if gt not in GT:
                raise ValueError(f"不支持的真值基因型 {gt}")
            key = chrom, pos, ref, alt
            if gt != "0/0":
                if key in truth:
                    raise ValueError(f"重复记录 {key}")
                truth[key] = GT.index(gt)
    return truth


@dataclass(slots=True)
class Read:
    start: int
    reverse: bool
    mq: int
    # reference position -> (observed base, Phred, signed indel length)
    cells: dict
    # only non-reference alleles
    events: dict
    homopolymer: set
    identity: int
    clipped: bool = False


def project(reference, start, cigar, seq, qual, reverse=False, mq=60):
    """SAM SEQ is already in reference orientation, even for flag 0x10."""
    ops = CIGAR.findall(cigar)
    if not ops or "".join(n+op for n, op in ops) != cigar:
        raise ValueError(f"非法 CIGAR {cigar}")
    qlen = sum(int(n) for n, op in ops if op in "MIS=X")
    end = start - 1 + sum(int(n) for n, op in ops if op in "MDN=X")
    if start < 1 or end > len(reference) or qlen != len(seq) or len(qual) != qlen:
        raise ValueError("CIGAR、SEQ、QUAL 长度不匹配或比对超出参考")
    if set(seq)-set("ACGTN") or any(not 33 <= ord(c) <= 126 for c in qual):
        raise ValueError("非法 SEQ 或 QUAL")
    # Mark runs in query space before projecting through clipping and indels.
    runs = {j for m in re.finditer(r"([ACGT])\1{2,}", seq) for j in range(*m.span())}
    cells, events, hp = {}, {}, set()
    matches = aligned = gaps = 0
    p, i = start, 0
    previous = ""
    for size, op in ops:
        n = int(size)
        if op in "M=X":
            aligned += n
            for j in range(n):
                base, ref = seq[i+j], reference[p+j-1]
                matches += int(base == ref and base != "N")
                if i+j in runs:
                    hp.add(p+j)
                cells[p+j] = (base, ord(qual[i+j])-33, 0)
                if base != ref and "N" not in (base, ref):
                    events[p+j] = (ref, base)
            p += n
            i += n
        elif op in "ID":
            gaps += 1
            a = p-1
            if previous in ("M", "=", "X") and cells[a][0] == reference[a-1]:
                anchor, q, _ = cells[a]
                if op == "I":
                    allele = anchor, anchor+seq[i:i+n]
                    q = min(q, min(ord(c)-33 for c in qual[i:i+n]))
                else:
                    allele = reference[a-1:a+n], anchor
                cells[a] = anchor, q, n if op == "I" else -n
                if "N" not in "".join(allele):
                    events[a] = allele
            elif a in cells:
                # Adjacent edits cannot be represented as a simple allele.
                events.pop(a, None)
                cells[a] = ("N", 0, 0)
            if op == "I":
                i += n
            else:
                p += n
        elif op == "N":
            p += n
        elif op == "S":
            i += n
        previous = op
    identity = 100*matches//max(1, aligned+gaps)
    return Read(start, reverse, mq, cells, events, hp, identity, "S" in cigar)


def alignments(path, refs):
    if Path(path).suffix.lower() == ".bam":
        try:
            import pysam
        except ImportError:
            from .bam import sequential
            yield from sequential(path, refs)
            return
        with pysam.AlignmentFile(str(path), "rb") as bam:
            for name, size in zip(bam.references, bam.lengths):
                if name in refs and len(refs[name]) != size:
                    raise ValueError(f"BAM 与 FASTA 长度不符 {name}")
            for r in bam.fetch(until_eof=True):
                yield r.to_string()
    else:
        with reader(path) as stream:
            for raw in stream:
                if raw.startswith("@SQ\t"):
                    tags = dict(x.split(":", 1) for x in raw.strip().split("\t")[1:])
                    if tags["SN"] in refs and len(refs[tags["SN"]]) != int(tags["LN"]):
                        raise ValueError("SAM 与 FASTA 序列长度不一致")
                elif not raw.startswith("@") and raw.strip():
                    yield raw


def reads(path, refs):
    for line_no, raw in enumerate(alignments(path, refs), 1):
        try:
            fields = raw.rstrip().split("\t")
            if len(fields) < 11:
                raise ValueError("SAM 少于 11 列")
            _, flag, chrom, pos, mq, cigar, _, _, _, seq, qual = fields[:11]
            flag, mq = int(flag), int(mq)
            if flag & 0xF04 or mq < 10 or mq == 255 or qual == "*" or seq == "*":
                continue
            if chrom not in refs:
                raise ValueError(f"参考中缺少 {chrom}")
            yield chrom, project(refs[chrom], int(pos), cigar, seq.upper(), qual,
                                 bool(flag & 16), mq)
        except ValueError as e:
            raise ValueError(f"第 {line_no} 条比对记录错误，{e}") from e


def vcf_header(lengths, sample, extra=""):
    contigs = "".join(f"##contig=<ID={c},length={n}>\n" for c, n in lengths.items())
    return (f'##fileformat=VCFv4.2\n##source=PileScope{__version__}\n'+contigs+extra+
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+sample+'\n')

"""Sequential short-read BAM input for systems without pysam (SAMv1 §4)."""
import gzip
import struct

OPS = "MIDNSHP=X"
BASES = "=ACMGRSVTWYHKDBN"
PAIRS = tuple(BASES[i >> 4] + BASES[i & 15] for i in range(256))
PHRED = bytes(min(q+33, 255) for q in range(256))
CORE = struct.Struct("<iiBBHHHIiii")
U32 = struct.Struct("<I")


def exact(stream, n):
    if n > 64*1024*1024:
        raise ValueError("BAM 区块超过短读段解析器上限")
    data = stream.read(n)
    if len(data) != n:
        raise ValueError("BAM 数据截断")
    return data


def number(stream):
    return U32.unpack(exact(stream, 4))[0]


def header(stream):
    if exact(stream,4) != b"BAM\x01":
        raise ValueError("不支持的 BAM 格式")
    text = exact(stream,number(stream)).decode("utf8")
    refs = {}
    for _ in range(number(stream)):
        name = exact(stream,number(stream))
        if not name.endswith(b"\0") or len(name) < 2:
            raise ValueError("BAM 缺少序列名")
        name = name[:-1].decode("utf8")
        if name in refs:
            raise ValueError("BAM 重复序列名")
        refs[name] = number(stream)
    return text, refs


def sample_name(path):
    with gzip.open(path, "rb") as stream:
        text, _ = header(stream)
    samples = {tag[3:] for line in text.splitlines() if line.startswith("@RG\t")
               for tag in line.split("\t") if tag.startswith("SM:") and tag[3:]}
    if len(samples) > 1:
        raise ValueError("不支持混合多个样本的 BAM")
    name = next(iter(samples), "SAMPLE")
    if any(c.isspace() for c in name):
        raise ValueError("BAM 样本名包含空白字符")
    return name


def sam_core(block, names):
    if len(block) < CORE.size:
        raise ValueError("BAM 记录缺少固定字段")
    rid, pos, ln, mq, _, nc, flag, length, *_ = CORE.unpack_from(block)
    c = CORE.size + ln
    s = c + 4*nc
    q = s + (length+1)//2
    if not ln or q+length > len(block) or block[c-1] or not -1 <= rid < len(names):
        raise ValueError("BAM 记录长度或参考编号异常")
    name = block[CORE.size:c-1].decode("ascii")
    chrom = names[rid] if rid >= 0 else "*"
    parts = []
    for (encoded,) in struct.iter_unpack("<I", block[c:s]):
        op, size = encoded & 15, encoded >> 4
        if op >= len(OPS) or not size:
            raise ValueError("非法 BAM CIGAR")
        parts.append(str(size)+OPS[op])
    if nc==2 and parts[0]==f"{length}S" and parts[1].endswith("N"):
        raise ValueError("超长 CG CIGAR 需要 pysam")
    cigar = "".join(parts) or "*"
    seq = "".join(PAIRS[b] for b in block[s:q])[:length] or "*"
    raw = block[q:q+length]
    qual = "*" if not raw or raw == b"\xff"*length else raw.translate(PHRED).decode("ascii")
    # Downstream processing reads only these mandatory fields. Do not export
    # this internal projection as SAM: mate and auxiliary fields are omitted.
    return f"{name}\t{flag}\t{chrom}\t{pos+1}\t{mq}\t{cigar}\t*\t0\t0\t{seq}\t{qual}"


def sequential(path, refs):
    try:
        with gzip.open(path, "rb") as stream:
            _, lengths = header(stream)
            names = list(lengths)
            for name, size in lengths.items():
                if name in refs and len(refs[name]) != size:
                    raise ValueError(f"BAM 与 FASTA 长度不符 {name}")
            while raw := stream.read(4):
                if len(raw) != 4:
                    raise ValueError("BAM 记录大小字段截断")
                yield sam_core(exact(stream,U32.unpack(raw)[0]),names)
    except (EOFError, gzip.BadGzipFile) as e:
        raise ValueError("BAM 压缩数据损坏或截断") from e

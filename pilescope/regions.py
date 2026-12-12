"""Confident intervals are 0-based, half-open BED. Calls remain 1-based."""
from bisect import bisect_right
from collections import defaultdict
from .formats import reader


class ConfidentRegions:
    def __init__(self, path, refs):
        self.index = {}
        raw = defaultdict(list)
        with reader(path) as f:
            for i, line in enumerate(f, 1):
                if not line.strip() or line.lstrip().startswith(("#", "track ", "browser ")):
                    continue
                try:
                    chrom, a, b, *_ = line.split()
                    start, end = int(a), int(b)
                    if chrom not in refs or not 0 <= start < end <= len(refs[chrom]):
                        raise ValueError
                except ValueError as exc:
                    raise ValueError(f"BED 第 {i} 行区间无效或超出参考") from exc
                raw[chrom].append((start, end))
        for chrom, intervals in raw.items():
            starts, ends = [], []
            for a, b in sorted(intervals):
                if starts and a <= ends[-1]:
                    ends[-1] = max(ends[-1], b)
                else:
                    starts.append(a)
                    ends.append(b)
            self.index[chrom] = starts, ends

    def contains(self, chrom, pos, ref, alt):
        starts, ends = self.index.get(chrom, ((), ()))
        i = bisect_right(starts, pos-1)-1
        return i >= 0 and pos-1+len(ref) <= ends[i]

"""Sequence complexity and breakpoint evidence for a simple candidate allele."""
from collections import Counter
from math import log2


def entropy(seq):
    counts = Counter(b for b in seq if b in "ACGT")
    n = sum(counts.values())
    return -sum((v/n)*log2(v/n) for v in counts.values())/2


def repeat_span(seq, boundary):
    """Longest exact tandem repeat near the junction, motif size 1..6."""
    longest = 0
    for size in range(1,7):
        run = 0
        for j in range(size,len(seq)):
            if seq[j] in "ACGT" and seq[j] == seq[j-size]:
                run += 1
                if run >= size and j >= boundary-1 and j-run-size+1 <= boundary+1:
                    longest = max(longest, run+size)
            else:
                run = 0
    return longest


CONTEXT = ("event_length", "event_gc", "event_entropy", "ref_repeat", "alt_repeat",
           "local_entropy", "other_fraction", "alt_bridge", "alt_nearby",
           "ref_nearby", "alt_clean_flanks", "ref_clean_flanks", "alt_clip")


def context(ref, pos, allele, group, support, reference):
    a,b = allele
    length = abs(len(a)-len(b))
    payload = (a if len(a)>len(b) else b)[1:] or b
    left = ref[max(0,pos-17):pos-1]
    right = ref[pos-1+len(a):pos-1+len(a)+16]
    def repeat(event):
        local = left+event+right
        return max(repeat_span(local,len(left)+1),repeat_span(local,len(left)+len(event)))
    r1,r2 = repeat(a),repeat(b)
    # Coordinate of first aligned base after the candidate, even when the
    # deletion is longer than the entire CNN window.
    after = pos+len(a)
    flank = (*range(pos-5,pos), *range(after,after+5))
    def evidence(reads):
        bridges = nearby = clean = clipped = 0
        for read in reads:
            bridge = all(p in read.cells and read.cells[p][0] != "N" for p in flank)
            bridges += bridge
            nearby += any(pos-10 <= p < after+10 and p!=pos for p in read.events)
            clean += bridge and all(p not in read.events for p in flank)
            clipped += read.clipped
        return [x/max(1,len(reads)) for x in (bridges,nearby,clean,clipped)]
    bridge, adj, clean, clip = evidence(support)
    _, ref_adj, ref_clean, _ = evidence(reference)
    other = (len(group)-len(support)-len(reference))/len(group)
    values = [log2(1+length)/log2(51), sum(c in "GC" for c in payload)/len(payload),
              entropy(payload), min(r1/32,1), min(r2/32,1), entropy(left+right),
              other, bridge, adj, ref_adj, clean, ref_clean, clip]
    meta = dict(length=length, repeat=max(r1,r2), bridge=round(bridge,4),
                nearby=round(adj,4), other=round(other,4), clipped=round(clip,4))
    return values, meta

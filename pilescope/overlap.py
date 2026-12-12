"""Resolve simple diploid conflicts after same-anchor ALT selection."""
from collections import defaultdict
from itertools import product
import math

MAX_EXACT = 7


def blocks(calls):
    group = []
    end = 0
    for c in sorted(calls, key=lambda r: (r["chrom"], r["pos"])):
        if group and (group[0]["chrom"] != c["chrom"] or c["pos"] >= end):
            yield group
            group, end = [], 0
        group.append(c)
        end = max(end, c["pos"]+len(c["ref"]))
    if group:
        yield group


def compatible(group, counts):
    used = defaultdict(int)
    for r, copies in zip(group, counts):
        if copies:
            for p in range(r["pos"], r["pos"]+len(r["ref"])):
                used[p] += copies
                if used[p] > 2:
                    return False
    return True


def joint(group):
    """Return normalized marginals only if their modes agree with joint MAP."""
    if len(group) > MAX_EXACT:
        return None
    totals = [[0.,0.,0.] for _ in group]
    best, maximum, mass = None, -1., 0.
    for state in product(range(3), repeat=len(group)):
        if not compatible(group, state):
            continue
        weight = math.prod(r["prob"][g] for r,g in zip(group, state))
        if weight > maximum:
            best, maximum = state, weight
        mass += weight
        for row, g in zip(totals, state):
            row[g] += weight
    if not mass or any(row[g] <= max(v for i,v in enumerate(row) if i != g)
                       for row,g in zip(totals, best)):
        return None
    return [[v/mass for v in row] for row in totals]


def resolve(calls, classify):
    for group in blocks(r for r in calls if r["status"] == "PASS"):
        if len(group) == 1 or compatible(group, [r["gt"] for r in group]):
            continue
        marginal = joint(group)
        if marginal is not None:
            for c, probs in zip(group, marginal):
                c.update(raw_gt=c["gt"], raw_prob=c["prob"], resolution="joint")
                c.update(classify(probs))
            continue

        # A bounded fallback for ambiguous or large blocks. No incompatible
        # genotypes are allowed to remain PASS. Preserve rejected predictions.
        occupied = defaultdict(int)
        for r in sorted(group, key=lambda r: (-r["gq"], -r["qual"], r["pos"])):
            span = range(r["pos"], r["pos"]+len(r["ref"]))
            r["resolution"] = "greedy"
            if any(occupied[p]+r["gt"] > 2 for p in span):
                r["status"] = "Overlap"
            else:
                for p in span:
                    occupied[p] += r["gt"]

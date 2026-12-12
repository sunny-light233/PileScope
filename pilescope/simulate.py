"""Construct independent synthetic diploid loci with aligned read evidence."""
import json
import random
from pathlib import Path
from .formats import BASES, GT, vcf_header


def simulate(out, count, seed, stress=False, complex_loci=False):
    if count < 1:
        raise ValueError("位点数必须为正")
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rng = random.Random(seed)
    chrom = f"sim{seed}"
    span = 240 if complex_loci else 80
    ref = "".join(rng.choices(BASES, k=span*count))
    if complex_loci:
        letters = list(ref)
        for i in range(count):
            if rng.random() < .45:
                motif = "".join(rng.choices(BASES,k=rng.randint(1,6)))
                start = i*span+span//2
                letters[start:start+60] = (motif*60)[:60]
        ref = "".join(letters)
    profile = ("complex" if complex_loci else "standard") + ("_stress" if stress else "")
    if profile=="standard_stress":
        profile="stress"
    with (out/"reference.fa").open("w") as f:
        f.write(f">{chrom}\n")
        for i in range(0, len(ref), 80):
            f.write(ref[i:i+80]+"\n")
    with (out/"reads.sam").open("w") as sam, (out/"truth.vcf").open("w") as vcf:
        sam.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{chrom}\tLN:{len(ref)}\n")
        sam.write("@CO\tPileScope simulation " + profile + "\n")
        vcf.write(vcf_header({chrom: len(ref)}, "SYNTH"))
        for locus in range(count):
            pos = span*locus+span//2
            base = ref[pos-1]
            kind = rng.choices(["SNP", "INS", "DEL"], [2,4,4] if complex_loci else [6,2,2])[0]
            gt = rng.choices([0, 1, 2], [4, 4, 2])[0]
            n = rng.randint(1, 3)
            if complex_loci:
                lo, hi = rng.choice([(1,5),(6,10),(11,20),(21,50)])
                n = rng.randint(lo,hi)
            a, b = base, rng.choice(BASES.replace(base, ""))
            if kind == "INS":
                b = base + "".join(rng.choices(BASES, k=n-1)) + b
            if kind == "DEL":
                a, b = ref[pos-1:pos+n], base
            if complex_loci and kind == "INS" and rng.random()<.35:
                b = base+ref[pos:pos+n]
            if gt:
                vcf.write(f"{chrom}\t{pos}\t.\t{a}\t{b}\t.\tPASS\t.\tGT\t{GT[gt]}\n")

            # Confounders deliberately overlap true allele fractions.
            artifact = rng.choice(["strand", "base", "mapping", "background"])
            af = (rng.uniform(.09, .46) if artifact != "background" else rng.uniform(.03, .19))
            if gt == 1:
                af = rng.uniform(.28, .72)
            if gt == 2:
                af = rng.uniform(.82, 1)
            depth = rng.randint(5, 17) if stress else rng.randint(9, 44)
            biased = rng.choice([True, False])
            poor = rng.random() < .14 or stress
            if complex_loci:
                # Weaken the simulator's association between modest MQ and
                # false candidates. Neighboring events add nuisance evidence.
                ambiguous = rng.random() < .35
                depth = rng.randint(7,48) if not stress else depth
                neighbor = rng.choice([-8,-5,-3,3,5,8])
            lines = []
            for j in range(depth):
                alt = rng.random() < af
                reverse = rng.random() < .5
                mq = rng.randint(30 if poor else 45, 60)
                quality = rng.randint(19 if poor else 27, 40)
                if complex_loci and ambiguous and alt:
                    mq = rng.randint(20,42)
                if not gt and alt:
                    if artifact == "strand":
                        reverse = biased
                    if artifact == "base":
                        quality = rng.randint(8, 21)
                    if artifact == "mapping":
                        mq = rng.randint(10, 29)
                left, right = rng.randint(8, 26), rng.randint(8, 26)
                if complex_loci:
                    left, right = rng.randint(3,42), rng.randint(3,42)
                start = pos-left
                allele = b if alt else a
                seq = list(ref[start-1:pos-1]+allele+ref[pos-1+len(a):pos-1+len(a)+right])
                cigar = f"{len(seq)}M"
                if alt and kind != "SNP":
                    cigar = f"{left+1}M{n}{kind[0]}{right}M"
                quals = []
                for i, nt in enumerate(seq):
                    q = rng.randint(23 if poor else 28, 40)
                    if left <= i < left+len(allele):
                        q = quality
                    elif rng.random() < (.027 if stress else .009):
                        seq[i] = rng.choice(BASES.replace(nt, ""))
                        q = rng.randint(7, 24)
                    quals.append(chr(q+33))
                if complex_loci:
                    offset = left+neighbor if neighbor<0 else left+len(allele)-1+neighbor
                    if 0<=offset<len(seq) and rng.random()<.19:
                        seq[offset]=rng.choice(BASES.replace(seq[offset],""))
                        quals[offset]=chr(rng.randint(9,28)+33)
                    if rng.random()<.12:
                        seq.insert(0,rng.choice(BASES))
                        quals.insert(0,"0")
                        cigar="1S"+cigar
                flag = 16 if reverse else 0
                lines.append((start, f"r{locus}_{j}\t{flag}\t{chrom}\t{start}\t{mq}\t{cigar}"
                              f"\t*\t0\t0\t{''.join(seq)}\t{''.join(quals)}\n"))
            sam.writelines(line for _, line in sorted(lines))
    (out/"simulation.json").write_text(json.dumps(dict(seed=seed, loci=count, stress=stress,
                                                       complex_loci=complex_loci),
                                                  indent=2), encoding="utf8")

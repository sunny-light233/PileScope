"""Temperature scaling and constrained routing using held-out synthetic labels."""
import numpy as np


def quality(probs):
    return -10*np.log10(np.maximum(1e-9,1-probs.astype(float).max(axis=1)))


def review_reason(row, guess):
    """Non-probabilistic guard rails shared by calibration and inference."""
    if row.get("length",0)>5:
        return "long_indel"
    if row.get("repeat",0)>=10:
        return "repeat"
    if row.get("other",0)>=.08 or row.get("nearby",0)>=.35:
        return "competing"
    if row.get("dp",99)<8 or row.get("bridge",1)<.5 or row.get("clipped",0)>=.4:
        return "weak_flanks"
    if "ad" in row:
        fraction=row["ad"][1]/row["dp"]
        if ((guess==0 and fraction>=.25) or (guess==2 and fraction<.7)
                or (guess==1 and not .15<=fraction<=.85)):
            return "discordant"
    return ""


def choose(rows, probs, y, is_snp, fallback):
    gq = quality(probs)
    pred = probs.argmax(1)
    safe = np.asarray([(r["kind"]=="SNP")==is_snp and not review_reason(r,g)
                       for r,g in zip(rows,pred)],dtype=bool)
    # Prefer the broadest coverage with <=1% observed genotype error.
    for q in range(10,41):
        keep = safe & (gq>=q)
        n = int(keep.sum())
        errors = int(np.sum(pred[keep]!=y[keep]))
        if n>=40 and 100*errors<=n:
            return dict(gq=q,accepted=n,errors=errors,eligible=int(safe.sum()),fallback=False)
    # Too little evidence: disable early exits until explicitly overridden.
    return dict(gq=fallback, accepted=0, errors=0,eligible=int(safe.sum()),fallback=True)


def fit(records,mode):
    if not records:
        raise ValueError("独立校准集没有可信标签")
    rows, z, y = zip(*records)
    z, y = np.asarray(z,dtype=float),np.asarray(y,dtype=int)
    z -= z.max(1,keepdims=True)
    def nll(t):
        scaled = z/t
        return float(np.mean(np.log(np.exp(scaled).sum(1))-scaled[np.arange(len(y)),y]))
    # The grid includes 1.0, so calibration-set NLL cannot increase.
    best = min((i/100 for i in range(50,301)),key=nll)
    p = np.exp(z/best)
    p /= p.sum(1,keepdims=True)
    info = dict(temperature=best,count=len(y),nll_before=nll(1),nll_after=nll(best))
    if mode=="stats":
        info.update(snp=choose(rows,p,y,True,15),indel=choose(rows,p,y,False,20))
    return info

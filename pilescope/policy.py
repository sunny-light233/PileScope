"""Select the final QUAL threshold on separate labeled data with frozen models."""
import hashlib
import json
from pathlib import Path
from .examples import load, key
from .cascade import cascade


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def policy_for(model, small):
    if small:
        path = Path(small).with_suffix(".policy.json")
        if path.is_file():
            policy = json.loads(path.read_text(encoding="utf8"))
            if policy["stats"] == digest(small) and policy["fusion"] == digest(model):
                return policy
    return None


def select_policy(model, small, paths, device="cpu"):
    from .calling import decide
    paths = list(paths)
    if len({Path(p).resolve() for p in paths})!=len(paths):
        raise ValueError("过滤门槛验证集重复")
    counts = [[0,0,0] for _ in range(21)]
    for path in paths:
        data, x, s = load(path)
        if data["truth"] is None:
            raise ValueError("选择门槛需要独立的带标签样本")
        truth = {tuple(t[:4]):t[4] for t in data["truth"]}
        probs,_,_ = cascade(data["rows"],x,s,model,small,device)
        for q, row in enumerate(counts):
            calls = decide(data["rows"],probs,q)
            passed = [r for r in calls if r["status"]=="PASS" and r.get("confident",True)]
            row[0] += len(truth)
            row[1] += len(passed)
            row[2] += sum(truth.get(key(r))==r["gt"] for r in passed)
    if not counts[0][0]:
        raise ValueError("过滤门槛验证集没有正例")
    trials = [dict(qual=q,truth=t,passed=p,correct=c,strict_f1=2*c/(t+p))
              for q,(t,p,c) in enumerate(counts)]
    best = max(trials, key=lambda r: (r["strict_f1"],r["qual"]))
    policy = dict(fusion=digest(model),stats=digest(small),threshold=best["qual"],
                  sets=[Path(p).parent.name for p in paths],trials=trials)
    dest = Path(small).with_suffix(".policy.json")
    dest.write_text(json.dumps(policy,indent=2),encoding="utf8")
    print("Selected QUAL",best,flush=True)
    return policy

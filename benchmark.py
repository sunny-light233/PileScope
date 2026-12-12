"""Evaluate two local releases on identical, freshly simulated inputs."""
import argparse
import csv
import importlib.util
from pathlib import Path
from statistics import mean, stdev
import sys
from tempfile import TemporaryDirectory

from pilescope import examples, calling
from pilescope.simulate import simulate
from pilescope.policy import policy_for

ROOT = Path(__file__).resolve().parent


def load_previous(folder):
    spec = importlib.util.spec_from_file_location("pilescope_old", folder/"pilescope/__init__.py")
    package = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = package
    spec.loader.exec_module(package)
    from pilescope_old import calling as old, examples as legacy
    if legacy.SCHEMA != 2:
        raise ValueError("请指定已解压的 PileScope 2.1 根目录")
    return legacy, old


def evaluate(folder, work, encoder, engine, version):
    archive = work/(version+".npz")
    encoder.make(work/"reference.fa", work/"reads.sam", archive, work/"truth.vcf")
    data, x, s = encoder.load(archive)
    rows = data["rows"]
    net = folder/"demo/fusion.pt"
    probs, _ = engine.predict(net, x, s)
    truth = {tuple(t[:4]):t[4] for t in data["truth"]}
    def record(mode, values, cnn, cutoff):
        m = engine.metrics(engine.decide(rows, values, cutoff), truth)
        m.pop("matrix")
        return dict(mode=mode, candidates=len(rows), cnn=cnn, qual=cutoff, **m)
    small=folder/"demo/stats.pt"
    current=version=="v3"
    rules=policy_for(net,small) if current else None
    cutoff=rules["threshold"] if rules else 5
    if current:
        yield record("v3-fusion", probs, len(rows),cutoff)
    routed, _, _ = engine.cascade(rows,x,s,net,small,"cpu",*(() if current else (15,20)))
    count=sum(r["source"]=="fusion" for r in rows)
    if current:
        yield record("v3-fixed5",routed,count,5)
    yield record(version+"-cascade",routed,count,cutoff)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--previous", type=Path, required=True, help="已解压的可信 2.1 目录")
    parser.add_argument("--out", type=Path, default=ROOT/"runs/comparison.csv")
    args = parser.parse_args()
    legacy, old = load_previous(args.previous)
    results = []
    for condition in ("standard","stress","complex"):
        for seed in range(951,956):
            with TemporaryDirectory() as tmp:
                work = Path(tmp)
                simulate(work,400,seed,stress=condition=="stress",complex_loci=condition=="complex")
                for model in [(args.previous,legacy,old,"v21"),(ROOT,examples,calling,"v3")]:
                    for row in evaluate(model[0],work,*model[1:]):
                        results.append(dict(condition=condition,seed=seed,**row))
        for mode in ("v21-cascade","v3-fusion","v3-fixed5","v3-cascade"):
            group = [r for r in results if r["condition"]==condition and r["mode"]==mode]
            f1 = [r["f1"] for r in group]
            print(condition, mode, "F1 mean ± sd", round(mean(f1),6),round(stdev(f1),6),
                  "strict",round(mean(r["genotype_f1"] for r in group),6),
                  "CNN",sum(r["cnn"] for r in group),"/",sum(r["candidates"] for r in group))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open("w", newline="",encoding="utf8") as f:
        writer = csv.DictWriter(f,fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()

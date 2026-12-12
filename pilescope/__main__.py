"""python -m pilescope --help"""
import argparse
from pathlib import Path
from .simulate import simulate
from .examples import make, Criteria
from .model import train
from .calling import call
from .policy import select_policy


def prepare(p, n, seed, stress=False, complex_loci=False):
    simulate(p, n, seed, stress, complex_loci)
    make(p/"reference.fa", p/"reads.sam", p/"examples.npz", p/"truth.vcf")


def datasets(out, quick):
    for i, suffix in enumerate(("", "_noise", "_complex")):
        prepare(out/("policy"+suffix),500//6 if quick else 500,851+i,i==1,i==2)
    for name, count, seed in [("train",3000,101),("valid",600,202),("train_noise",1200,505),
                              ("valid_noise",300,606),("test",600,303),("stress",600,404),
                              ("train_complex",2400,711),("valid_complex",480,712),
                              ("complex",800,713),("calibrate",700,801),("calibrate_noise",350,802),
                              ("calibrate_complex",550,803)]:
        prepare(out/name, count//6 if quick else count, seed, name.endswith("_noise") or name=="stress",
                "complex" in name)


def fit_models(out,epochs,device):
    for mode in ["fusion", "stats"]:
        train(out/"train/examples.npz", out/"valid/examples.npz", out/f"{mode}.pt",
              epochs, mode, device=device, augment=out/"train_noise/examples.npz",
              valid_extra=out/"valid_noise/examples.npz",train_complex=out/"train_complex/examples.npz",
              valid_complex=out/"valid_complex/examples.npz",
              calibrate=[out/f"calibrate{suffix}/examples.npz" for suffix in ("","_noise","_complex")])
    select_policy(out/"fusion.pt",out/"stats.pt",
                  [out/f"policy{s}/examples.npz" for s in ("","_noise","_complex")],device)


def demo(out,epochs,device,quick):
    datasets(out,quick)
    fit_models(out,epochs,device)
    for name in ["test","stress","complex"]:
        call(out/name/"examples.npz", out/"fusion.pt", out/name, compare=out/"stats.pt",
             device=device, small=out/"stats.pt")


def main():
    parser = argparse.ArgumentParser(description="PileScope 双等位小变异实验室")
    subs = parser.add_subparsers(dest="cmd", required=True)
    for name, desc in [
        ("demo","生成模拟数据、训练、校准并评测"), ("simulate","生成模拟 FASTA、SAM 和真值 VCF"),
        ("make","从比对结果提取候选和张量"), ("train","训练及选择检查点"),
        ("call","读取张量并输出 VCF 和离线报告"), ("run","从比对数据直接推理")]:
        p = subs.add_parser(name, help=desc, description=desc)
        p.add_argument("--out", type=Path, required=True, help="make 为 .npz，train 为 .pt，其余为目录")
        if name == "demo":
            p.add_argument("--quick", action="store_true", help="仅用六分之一数据测试流程")
        if name in ("simulate","train"):
            p.add_argument("--seed", type=int, default=42)
        if name == "simulate":
            p.add_argument("--loci", type=int, default=600)
            p.add_argument("--stress", action="store_true")
            p.add_argument("--complex",action="store_true",help="加入 1–50 bp INDEL、重复和邻近噪声")
        if name in ("train","demo"):
            p.add_argument("--epochs", type=int, default=15)
        if name == "train":
            p.add_argument("--train", required=True)
            p.add_argument("--valid", required=True)
            p.add_argument("--augment", help="额外训练数据 NPZ")
            p.add_argument("--valid-extra", help="额外验证数据 NPZ")
            p.add_argument("--train-complex")
            p.add_argument("--valid-complex")
            p.add_argument("--calibrate", nargs="+", help="独立校准集 NPZ，可指定多个")
            p.add_argument("--mode", choices=["fusion","stats"], default="fusion")
        if name in ("make","run"):
            p.add_argument("--ref", required=True)
            p.add_argument("--reads", required=True)
            p.add_argument("--truth", help="单样本 VCF，可省略")
            p.add_argument("--confident-bed", help="仅在 BED 完整覆盖的参考区间训练和评估")
            p.add_argument("--max-indel",type=int,default=50,help="最大插入或缺失长度，1–50 bp")
            for kind in ("snp","indel"):
                p.add_argument(f"--{kind}-count", type=int, default=2, help="最少支持读段数")
                p.add_argument(f"--{kind}-fraction", type=float, default=.08, help="最低支持比例")
        if name == "call":
            p.add_argument("--examples", required=True)
        if name in ("call","run"):
            p.add_argument("--model", required=True)
            p.add_argument("--compare", help="仅统计特征的对照模型")
            p.add_argument("--small-model", help="先用 stats 模型识别高置信候选")
            p.add_argument("--snp-gq", type=float, help="覆盖小模型 SNP 校准门槛")
            p.add_argument("--indel-gq", type=float, help="覆盖小模型 INDEL 校准门槛")
            p.add_argument("--min-qual", type=float, help="覆盖最终 QUAL 门槛，缺少匹配的策略时默认 5")
        if name in ("call","train","run","demo"):
            p.add_argument("--device", choices=["cpu","cuda","auto"], default="cpu")
    a = parser.parse_args()
    try:
        if a.cmd in ("run","make"):
            criteria = Criteria(a.snp_count, a.indel_count, a.snp_fraction, a.indel_fraction,a.max_indel)
        if a.cmd == "simulate":
            simulate(a.out, a.loci, a.seed, a.stress,a.complex)
        elif a.cmd == "demo":
            demo(a.out, a.epochs, a.device, a.quick)
        elif a.cmd == "train":
            train(a.train, a.valid, a.out, a.epochs, a.mode, a.seed, a.device, a.augment, a.valid_extra,
                  a.train_complex,a.valid_complex,a.calibrate)
        elif a.cmd == "make":
            make(a.ref, a.reads, a.out, a.truth, criteria, a.confident_bed)
        else:
            if a.cmd == "run":
                a.examples = a.out/"examples.npz"
                make(a.ref, a.reads, a.examples, a.truth, criteria, a.confident_bed)
            call(a.examples, a.model, a.out, a.min_qual, a.compare, a.device,
                 a.small_model, a.snp_gq, a.indel_gq)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

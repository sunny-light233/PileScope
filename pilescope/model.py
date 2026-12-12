"""Permutation-invariant read encoder and a matched statistics-only ablation."""
import copy
import json
from pathlib import Path
import numpy as np
import torch
from torch import nn
from .examples import load, labels, CHANNELS, FEATURES, WIDTH, SCHEMA, MAX_INDEL


class PileNet(nn.Module):
    def __init__(self, mode="fusion"):
        super().__init__()
        self.mode = mode
        if mode == "fusion":
            self.register_buffer("scale", torch.tensor([4,1,MAX_INDEL,MAX_INDEL,40,60,1,1,1,100,1]).float())
            self.stem = nn.Sequential(nn.Conv2d(len(CHANNELS), 16, (1, 5), padding=(0, 2)),
                                      nn.SiLU())
            self.block = nn.Sequential(nn.Conv2d(16, 16, (1, 3), padding=(0, 1)), nn.SiLU(),
                                       nn.Conv2d(16, 16, (1, 3), padding=(0, 2), dilation=(1, 2)))
            self.gate = nn.Linear(32, 1)
        elif mode != "stats":
            raise ValueError("未知网络模式")
        self.head = nn.Sequential(nn.Linear(len(FEATURES)+(64 if mode=="fusion" else 0), 48),
                                  nn.SiLU(), nn.Dropout(.1), nn.Linear(48, 24), nn.SiLU(),
                                  nn.Linear(24, 3))

    def forward(self, image, stats):
        if self.mode == "fusion":
            x = image.float()/self.scale
            mask = x[:, :, WIDTH//2, -1:]
            h = self.stem(x.permute(0, 3, 1, 2))
            h = torch.nn.functional.silu(h + self.block(h))
            rows = torch.cat([h[:, :, :, WIDTH//2], h.mean(-1)], 1).transpose(1, 2)
            weights = self.gate(rows).masked_fill(mask == 0, -1e6).softmax(1)
            mean = (rows*mask).sum(1)/mask.sum(1).clamp_min(1)
            stats = torch.cat([stats, mean, (rows*weights).sum(1)], 1)
        return self.head(stats)


def setup(seed, device):
    torch.set_num_threads(min(4, torch.get_num_threads()))
    torch.manual_seed(seed)
    return torch.device(("cuda" if torch.cuda.is_available() else "cpu") if device=="auto" else device)


def batch_logits(net, x, s):
    return torch.cat([net(a,b) for a,b in zip(x.split(128), s.split(128))])


def train(trainset, validset, out, epochs=12, mode="fusion", seed=42, device="cpu",
          augment=None, valid_extra=None, train_complex=None, valid_complex=None, calibrate=None):
    groups = [[Path(p).resolve() for p in paths if p] for paths in
              [(trainset, augment, train_complex), (validset, valid_extra, valid_complex)]]
    if epochs < 1 or set(groups[0]) & set(groups[1]):
        raise ValueError("训练轮数应为正，训练集与验证集必须分开")
    if calibrate and set(map(lambda p: Path(p).resolve(),calibrate)) & set(groups[0]+groups[1]):
        raise ValueError("校准集需独立于训练集和验证集")
    dev = setup(seed, device)
    def tensors(path):
        data, x, s = load(path)
        y = labels(data)
        selected = y >= 0
        if not selected.any():
            raise ValueError(f"{path} 没有置信区间内的候选")
        return [torch.as_tensor(a[selected], device=dev) for a in (x, s, y)]

    def combine(paths):
        return [torch.cat(parts) for parts in zip(*(tensors(p) for p in paths))]

    x, s, y = combine(groups[0])
    vx, vs, vy = combine(groups[1])
    if len(y.unique()) < 3:
        raise ValueError("训练集应覆盖三类基因型")
    net = PileNet(mode).to(dev)
    opt = torch.optim.AdamW(net.parameters(), lr=.003 if mode=="fusion" else .008)
    criterion = nn.CrossEntropyLoss()
    history, best = [], float("inf")
    for epoch in range(1, epochs+1):
        net.train()
        total = 0.
        for ids in torch.randperm(len(y), device=dev).split(64):
            opt.zero_grad(set_to_none=True)
            loss = criterion(net(x[ids], s[ids]), y[ids])
            loss.backward()
            nn.utils.clip_grad_norm_(net.parameters(), 3.)
            opt.step()
            total += loss.item()*len(ids)
        net.eval()
        with torch.no_grad():
            logits = batch_logits(net, vx, vs)
            val = criterion(logits, vy).item()
            acc = (logits.argmax(1)==vy).float().mean().item()
        history.append(dict(epoch=epoch, loss=total/len(y), val_loss=val, accuracy=acc))
        if val < best:
            best, best_epoch, state = val, epoch, copy.deepcopy(net.state_dict())
        print(f"{mode} {dev} {epoch:02d}  train={total/len(y):.4f}  val={val:.4f}  acc={acc:.3f}",
              flush=True)
    info = dict(schema=SCHEMA, mode=mode, seed=seed, train_size=len(y), validation_size=len(vy),
                best_epoch=best_epoch, parameters=sum(p.numel() for p in net.parameters()),
                history=history)
    if calibrate:
        from .calibration import fit
        net.load_state_dict(state)
        records = []
        with torch.inference_mode():
            for path in calibrate:
                data, cx, cs = load(path)
                cy = labels(data)
                if not len(cy):
                    continue
                logits = batch_logits(net,torch.as_tensor(cx,device=dev),torch.as_tensor(cs,device=dev))
                records.extend((r,v,int(y)) for r,v,y in zip(data["rows"],logits.cpu().tolist(),cy) if y>=0)
        info["calibration"] = fit(records,mode)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    torch.save(dict(info=info, weights={k: v.cpu() for k,v in state.items()}), out)
    out.with_suffix(".json").write_text(json.dumps(info, indent=2), encoding="utf8")


@torch.inference_mode()
def predict(path, x, s, device="cpu"):
    dev = setup(42, device)
    saved = torch.load(path, map_location="cpu", weights_only=True)
    info = saved["info"]
    if info["schema"] != SCHEMA:
        raise ValueError("模型与数据版本不一致，请使用 3.0 权重或重新训练")
    net = PileNet(info["mode"])
    net.load_state_dict(saved["weights"])
    net.to(dev).eval()
    if not len(x):
        return np.empty((0,3)), info
    # The statistics network has no dependency on images, including on GPU.
    inputs = torch.as_tensor(s, device=dev)
    images = inputs if info["mode"]=="stats" else torch.as_tensor(x, device=dev)
    logits = batch_logits(net, images, inputs)
    temp = info.get("calibration",{}).get("temperature",1.)
    return (logits/temp).softmax(1).cpu().numpy(), info

"""Two-stage routing. Only uncertain candidates reach the convolutional model."""
import numpy as np
from .model import predict
from .calibration import quality, review_reason


def route(rows, probs, snp_gq, indel_gq):
    if not all(0 <= q <= 90 for q in (snp_gq, indel_gq)):
        raise ValueError("小模型 GQ 门槛应在 0 到 90 之间")
    thresholds = np.array([snp_gq if r["kind"] == "SNP" else indel_gq for r in rows])
    gq = quality(probs)
    safe = np.array([not review_reason(r,g) for r,g in zip(rows,probs.argmax(1))],dtype=bool)
    return (gq >= thresholds) & safe, gq


def cascade(rows, x, s, model, small, device, snp_gq=None, indel_gq=None):
    initial, aux = predict(small, x, s, device)
    if aux["mode"] != "stats":
        raise ValueError("第一级需要 stats 模型")
    calibration = aux.get("calibration",{})
    disabled = set()
    def threshold(kind, override, default):
        setting = calibration.get(kind,{})
        if override is not None:
            return override
        if setting.get("fallback"):
            disabled.add(kind)
        return setting.get("gq",default)
    snp_gq = threshold("snp",snp_gq,15)
    indel_gq = threshold("indel",indel_gq,20)
    accept, gq = route(rows, initial, snp_gq, indel_gq)
    for i,r in enumerate(rows):
        kind = "snp" if r["kind"]=="SNP" else "indel"
        if kind in disabled:
            accept[i] = False
        reason = review_reason(r,int(initial[i].argmax()))
        if not reason:
            reason = "uncalibrated" if kind in disabled else "accepted" if accept[i] else "low_gq"
        r.update(source="stats" if accept[i] else "fusion", small_gq=round(float(gq[i]),3),
                 route_reason=reason, small_gt=int(initial[i].argmax()))
    probs = initial.copy()
    refined, info = predict(model, x[~accept], s[~accept], device)
    if info["mode"] != "fusion":
        raise ValueError("第二级需要 fusion 模型")
    probs[~accept] = refined
    info = dict(info,small_calibration=calibration,snp_gq=snp_gq,indel_gq=indel_gq,
                disabled=sorted(disabled))
    return probs, info, initial

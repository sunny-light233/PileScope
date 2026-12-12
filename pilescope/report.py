"""Embed a compact, offline, self-contained evidence viewer."""
import json
from pathlib import Path


def encode_image(image):
    rows = []
    for r in image:
        center = r[len(r)//2]
        if not center[-1]:
            continue
        seq = "".join(" " if not mask else "+" if ins else "-" if d else "NACGT"[base]
                      for base, _, ins, d, *_, mask in r.tolist())
        rows.append([seq, "".join(chr(48+int(q)) for q in r[:,4]), *center[5:8].tolist(),
                     "".join(str(v) for v in r[:,8].tolist()), int(center[9])])
    return rows


def render(path, calls, images, summary, info, vcf):
    assets = Path(__file__).parent/"web"
    payload = dict(rows=[dict(r, reads=encode_image(im)) for r,im in zip(calls,images)],
                   metrics=summary, info=info, vcf=vcf)
    html = (assets/"index.html").read_text(encoding="utf8")
    for name in ("style.css","app.js"):
        html = html.replace("{{"+name+"}}", (assets/name).read_text(encoding="utf8"))
    raw = json.dumps(payload, separators=(",",":"), allow_nan=False).replace("<",r"\u003c")
    path.write_text(html.replace("{{data}}",raw), encoding="utf8")

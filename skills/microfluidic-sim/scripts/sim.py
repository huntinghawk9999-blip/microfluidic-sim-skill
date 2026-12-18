"""미세유체 시뮬레이션 실행기: 파라미터 상태 유지 + 이전 실행과 비교 이미지.

사용:
  python sim.py params                      # 파라미터 목록과 현재값
  python sim.py emu  --set h_um=20 w_um=100  # 모듈 A (D_target_um 주면 역설계 포함)
  python sim.py flow --set dP_Pa=*2          # 모듈 B (*2 = 현재값의 2배, +5 = 5 더하기)
  python sim.py cell --set doubling_h=18     # 비드 내 세포 성장
  python sim.py all                          # A → B → 세포 (비드 직경 연결)
옵션: --reset (상태 초기화), --no-compare, --workdir DIR (기본: 현재 폴더/msim_runs)
"""
import argparse
import datetime
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import DEFAULTS, defaults, fmt  # noqa: E402
import stepemu, flow, cellgrowth  # noqa: E402

MODS = {"emu": stepemu, "flow": flow, "cell": cellgrowth}
GROUP = {"emu": ("A", "A*", "R"), "flow": ("B", "R"), "cell": ("C", "A", "A*", "R")}

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass


def parse_value(k, s, cur):
    s = s.strip()
    if s.lower() in ("none", "null", "-"):
        return None
    if s[0] in "*+/" and cur.get(k) is not None:
        v = float(s[1:])
        return {"*": cur[k] * v, "+": cur[k] + v, "/": cur[k] / v}[s[0]]
    if s.startswith("-") and len(s) > 1 and s[1] == "=":
        return cur[k] - float(s[2:])
    try:
        v = float(s)
        return int(v) if (isinstance(DEFAULTS[k][0], int) or k == "seed") else v
    except ValueError:
        return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("module", choices=["emu", "flow", "cell", "all", "params"])
    ap.add_argument("--set", nargs="*", default=[])
    ap.add_argument("--workdir", default=os.environ.get("MSIM_WORKDIR", str(Path.cwd() / "msim_runs")))
    ap.add_argument("--reset", action="store_true")
    ap.add_argument("--no-compare", action="store_true")
    a = ap.parse_args()
    wd = Path(a.workdir); wd.mkdir(parents=True, exist_ok=True)
    sf = wd / "state.json"
    st = json.loads(sf.read_text(encoding="utf-8")) if sf.exists() and not a.reset else {"overrides": {}, "last": {}}
    cur = defaults(); cur.update(st["overrides"])
    changed = []
    for item in a.set:
        if "=" not in item:
            sys.exit(f"형식 오류: {item} (key=value)")
        k, v = item.split("=", 1)
        if k not in DEFAULTS:
            sys.exit(f"알 수 없는 파라미터: {k} — 'python sim.py params'로 목록 확인")
        old = cur[k]; cur[k] = parse_value(k, v, cur); st["overrides"][k] = cur[k]
        changed.append(f"{k}: {fmt(old)} → {fmt(cur[k])}")
    if a.module == "params":
        print("| 키 | 현재값 | 단위 | 모듈 | 설명 |\n|---|---|---|---|---|")
        for k, (dv, u, g, d) in DEFAULTS.items():
            mark = " ✎" if k in st["overrides"] else ""
            print(f"| {k} | {fmt(cur[k])}{mark} | {u} | {g} | {d} |")
        sf.write_text(json.dumps(st, ensure_ascii=False, indent=1), encoding="utf-8")
        return
    seed_auto = cur.get("seed") is None
    if seed_auto:
        import numpy as np
        cur["seed"] = int(np.random.SeedSequence().entropy % (2**31))
    mods = ["emu", "flow", "cell"] if a.module == "all" else [a.module]
    out = wd / (datetime.datetime.now().strftime("%Y%m%d-%H%M%S") + "_" + a.module)
    out.mkdir(parents=True, exist_ok=True)
    md = [f"# 시뮬레이션 결과 ({a.module})", ""]
    if changed:
        md += ["**이번에 바꾼 값:** " + "; ".join(changed), ""]
    defaulted = [k for k in DEFAULTS if k not in st["overrides"] and DEFAULTS[k][2] in sum((GROUP[m] for m in mods), ())
                 and DEFAULTS[k][0] is not None and not DEFAULTS[k][2].endswith("*")]
    if defaulted:
        md += ["**기본값으로 채운 항목:** " + ", ".join(f"{k}={fmt(cur[k])}{DEFAULTS[k][1]}" for k in defaulted), ""]
    md += [f"**난수 시드:** {cur['seed']} " + (f"(자동으로 정함 — 같은 결과를 다시 보려면 `seed={cur['seed']}`)"
           if seed_auto else "(지정값 — 같은 시드면 같은 결과)"), ""]
    images = []
    for m in mods:
        mod = MODS[m]
        res = mod.compute(cur)
        pp = st["last"].get(m)
        if pp is not None:
            pp = {**defaults(), **pp}
        keys = [k for k in DEFAULTS if DEFAULTS[k][2] in GROUP[m]]
        diff = pp is not None and any(pp.get(k) != cur.get(k) for k in keys if not (seed_auto and k == "seed"))
        prev = (pp, mod.compute(pp)) if diff and not a.no_compare else None
        images += mod.plot(cur, res, prev, out)
        rows = mod.summary(cur, res)
        prows = dict((r[0], r[1]) for r in mod.summary(pp, prev[1])) if prev else {}
        md.append("## " + {"emu": "모듈 A — Step emulsification", "flow": "모듈 B — 정수압 간질유동", "cell": "비드 내 세포 성장"}[m])
        md += ["| 항목 | " + ("이전 | " if prev else "") + "현재 | 단위 |", "|---|" + ("---|" if prev else "") + "---|---|"]
        for lab, v, u in rows:
            md.append(f"| {lab} | " + (f"{fmt(prows.get(lab))} | " if prev else "") + f"**{fmt(v)}** | {u} |")
        for w in res.get("warnings", []):
            md.append(f"- ⚠ {w}")
        md.append("")
        st["last"][m] = {k: cur[k] for k in DEFAULTS}
    md += ["## 이미지"] + [f"- {p}" for p in images]
    text = "\n".join(md)
    (out / "summary.md").write_text(text, encoding="utf-8")
    sf.write_text(json.dumps(st, ensure_ascii=False, indent=1), encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()

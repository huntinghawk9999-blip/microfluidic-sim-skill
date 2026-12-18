"""모듈 A: Step emulsification 액적/비드 크기 예측·영역 판별·역설계 (반경험 스케일링 모델)."""
import numpy as np
from matplotlib.patches import Rectangle, Circle
from common import plt, fmt, rng_for


def _base(p):
    h, w = p["h_um"] * 1e-6, p["w_um"] * 1e-6
    hs, ws = min(h, w), max(h, w)
    mu_d, mu_c, g = p["mu_d_mPas"] * 1e-3, p["mu_c_mPas"] * 1e-3, p["gamma_mNm"] * 1e-3
    lam = mu_d / mu_c
    ca_crit = p["Ca_crit_ref"] * lam ** (-p["Ca_crit_n"])
    R = 12 * mu_d * p["L_um"] * 1e-6 / (ws * hs**3 * (1 - 0.63 * hs / ws))  # 노즐 1개 유체저항
    Pcap = 2 * g * (1 / h + 1 / w)  # 분산상이 노즐로 진입하는 모세관 압력
    return dict(h=h, w=w, mu_d=mu_d, mu_c=mu_c, g=g, lam=lam, ca_crit=ca_crit, R=R, Pcap=Pcap)


def d_over_h(ca, b, p):
    x = np.asarray(ca, float) / b["ca_crit"]
    base = p["k0"] * (1 + p["k_lambda"] * np.log10(1 + b["lam"]))
    drip = base * (1 + p["k_Ca"] * x**2)
    blow = base * (1 + p["k_Ca"]) * p["blowup"] * np.sqrt(np.maximum(x, 1))
    return np.where(x < 1, drip, blow)


def cv_pct(ca, b, p):
    x = np.asarray(ca, float) / b["ca_crit"]
    return np.where(x < 1, p["cv_base"] + 8 * x**4, 25.0)


def ca_of(qper, b):
    return b["mu_d"] * qper / (b["w"] * b["h"]) / b["g"]


def qper_of(ca, b):
    return ca * b["g"] / b["mu_d"] * b["w"] * b["h"]


def compute(p):
    b = _base(p)
    N = int(p["N"])
    warn = []
    if p.get("dP_mbar") is not None:
        dP = p["dP_mbar"] * 100
        qper = max(dP - b["Pcap"], 0) / b["R"]
        mode = "압력 구동"
        if qper == 0:
            warn.append("구동 압력이 모세관 진입 압력보다 낮아 액적이 생기지 않음")
    else:
        qper = p["Qd_mLh"] * 1e-6 / 3600 / N
        dP = b["Pcap"] + qper * b["R"]
        mode = "유량 구동"
    ca = ca_of(qper, b)
    x = ca / b["ca_crit"]
    D = float(d_over_h(ca, b, p)) * b["h"]
    Df = D * (1 - p["shrink"])
    V = np.pi / 6 * D**3
    f = qper / V if V > 0 else 0.0
    regime = "Dripping (안정)" if x < 0.7 else ("Dripping (경계 근접)" if x < 1 else "Blow-up/Jetting (불안정)")
    Bo = abs(p["rho_d"] - p["rho_c"]) * 9.81 * D**2 / b["g"]
    if p["w_um"] < p["h_um"]:
        warn.append("노즐 폭이 높이보다 작음 — 높이 h가 작은 쪽이어야 크기 예측이 맞음")
    if p["Hstep_um"] * 1e-6 < 1.2 * D:
        warn.append(f"단차 깊이({fmt(p['Hstep_um'])} µm)가 액적 직경의 1.2배 미만 — 액적이 눌려 크기·분리가 불안정할 수 있음")
    if 0.7 <= x < 1:
        warn.append("임계 Ca의 70% 이상 — 유량이 조금만 늘어도 blow-up 위험")
    if x >= 1:
        warn.append("임계 Ca 초과 — 큰 액적이 섞여 단분산성이 깨짐. 유량/압력을 낮추세요")
    res = dict(mode=mode, qper=qper, Qtot_mLh=qper * N * 3.6e9, dP_mbar=dP / 100, Pcap_mbar=b["Pcap"] / 100,
               Ca=ca, Ca_crit=b["ca_crit"], lam=b["lam"], x=x, D_um=D * 1e6, Df_um=Df * 1e6, cv=float(cv_pct(ca, b, p)),
               f_nozzle=f, f_total=f * N, regime=regime, Bo=Bo, warnings=warn, b=b)
    if int(p.get("mc_n") or 0) > 0 and qper > 0:
        rng = rng_for(p, 1)
        n = int(p["mc_n"])
        qs = qper * np.clip(1 + p["q_noise"] * rng.standard_normal(n), 0.01, None)
        cas = ca_of(qs, b)
        Ds = d_over_h(cas, b, p) * b["h"] * (1 + cv_pct(cas, b, p) / 100 * rng.standard_normal(n))
        Ds = Ds[Ds > 0] * (1 - p["shrink"]) * 1e6
        res["mc"] = dict(D=Ds, mean=float(Ds.mean()), cv=float(Ds.std() / Ds.mean() * 100),
                         p5=float(np.percentile(Ds, 5)), p95=float(np.percentile(Ds, 95)),
                         blow=float((cas >= b["ca_crit"]).mean() * 100))
    if p.get("D_target_um"):
        res["inverse"] = inverse(p, b)
    return res


def inverse(p, b):
    Dt = p["D_target_um"] * 1e-6 / (1 - p["shrink"])  # 고화 전 액적 목표
    k = float(d_over_h(0.4 * b["ca_crit"], b, p))  # 운전점: 임계 Ca의 40%
    h = Dt / k
    w = p["aspect_design"] * h
    N = int(p["N"])
    bb = dict(b, h=h, w=w)
    q_lo, q_hi = qper_of(0.1 * b["ca_crit"], bb), qper_of(0.7 * b["ca_crit"], bb)
    R = 12 * b["mu_d"] * p["L_um"] * 1e-6 / (w * h**3 * (1 - 0.63 * h / w))
    Pcap = 2 * b["g"] * (1 / h + 1 / w)
    sh = 1 - p["shrink"]
    lo = float(d_over_h(0, b, p)) * b["h"] * 1e6 * sh
    hi = float(d_over_h(0.999 * b["ca_crit"], b, p)) * b["h"] * 1e6 * sh
    return dict(h_um=h * 1e6, w_um=w * 1e6, Hstep_min_um=1.5 * Dt * 1e6,
                Q_lo_mLh=q_lo * N * 3.6e9, Q_hi_mLh=q_hi * N * 3.6e9,
                dP_lo_mbar=(Pcap + q_lo * R) / 100, dP_hi_mbar=(Pcap + q_hi * R) / 100,
                f_hi=q_hi * N / (np.pi / 6 * Dt**3), cur_lo=lo, cur_hi=hi,
                feasible_now=lo <= p["D_target_um"] <= hi)


def summary(p, r):
    rows = [("구동 방식", r["mode"], ""), ("총 유량", r["Qtot_mLh"], "mL/h"), ("필요/인가 압력", r["dP_mbar"], "mbar"),
            ("모세관 진입 압력", r["Pcap_mbar"], "mbar"), ("점도비 λ", r["lam"], "-"), ("Ca (분산상)", r["Ca"], "-"),
            ("임계 Ca", r["Ca_crit"], "-"), ("Ca/임계", r["x"], "-"), ("유동 영역", r["regime"], ""),
            ("액적 직경", r["D_um"], "µm"), ("최종 비드 직경", r["Df_um"], "µm"), ("예상 CV", r["cv"], "%"),
            ("노즐당 생성 빈도", r["f_nozzle"], "Hz"), ("총 생성 속도", r["f_total"], "개/s"), ("Bond 수", r["Bo"], "-")]
    if "mc" in r:
        m = r["mc"]
        rows += [("[난수] 표본 수", len(m["D"]), "개"), ("[난수] 표본 평균 직경", m["mean"], "µm"),
                 ("[난수] 표본 CV", m["cv"], "%"), ("[난수] 5–95% 범위", f"{fmt(m['p5'])}–{fmt(m['p95'])}", "µm"),
                 ("[난수] blow-up 액적 비율", m["blow"], "%")]
    if "inverse" in r:
        i = r["inverse"]
        rows += [("[역설계] 권장 h", i["h_um"], "µm"), ("[역설계] 권장 w", i["w_um"], "µm"),
                 ("[역설계] 최소 단차 깊이", i["Hstep_min_um"], "µm"),
                 ("[역설계] 안정 유량 범위", f"{fmt(i['Q_lo_mLh'])}–{fmt(i['Q_hi_mLh'])}", "mL/h"),
                 ("[역설계] 압력 범위", f"{fmt(i['dP_lo_mbar'])}–{fmt(i['dP_hi_mbar'])}", "mbar"),
                 ("[역설계] 최대 생성 속도", i["f_hi"], "개/s"),
                 ("[역설계] 현재 h로 가능한 범위", f"{fmt(i['cur_lo'])}–{fmt(i['cur_hi'])}", "µm"),
                 ("[역설계] 현재 h로 달성 가능", i["feasible_now"], "")]
    return rows


def _schematic(a, p, r):
    h, Hs, D = p["h_um"], p["Hstep_um"], r["D_um"]
    Ls = max(1.5 * D, 3 * h, 0.6 * Hs)
    a.add_patch(Rectangle((-Ls, 0), Ls, Hs - h, color="#9e9e9e"))
    a.add_patch(Rectangle((-Ls, Hs - h), Ls, h, color="#6fa8dc"))
    a.add_patch(Rectangle((0, 0), Ls * 1.6, Hs, color="#fbe5a6"))
    a.plot([-Ls, Ls * 1.6], [Hs, Hs], "k", lw=2)
    a.plot([-Ls, 0, 0, Ls * 1.6], [Hs - h, Hs - h, 0, 0], "k", lw=1.5)
    a.add_patch(Circle((D / 2 + 0.05 * D, Hs - D / 2), D / 2, color="#3d85c6", alpha=0.85))
    a.annotate("", (-0.15 * Ls, Hs), (-0.15 * Ls, Hs - h), arrowprops=dict(arrowstyle="<->"))
    a.text(-0.17 * Ls, Hs - h / 2, f"h={fmt(h)} µm ", ha="right", va="center")
    a.annotate("", (1.5 * Ls, 0), (1.5 * Ls, Hs), arrowprops=dict(arrowstyle="<->"))
    a.text(1.48 * Ls, Hs / 2, f"H_step\n={fmt(Hs)} µm", ha="right", va="center")
    a.text(D / 2, Hs - D - 0.04 * Hs, f"D={fmt(D)} µm", ha="center", va="top", color="#0b3d91")
    a.text(-Ls * 0.95, (Hs - h) / 2, "기판", color="w")
    a.text(Ls * 0.8, 0.1 * Hs, "연속상", color="#8a6d00")
    a.set_xlim(-Ls, Ls * 1.6)
    a.set_ylim(-0.05 * Hs, max(Hs, D) * 1.08)
    a.set_aspect("equal")
    a.set_xlabel("µm")
    a.set_title(f"측면 개략도 (실제 비율) · w={fmt(p['w_um'])} µm, N={int(p['N'])}")


def plot(p, r, prev, out):
    fig, ax = plt.subplots(2, 2, figsize=(13, 9.5))
    _schematic(ax[0, 0], p, r)
    b, N = r["b"], int(p["N"])
    sets = [(p, r, "C0", "-", "현재")] + ([(prev[0], prev[1], "gray", "--", "이전")] if prev else [])
    # D vs Q
    a = ax[0, 1]
    for pp, rr, col, ls, lab in sets:
        bb = rr["b"]
        ca = np.logspace(np.log10(bb["ca_crit"]) - 3, np.log10(bb["ca_crit"]) + 1, 400)
        Q = qper_of(ca, bb) * int(pp["N"]) * 3.6e9
        a.semilogx(Q, d_over_h(ca, bb, pp) * bb["h"] * 1e6 * (1 - pp["shrink"]), color=col, ls=ls, lw=2, label=f"{lab} 설정")
        a.plot(rr["Qtot_mLh"], rr["Df_um"], "o", color="C3" if lab == "현재" else "gray", ms=9)
    Qc = qper_of(b["ca_crit"], b) * N * 3.6e9
    a.axvspan(a.get_xlim()[0], Qc, color="g", alpha=0.07)
    a.axvspan(Qc, a.get_xlim()[1], color="r", alpha=0.07)
    a.axvline(Qc, color="r", ls=":", label=f"임계 유량 {fmt(Qc)} mL/h")
    if p.get("D_target_um"):
        a.axhline(p["D_target_um"], color="purple", ls="-.", label=f"목표 {fmt(p['D_target_um'])} µm")
    a.set_xlabel("총 분산상 유량 (mL/h)")
    a.set_ylabel("최종 비드 직경 (µm)")
    a.set_title("유량에 따른 비드 직경 (초록=Dripping, 빨강=Blow-up)")
    a.legend(fontsize=8)
    a.grid(alpha=0.3, which="both")
    # regime map
    a = ax[1, 0]
    lam = np.logspace(-2, 3, 200)
    cc = p["Ca_crit_ref"] * lam ** (-p["Ca_crit_n"])
    a.loglog(lam, cc, "r", lw=2, label="임계 Ca")
    a.fill_between(lam, 1e-6, cc, color="g", alpha=0.12)
    a.fill_between(lam, cc, 10, color="r", alpha=0.12)
    a.text(0.02, 1e-5, "Dripping (단분산)", color="darkgreen")
    a.text(0.02, 2, "Blow-up / Jetting", color="darkred")
    for pp, rr, col, ls, lab in sets:
        a.plot(rr["lam"], max(rr["Ca"], 1.1e-6), "o" if lab == "현재" else "s", color="C3" if lab == "현재" else "gray",
               ms=10, label=f"{lab} (λ={fmt(rr['lam'])}, Ca={fmt(rr['Ca'])})")
    a.set_ylim(1e-6, 10)
    a.set_xlabel("점도비 λ = μd/μc")
    a.set_ylabel("Ca = μd·U/γ")
    a.set_title("유동 영역도 (Regime map)")
    a.legend(fontsize=8, loc="lower right")
    a.grid(alpha=0.3, which="both")
    # distribution
    a = ax[1, 1]
    if "mc" in r:
        a.hist(r["mc"]["D"], bins=60, density=True, color="C0", alpha=0.3,
               label=f"난수 표본 {len(r['mc']['D'])}개 (seed {p.get('seed')})")
    for pp, rr, col, ls, lab in sets:
        m, s = rr["Df_um"], max(rr["Df_um"] * rr["cv"] / 100, 1e-6)
        xs = np.linspace(m - 4 * s, m + 4 * s, 300)
        a.plot(xs, np.exp(-0.5 * ((xs - m) / s) ** 2) / (s * np.sqrt(2 * np.pi)), color=col, ls=ls, lw=2,
               label=f"{lab}: {fmt(m)} µm, CV {fmt(rr['cv'])}%")
    if p.get("D_target_um"):
        a.axvline(p["D_target_um"], color="purple", ls="-.", label="목표")
    a.set_xlabel("최종 비드 직경 (µm)")
    a.set_ylabel("확률 밀도")
    a.set_title("예상 크기 분포 (선 = 정규 근사, 막대 = 난수 표본)")
    a.legend(fontsize=8)
    fig.suptitle(f"Step emulsification — {r['regime']}", fontsize=14)
    fig.tight_layout()
    path = out / "A_step_emulsification.png"
    fig.savefig(path)
    plt.close(fig)
    return [path]

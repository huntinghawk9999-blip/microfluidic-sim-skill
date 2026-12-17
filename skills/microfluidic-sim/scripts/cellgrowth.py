"""모듈 C(세포): 구형 비드 내부 산소 반응-확산 + 산소 제한 로지스틱 성장 + 괴사."""
import numpy as np
from scipy.linalg import solve_banded
from common import plt, fmt, trapz


def _o2(rho, r, dr, p, c0=None):
    D, q, Km, cs = p["D_O2"], p["qO2"], p["Km_mM"], p["cO2_mM"]
    n = len(r)
    c = np.full(n, cs) if c0 is None else c0.copy()
    i = np.arange(1, n - 1)
    for _ in range(60):
        a = q * rho / (Km + np.maximum(c, 0))
        ab = np.zeros((3, n)); rhs = np.zeros(n)
        ab[1, 0] = -6 * D / dr**2 - a[0]; ab[0, 1] = 6 * D / dr**2
        ab[1, i] = -2 * D / dr**2 - a[i]
        ab[0, i + 1] = D / dr**2 + D / (r[i] * dr)
        ab[2, i - 1] = D / dr**2 - D / (r[i] * dr)
        ab[1, n - 1] = 1.0; rhs[n - 1] = cs
        cn = solve_banded((1, 1), ab, rhs)
        done = np.max(np.abs(cn - c)) < 1e-7 * cs
        c = cn
        if done:
            break
    return np.maximum(c, 0)


def d_crit_um(rho, p):
    """0차 소비 근사: 중심 산소가 괴사 임계에 닿는 최대 비드 직경."""
    return 2 * np.sqrt(6 * p["D_O2"] * (p["cO2_mM"] - p["cnec_mM"]) / (p["qO2"] * np.asarray(rho))) * 1e6


def compute(p):
    Db, src = p["bead_D_um"], "입력값"
    if Db is None:
        import stepemu
        Db, src = stepemu.compute(p)["Df_um"], "모듈 A 예측"
    R = Db / 2 * 1e-6
    n = 61
    r = np.linspace(0, R, n); dr = r[1]
    rho0, rmax = p["seed_per_mL"] * 1e6, p["rhomax_per_mL"] * 1e6
    g, kd = np.log(2) / (p["doubling_h"] * 3600), p["death_per_h"] / 3600
    T = p["t_end_h"] * 3600
    nt = int(np.ceil(T / min(360.0, p["doubling_h"] * 36)))
    dt = T / nt
    snap = max(1, nt // 200)
    rho, c = np.full(n, rho0), None
    w = 4 * np.pi * r**2
    ts, rhos, cs, tot = [], [], [], []
    t_nec = None
    for k in range(nt + 1):
        c = _o2(rho, r, dr, p, c)
        dead = c < p["cnec_mM"]
        if t_nec is None and dead.any():
            t_nec = k * dt / 3600
        if k % snap == 0 or k == nt:
            ts.append(k * dt / 3600); rhos.append(rho.copy()); cs.append(c.copy()); tot.append(trapz(w * rho, r))
        if k == nt:
            break
        rate = g * (1 - rho / rmax) * c / (p["Kg_mM"] + c) - kd * dead
        rho = np.maximum(rho * (1 + dt * rate), 0)
    V = 4 / 3 * np.pi * R**3
    ts = np.array(ts)
    ref = V * rmax / (1 + (rmax / rho0 - 1) * np.exp(-g * ts * 3600))
    r_nec = float(r[dead].max() * 1e6) if dead.any() else 0.0
    lam0 = V * rho0
    warn = []
    if lam0 < 10:
        warn.append(f"비드당 평균 초기 세포 {lam0:.2g}개 — 포아송 분포라 빈 비드 {np.exp(-lam0)*100:.0f}%, 1개짜리 비드 {lam0*np.exp(-lam0)*100:.0f}%. "
                    "세포 수가 적으면 연속 밀도 모델은 평균 경향만 보여줌. 시딩 밀도를 올리거나 비드를 키우는 것을 검토")
    return dict(D_um=Db, src=src, r=r, ts=ts, rhos=np.array(rhos), cs=np.array(cs), tot=np.array(tot), ref=ref,
                N0=V * rho0, Nend=tot[-1], fold=tot[-1] / (V * rho0), cmin=float(c.min()), r_nec=r_nec,
                nec_frac=(r_nec / (R * 1e6)) ** 3 if r_nec else 0.0, t_nec=t_nec,
                Dc_seed=float(d_crit_um(rho0, p)), Dc_max=float(d_crit_um(rmax, p)),
                Dc_end=float(d_crit_um(max(tot[-1] / V, rho0), p)), warnings=warn,
                empty=float(np.exp(-lam0)))


def summary(p, r):
    return [("비드 직경", f"{fmt(r['D_um'])} ({r['src']})", "µm"), ("초기 세포 수/비드", r["N0"], "개"),
            ("최종 세포 수/비드", r["Nend"], "개"), ("증식 배수", r["fold"], "배"), ("빈 비드 비율 (포아송)", r["empty"] * 100, "%"),
            ("중심 최저 산소", r["cmin"], "mM"), ("괴사 시작 시점", r["t_nec"] if r["t_nec"] is not None else "없음", "h"),
            ("최종 괴사 코어 반지름", r["r_nec"], "µm"), ("괴사 부피 비율", r["nec_frac"] * 100, "%"),
            ("괴사 없는 최대 직경 (초기 밀도)", r["Dc_seed"], "µm"), ("괴사 없는 최대 직경 (최대 밀도)", r["Dc_max"], "µm")]


def _disk(a, fig, r, prof, title, cmap, label, vmin=None, vmax=None):
    R = r[-1] * 1e6
    g = np.linspace(-R, R, 241)
    XX, YY = np.meshgrid(g, g)
    rr = np.hypot(XX, YY)
    Z = np.ma.masked_where(rr > R, np.interp(rr, r * 1e6, prof))
    im = a.pcolormesh(g, g, Z, cmap=cmap, shading="auto", vmin=vmin, vmax=vmax)
    fig.colorbar(im, ax=a, label=label)
    a.set_aspect("equal"); a.set_title(title); a.set_xlabel("µm")


def plot(p, r, prev, out):
    fig, ax = plt.subplots(2, 3, figsize=(18, 10.5))
    sets = [(p, r, "C0", "-", "현재")] + ([(prev[0], prev[1], "gray", "--", "이전")] if prev else [])
    a = ax[0, 0]
    for pp, rr, col, ls, lab in sets:
        a.semilogy(rr["ts"], rr["tot"], color=col, ls=ls, lw=2, label=f"{lab} (D={fmt(rr['D_um'])} µm)")
    a.semilogy(r["ts"], r["ref"], "C2:", label="산소 제한 없을 때 (로지스틱)")
    if r["t_nec"] is not None:
        a.axvline(r["t_nec"], color="k", ls=":", label=f"괴사 시작 {fmt(r['t_nec'])} h")
    a.set_xlabel("시간 (h)"); a.set_ylabel("비드당 세포 수"); a.set_title("세포 성장 곡선"); a.legend(fontsize=8); a.grid(alpha=0.3, which="both")
    a = ax[0, 1]
    Rum = r["r"][-1] * 1e6
    im = a.imshow((r["rhos"] / 1e6).T, origin="lower", aspect="auto", cmap="viridis",
                  extent=[r["ts"][0], r["ts"][-1], 0, Rum])
    fig.colorbar(im, ax=a, label="세포 밀도 (cells/mL)")
    if (r["cs"] < p["cnec_mM"]).any():
        a.contour(r["ts"], r["r"] * 1e6, r["cs"].T, levels=[p["cnec_mM"]], colors="w", linewidths=1.5)
    a.set_xlabel("시간 (h)"); a.set_ylabel("중심으로부터 거리 (µm)"); a.set_title("반지름별 세포 밀도 변화 (흰선 = 괴사 경계)")
    a = ax[0, 2]
    for f, st in zip([0, 0.33, 0.66, 1.0], ["-", "-", "-", "-"]):
        k = int(round(f * (len(r["ts"]) - 1)))
        a.plot(r["r"] * 1e6, r["cs"][k], lw=2, label=f"{fmt(r['ts'][k])} h")
    if prev:
        a.plot(prev[1]["r"] * 1e6, prev[1]["cs"][-1], "k--", label="이전 최종")
    a.axhline(p["cnec_mM"], color="r", ls=":", label="괴사 임계")
    a.axhline(0.01, color="orange", ls=":", label="저산소 (~1% O₂)")
    a.set_xlabel("중심으로부터 거리 (µm)"); a.set_ylabel("산소 (mM)"); a.set_title("산소 농도 분포"); a.legend(fontsize=8); a.grid(alpha=0.3)
    _disk(ax[1, 0], fig, r["r"], r["rhos"][-1] / 1e6, f"최종 세포 밀도 단면 ({fmt(r['ts'][-1])} h)", "viridis", "cells/mL", 0, None)
    _disk(ax[1, 1], fig, r["r"], r["cs"][-1], "최종 산소 농도 단면", "inferno", "mM", 0, p["cO2_mM"])
    a = ax[1, 2]
    rho = np.logspace(np.log10(p["seed_per_mL"]) - 0.5, np.log10(p["rhomax_per_mL"]) + 0.5, 200)
    Dc = d_crit_um(rho * 1e6, p)
    a.loglog(rho, Dc, "k", lw=2, label="괴사 임계 직경")
    a.fill_between(rho, 1, Dc, color="g", alpha=0.1); a.fill_between(rho, Dc, 1e5, color="r", alpha=0.1)
    for pp, rr, col, ls, lab in sets:
        V = np.pi / 6 * (rr["D_um"] * 1e-6) ** 3
        a.plot([pp["seed_per_mL"], rr["Nend"] / V / 1e6], [rr["D_um"]] * 2, "o-" if lab == "현재" else "s--",
               color="C3" if lab == "현재" else "gray", label=f"{lab}: 초기→최종 밀도")
    a.set_ylim(min(Dc.min() / 3, r["D_um"] / 2), max(Dc.max() * 3, r["D_um"] * 2))
    a.set_xlabel("세포 밀도 (cells/mL)"); a.set_ylabel("비드 직경 (µm)")
    a.set_title("괴사 코어 판정 (빨강 영역 = 중심 괴사)"); a.legend(fontsize=8); a.grid(alpha=0.3, which="both")
    fig.suptitle(f"비드 내 세포 성장 — D {fmt(r['D_um'])} µm, {fmt(p['t_end_h'])} h 후 {fmt(r['fold'])}배", fontsize=14)
    fig.tight_layout()
    path = out / "C_cell_growth.png"
    fig.savefig(path)
    plt.close(fig)
    return [path]

"""모듈 B: 정수압 구동 3채널(외곽 채널 + 필러 + 겔 챔버) 2D 깊이평균 Darcy/Hele-Shaw 유동."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from matplotlib.patches import Rectangle
from common import plt, fmt, rng_for


def _harm(a, b):
    return 2 * a * b / (a + b)


def compute(p):
    cw, gw, pd, pg, Lc = p["ch_w_um"], p["gel_w_um"], p["pillar_d_um"], p["pillar_gap_um"], p["chamber_len_um"]
    dx = min(pd, pg) / p["grid_res"]
    margin = max(0.5 * cw, 2 * (pd + pg))
    Lx, Ly = Lc + 2 * margin, 2 * cw + 2 * pd + gw
    nx, ny = int(round(Lx / dx)), int(round(Ly / dx))
    if nx * ny > 400_000:
        raise SystemExit(f"격자가 너무 큼({nx}x{ny}). grid_res를 낮추세요.")
    x, y = (np.arange(nx) + 0.5) * dx, (np.arange(ny) + 0.5) * dx
    X, Y = np.meshgrid(x, y)
    mu = p["mu_m_mPas"] * 1e-3
    Kch = (p["chip_h_um"] * 1e-6) ** 2 / 12 / mu
    Kgel = p["k_gel_m2"] / mu
    Ks = Kgel * 1e-9
    K = np.full((ny, nx), Ks)
    bot, top = Y < cw, Y > Ly - cw
    K[bot | top] = Kch
    inx = (X > margin) & (X < margin + Lc)
    gel = inx & (Y >= cw + pd) & (Y <= Ly - cw - pd)
    K[gel] = Kgel
    band = inx & (((Y >= cw) & (Y < cw + pd)) | ((Y > Ly - cw - pd) & (Y <= Ly - cw)))
    pitch = pd + pg
    gap = band & (((X - margin) % pitch) >= pd)
    K[gap] = Kgel
    if (p.get("k_het") or 0) > 0:
        from scipy.ndimage import gaussian_filter
        fld = gaussian_filter(rng_for(p, 2).standard_normal((ny, nx)), max(p["k_corr_um"] / dx, 0.5))
        fld = fld / (fld.std() + 1e-30) * p["k_het"]
        mk = gel | gap
        K[mk] = Kgel * np.exp(fld[mk] - p["k_het"] ** 2 / 2)  # 평균 투과도는 유지
    # 조립: div(K grad p) = 0, 채널 양 끝(저장소) Dirichlet
    n = nx * ny
    idx = np.arange(n).reshape(ny, nx)
    Tx, Ty = _harm(K[:, :-1], K[:, 1:]), _harm(K[:-1, :], K[1:, :])
    i1 = np.r_[idx[:, :-1].ravel(), idx[:-1, :].ravel()]
    i2 = np.r_[idx[:, 1:].ravel(), idx[1:, :].ravel()]
    T = np.r_[Tx.ravel(), Ty.ravel()]
    diag = np.bincount(i1, T, n) + np.bincount(i2, T, n)
    A = sparse.coo_matrix((np.r_[-T, -T], (np.r_[i1, i2], np.r_[i2, i1])), shape=(n, n)).tocsr() + sparse.diags(diag)
    dmask, dval = np.zeros((ny, nx), bool), np.zeros((ny, nx))
    for j in (0, nx - 1):
        dmask[top[:, j], j] = True
        dval[top[:, j], j] = p["dP_Pa"]
        dmask[bot[:, j], j] = True
    dm = dmask.ravel()
    A = sparse.diags((~dm).astype(float)) @ A + sparse.diags(dm.astype(float))
    s = A.diagonal()
    A = sparse.diags(1 / s) @ A
    P = spsolve(A.tocsc(), dval.ravel() * dm / s).reshape(ny, nx)
    dxm = dx * 1e-6
    qx, qy = -Tx * (P[:, 1:] - P[:, :-1]) / dxm, -Ty * (P[1:, :] - P[:-1, :]) / dxm
    ux, uy = np.zeros_like(P), np.zeros_like(P)
    ux[:, :-1] += qx / 2; ux[:, 1:] += qx / 2
    uy[:-1, :] += qy / 2; uy[1:, :] += qy / 2
    sp = np.hypot(ux, uy) * 1e6  # µm/s
    core = gel & (X > margin + 0.1 * Lc) & (X < margin + 0.9 * Lc)
    um = float(sp[core].mean())
    ug = float(sp[gap].max()) if gap.any() else 0.0
    u_an = Kgel * p["dP_Pa"] / (gw * 1e-6) * 1e6
    Qgel = float(np.abs(uy[core]).mean()) * Lc * 1e-6 * p["chip_h_um"] * 1e-6 * 3.6e15  # m³/s → nL/h
    D_O2 = p.get("D_O2", 2e-9)
    return dict(x=x, y=y, X=X, Y=Y, P=P, ux=ux, uy=uy, sp=sp, solid=(K == Ks), gel=gel, gap=gap, core=core,
                margin=margin, Ly=Ly, pitch=pitch, dx=dx, nx=nx, ny=ny,
                u_mean=um, u_cv=float(sp[core].std() / um * 100), u_gap_max=ug, u_an=u_an,
                Q_nLh=Qgel, head_mm=p["dP_Pa"] / (p["rho_m"] * 9.81) * 1e3,
                Pe=um * 1e-6 * gw * 1e-6 / D_O2,
                tau_dyn=mu * um * 1e-6 / np.sqrt(p["k_gel_m2"]) * 10)


def summary(p, r):
    return [("정수압 차", p["dP_Pa"], "Pa"), ("필요 수위 차", r["head_mm"], "mm"),
            ("겔 내 평균 유속", r["u_mean"], "µm/s"), ("겔 내 유속 균일도 CV", r["u_cv"], "%"),
            ("1D Darcy 추정 유속", r["u_an"], "µm/s"), ("필러 틈 최대 유속", r["u_gap_max"], "µm/s"),
            ("겔 통과 유량", r["Q_nLh"], "nL/h"), ("산소 Péclet 수", r["Pe"], "-"),
            ("세포 전단응력 추정", r["tau_dyn"], "dyn/cm²"),
            ("겔 불균일도 k_het", f"{fmt(p['k_het'])}" + (f" (seed {p.get('seed')})" if (p.get("k_het") or 0) > 0 else " (균일)"), ""), ("격자", f"{r['nx']}×{r['ny']} (Δ={fmt(r['dx'])} µm)", "")]


def plot(p, r, prev, out):
    fig = plt.figure(figsize=(16, 11))
    gs = fig.add_gridspec(2, 2)
    x, y = r["x"], r["y"]
    a = fig.add_subplot(gs[0, 0])
    a.set_facecolor("#cfcfcf")
    im = a.pcolormesh(x, y, np.ma.masked_where(r["solid"], r["P"]), cmap="turbo", vmin=0, vmax=p["dP_Pa"], shading="auto")
    fig.colorbar(im, ax=a, label="압력 (Pa)")
    a.set_aspect("equal"); a.set_title("압력 분포 (회색 = 벽·필러)"); a.set_xlabel("µm"); a.set_ylabel("µm")
    a = fig.add_subplot(gs[0, 1])
    a.set_facecolor("#cfcfcf")
    vmax = 3 * r["u_mean"]
    im = a.pcolormesh(x, y, np.ma.masked_where(r["solid"], r["sp"]), cmap="turbo", vmin=0, vmax=vmax, shading="auto")
    fig.colorbar(im, ax=a, label="유속 (µm/s)", extend="max")
    a.streamplot(x, y, r["ux"], r["uy"], color="k", linewidth=0.4, density=1.6, arrowsize=0.5)
    m, pitch, cw, pd = r["margin"], r["pitch"], p["ch_w_um"], p["pillar_d_um"]
    xr, yr = (m - pitch, m + 4 * pitch), (cw - 1.5 * pitch, cw + pd + 2.5 * pitch)
    a.add_patch(Rectangle((xr[0], yr[0]), xr[1] - xr[0], yr[1] - yr[0], fill=False, ec="w", lw=1.5))
    a.set_xlim(x[0], x[-1]); a.set_ylim(y[0], y[-1])
    a.set_aspect("equal"); a.set_title("유속 + 유선 (채널은 색 범위 밖 = 빨강)"); a.set_xlabel("µm")
    a = fig.add_subplot(gs[1, 0])
    a.set_facecolor("#cfcfcf")
    sx, sy = (x >= xr[0]) & (x <= xr[1]), (y >= yr[0]) & (y <= yr[1])
    sub = np.ix_(sy, sx)
    im = a.pcolormesh(x[sx], y[sy], np.ma.masked_where(r["solid"][sub], r["sp"][sub]), cmap="turbo",
                      vmin=0.5 * r["u_mean"], vmax=1.5 * r["u_mean"], shading="auto")
    fig.colorbar(im, ax=a, label="유속 (µm/s)", extend="both")
    st = max(1, int(p["grid_res"] // 2))
    U, V = r["ux"][sub][::st, ::st], r["uy"][sub][::st, ::st]
    nrm = np.hypot(U, V) + 1e-30
    a.quiver(x[sx][::st], y[sy][::st], U / nrm, V / nrm, color="k", scale=40, width=0.002)
    a.set_aspect("equal"); a.set_title("필러 부근 확대 (흰 사각형 영역)"); a.set_xlabel("µm")
    a = fig.add_subplot(gs[1, 1])
    for pp, rr, col, ls, lab in [(p, r, "C0", "-", "현재")] + ([(prev[0], prev[1], "gray", "--", "이전")] if prev else []):
        jy = np.argmin(abs(rr["y"] - rr["Ly"] / 2))
        a.plot(rr["x"] - rr["margin"], rr["sp"][jy], color=col, ls=ls, lw=2, label=f"{lab}: 평균 {fmt(rr['u_mean'])} µm/s")
    a.set_xlim(-0.05 * p["chamber_len_um"], 1.05 * p["chamber_len_um"])
    a.set_ylim(0, 2 * r["u_mean"] if not prev else 2 * max(r["u_mean"], prev[1]["u_mean"]))
    a.set_xlabel("챔버 길이 방향 위치 (µm)"); a.set_ylabel("유속 (µm/s)")
    a.set_title("겔 중심선 유속 (균일도)"); a.grid(alpha=0.3); a.legend()
    fig.suptitle(f"정수압 구동 간질유동 — ΔP {fmt(p['dP_Pa'])} Pa, 겔 평균 {fmt(r['u_mean'])} µm/s", fontsize=14)
    fig.tight_layout()
    path = out / "B_flow.png"
    fig.savefig(path)
    plt.close(fig)
    return [path]

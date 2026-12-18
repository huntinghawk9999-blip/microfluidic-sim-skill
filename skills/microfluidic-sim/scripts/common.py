"""공통: 기본 파라미터, 한글 폰트, 숫자 포맷."""
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager, rcParams  # noqa: E402

for _f in ["Malgun Gothic", "AppleGothic", "NanumGothic", "Noto Sans CJK KR"]:
    if any(x.name == _f for x in font_manager.fontManager.ttflist):
        rcParams["font.family"] = ["DejaVu Sans", _f]
        break
rcParams["axes.unicode_minus"] = False
rcParams["mathtext.fontset"] = "dejavusans"
import logging  # noqa: E402
logging.getLogger("matplotlib.mathtext").setLevel(logging.ERROR)
rcParams["figure.dpi"] = 110

# key: (기본값, 단위, 모듈, 설명)
DEFAULTS = {
    # ---- 모듈 A: Step emulsification ----
    "h_um": (20.0, "µm", "A", "노즐(테라스) 높이 h — 액적 크기를 주로 결정"),
    "w_um": (80.0, "µm", "A", "노즐 폭 w"),
    "L_um": (300.0, "µm", "A", "테라스(노즐) 길이 L"),
    "Hstep_um": (200.0, "µm", "A", "단차 아래 깊은 챔버 높이 H_step"),
    "N": (100, "개", "A", "병렬 노즐 수"),
    "mu_d_mPas": (5.0, "mPa·s", "A", "분산상 점도 (예: 5% GelMA 전구체 ~5)"),
    "mu_c_mPas": (1.24, "mPa·s", "A", "연속상 점도 (HFE-7500 1.24, 미네랄오일 ~30)"),
    "gamma_mNm": (5.0, "mN/m", "A", "계면장력 (불소오일+계면활성제 ~2–5)"),
    "rho_d": (1000.0, "kg/m³", "A", "분산상 밀도"),
    "rho_c": (1614.0, "kg/m³", "A", "연속상 밀도 (HFE-7500)"),
    "shrink": (0.0, "비율", "A", "고화 후 선형 수축률 (0.1 = 직경 10% 감소, 음수 = 팽윤)"),
    "Qd_mLh": (1.0, "mL/h", "A", "분산상 총 유량 (dP_mbar를 주면 무시)"),
    "dP_mbar": (None, "mbar", "A", "분산상 구동 압력 (설정 시 압력 구동 모드)"),
    "D_target_um": (None, "µm", "A", "목표 최종 비드 직경 (설정 시 역설계 수행)"),
    "aspect_design": (4.0, "-", "A", "역설계 때 쓰는 노즐 종횡비 w/h"),
    "k0": (3.0, "-", "A*", "[보정계수] 저유량 극한 D/h"),
    "k_lambda": (0.15, "-", "A*", "[보정계수] 점도비 영향"),
    "k_Ca": (0.3, "-", "A*", "[보정계수] Ca 증가에 따른 직경 증가"),
    "Ca_crit_ref": (0.03, "-", "A*", "[보정계수] 점도비 1에서 임계 Ca"),
    "Ca_crit_n": (0.5, "-", "A*", "[보정계수] 임계 Ca ∝ λ^-n"),
    "blowup": (2.5, "-", "A*", "[보정계수] blow-up 시 직경 배율"),
    "cv_base": (2.0, "%", "A*", "[보정계수] 안정 영역 기본 CV"),
    "q_noise": (0.02, "비율", "A", "몬테카를로: 유량 흔들림 표준편차 (0.02 = ±2%)"),
    # ---- 모듈 B: 정수압 구동 3채널 칩 ----
    "dP_Pa": (20.0, "Pa", "B", "양쪽 외곽 채널 정수압 차 (20 Pa ≈ 물 2 mm)"),
    "ch_w_um": (500.0, "µm", "B", "외곽 채널 폭"),
    "gel_w_um": (1000.0, "µm", "B", "중앙 겔 챔버 폭"),
    "chamber_len_um": (3000.0, "µm", "B", "중앙 챔버 길이"),
    "pillar_d_um": (100.0, "µm", "B", "마이크로필러 크기"),
    "pillar_gap_um": (100.0, "µm", "B", "필러 간격"),
    "chip_h_um": (100.0, "µm", "B", "채널 높이"),
    "k_gel_m2": (1e-13, "m²", "B", "하이드로겔 Darcy 투과도 (콜라겐 2–3 mg/mL ~1e-13)"),
    "mu_m_mPas": (0.78, "mPa·s", "B", "배지 점도 (37 °C)"),
    "rho_m": (1000.0, "kg/m³", "B", "배지 밀도"),
    "grid_res": (5, "칸", "B", "필러 한 변당 격자 수 (정밀도)"),
    "k_het": (0.0, "-", "B", "겔 투과도 불균일도 (ln k 표준편차, 0 = 균일, 0.5 = 꽤 불균일)"),
    "k_corr_um": (100.0, "µm", "B", "불균일 무늬 크기 (상관 길이)"),
    # ---- 모듈 C(세포): 비드 내부 세포 성장 ----
    "bead_D_um": (None, "µm", "C", "비드 직경 (없으면 모듈 A 예측값 사용)"),
    "seed_per_mL": (1e6, "cells/mL", "C", "초기 세포 밀도"),
    "rhomax_per_mL": (1e8, "cells/mL", "C", "최대(포화) 세포 밀도"),
    "doubling_h": (24.0, "h", "C", "배가 시간"),
    "t_end_h": (168.0, "h", "C", "배양 시간"),
    "cO2_mM": (0.2, "mM", "C", "비드 표면 산소 농도 (대기 포화 배지 ~0.2)"),
    "D_O2": (2e-9, "m²/s", "C", "겔 내 산소 확산계수"),
    "qO2": (4e-17, "mol/cell/s", "C", "세포당 최대 산소 소비율"),
    "Km_mM": (0.001, "mM", "C", "산소 소비 Michaelis 상수"),
    "Kg_mM": (0.01, "mM", "C", "성장 반포화 산소 농도"),
    "cnec_mM": (0.001, "mM", "C", "괴사 임계 산소 농도"),
    "death_per_h": (0.05, "1/h", "C", "괴사 영역 사멸 속도"),
    # ---- 난수 ----
    "seed": (None, "-", "R", "난수 시드 (비우면 매번 새로 정해 결과에 표시. 같은 시드 = 같은 결과)"),
    "mc_n": (1000, "개", "R", "몬테카를로 표본 수 (비드 개수, 0 = 난수 계산 끄기)"),
}


def defaults():
    return {k: v[0] for k, v in DEFAULTS.items()}


def fmt(v):
    if v is None:
        return "-"
    if isinstance(v, (bool, np.bool_)):
        return "예" if v else "아니오"
    if isinstance(v, str):
        return v
    if isinstance(v, (int, np.integer)):
        return f"{int(v):,}"
    v = float(v)
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-2:
        return f"{v:.3g}"
    if a >= 100:
        return f"{v:,.0f}"
    return f"{v:.3g}"


def rng_for(p, tag):
    """모듈별로 독립이면서 시드가 같으면 늘 같은 난수열."""
    s = p.get("seed")
    return np.random.default_rng([int(s), tag]) if s is not None else np.random.default_rng()


def trapz(y, x):
    f = getattr(np, "trapezoid", None) or np.trapz
    return float(f(y, x))

# microfluidic-sim — Claude Code 스킬

미세유체 **Step emulsification 비드 제조**, **정수압 구동 간질유동**, **비드 내부 세포 성장**을 파라미터만 말하면 계산하고 그림으로 그려 주는 Claude Code 플러그인입니다.

| 모듈 | 계산 | 그림 |
|---|---|---|
| A. Step emulsification | 비드 직경·CV, 모세관 수와 Dripping/Blow-up 판별, 처리량, 필요 압력, **목표 직경 → 노즐 h·w·유량 역설계** | 측면 개략도, 유량–직경 곡선, 영역도, 크기 분포 |
| B. 정수압 3채널 칩 | 외곽 채널–필러–하이드로겔 2D Darcy/Hele-Shaw 유동, 겔 내 유속·균일도·Péclet 수·전단응력 | 압력 맵, 유속+유선, 필러 확대, 중심선 유속 |
| C. 비드 내 세포 성장 | 산소 반응-확산 + 로지스틱 성장 + 괴사, 괴사 임계 직경, 포아송 세포 봉입 | 성장 곡선, 반지름–시간 밀도 지도, 산소 분포, 단면 맵 |

바꾼 값만 말하면 이전 실행 상태를 유지한 채 **이전/현재 비교 표와 비교 그림**을 만듭니다.

**난수와 시드**

- 무엇에 쓰나: 유량 흔들림에 따른 비드 크기 표본, 비드마다 다른 세포 수와 성장(포아송 봉입 + 확률적 분열·사멸), 고르지 않은 하이드로겔(`k_het`)을 난수로 시뮬레이션합니다.
- 재현: `seed=42`처럼 시드를 주면 언제 돌려도 같은 결과가 나옵니다.
- 시드를 안 주면: 실행할 때마다 새로 정하고 결과에 적어 둡니다.
- 끄기: `mc_n=0`

## 설치

**한 줄 설치 스크립트** (파이썬 라이브러리 + 플러그인을 한 번에 설치하고 사용법을 출력):

Windows PowerShell
```
irm https://raw.githubusercontent.com/huntinghawk9999-blip/microfluidic-sim-skill/main/install.ps1 | iex
```

macOS / Linux
```
curl -fsSL https://raw.githubusercontent.com/huntinghawk9999-blip/microfluidic-sim-skill/main/install.sh | bash
```

또는 Claude Code 안에서 직접:

```
/plugin marketplace add huntinghawk9999-blip/microfluidic-sim-skill
/plugin install microfluidic-sim@microfluidic-sim
```

파이썬 3.10+와 라이브러리가 필요합니다.

```
pip install numpy scipy matplotlib
```

## 사용

```
/microfluidic-sim:msim 노즐 높이 20 µm, 폭 100 µm, 분산상 점도 10 mPa·s, 목표 비드 80 µm
/microfluidic-sim:msim 여기서 유량을 2배로 올리면?
/microfluidic-sim:msim flow 정수압 40 Pa, 겔 투과도 5e-14
/microfluidic-sim:msim cell 비드 200 µm, 시딩 1e7 cells/mL, 배가시간 18 h
```

명령어 없이 "step emulsification 비드 크기 계산해줘"처럼 말해도 스킬이 자동으로 쓰입니다.

엔진만 직접 실행할 수도 있습니다.

```
python skills/microfluidic-sim/scripts/sim.py params
python skills/microfluidic-sim/scripts/sim.py all --set h_um=20 w_um=100 D_target_um=80
python skills/microfluidic-sim/scripts/sim.py flow --set dP_Pa=*2
```

결과는 실행한 폴더의 `msim_runs/`에 쌓입니다(`summary.md` + PNG).

## 주의

- 모듈 A의 크기 예측 계수(D ≈ 3h, 임계 Ca 등)는 문헌 범위에 맞춘 **반경험 기본값**입니다. 실측 직경 몇 개로 `k0`, `Ca_crit_ref`를 보정해서 쓰세요.
- 모듈 B는 깊이평균 2D 근사, 세포 모듈은 산소 단일 제한 모델입니다. 식과 한계는 [`skills/microfluidic-sim/references/models.md`](skills/microfluidic-sim/references/models.md)에 있습니다.
- 설계 검토용 추정 도구이며 실험이나 정밀 CFD를 대신하지 않습니다.

## 라이선스

MIT

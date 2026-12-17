#!/usr/bin/env bash
# microfluidic-sim 설치 (macOS / Linux)
# 실행: curl -fsSL https://raw.githubusercontent.com/huntinghawk9999-blip/microfluidic-sim-skill/main/install.sh | bash
set -e
PY=$(command -v python3 || command -v python || true)
[ -z "$PY" ] && { echo "Python 3.10 이상이 필요합니다: https://www.python.org/downloads/"; exit 1; }
command -v claude >/dev/null || { echo "Claude Code가 필요합니다: https://code.claude.com"; exit 1; }
echo "[1/3] 파이썬 라이브러리 설치 (numpy, scipy, matplotlib)"
"$PY" -m pip install --quiet --upgrade numpy scipy matplotlib || "$PY" -m pip install --quiet --user --upgrade numpy scipy matplotlib
echo "[2/3] 마켓플레이스 등록"
claude plugin marketplace add huntinghawk9999-blip/microfluidic-sim-skill
echo "[3/3] 플러그인 설치"
claude plugin install microfluidic-sim@microfluidic-sim
echo "설치 완료. Claude Code를 새로 시작하세요."
cat <<'EOF'
사용 방법 (Claude Code 안에서 입력)
  /microfluidic-sim:msim 노즐 높이 20 µm, 폭 100 µm, 분산상 점도 10 mPa·s, 목표 비드 80 µm
  /microfluidic-sim:msim 여기서 유량을 2배로 올리면?
  /microfluidic-sim:msim flow 정수압 40 Pa, 겔 투과도 5e-14 m²
  /microfluidic-sim:msim cell 비드 200 µm, 시딩 1e7 cells/mL, 배가시간 18 h
  /microfluidic-sim:msim params        (파라미터 목록과 기본값)
  명령어 없이 "step emulsification 비드 크기 계산해줘"라고 말해도 됩니다.
  결과는 작업 폴더의 msim_runs/ 에 표(summary.md)와 그림(PNG)으로 저장됩니다.

삭제: claude plugin uninstall microfluidic-sim@microfluidic-sim
EOF

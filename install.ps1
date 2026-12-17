# microfluidic-sim 설치 (Windows PowerShell)
# 실행: irm https://raw.githubusercontent.com/huntinghawk9999-blip/microfluidic-sim-skill/main/install.ps1 | iex
$ErrorActionPreference = "Stop"
$py = Get-Command python -ErrorAction SilentlyContinue
if (-not $py) { $py = Get-Command py -ErrorAction SilentlyContinue }
if (-not $py) { throw "Python 3.10 이상이 필요합니다: https://www.python.org/downloads/" }
if (-not (Get-Command claude -ErrorAction SilentlyContinue)) { throw "Claude Code가 필요합니다: https://code.claude.com" }
Write-Host "[1/3] 파이썬 라이브러리 설치 (numpy, scipy, matplotlib)"
& $py.Source -m pip install --quiet --upgrade numpy scipy matplotlib
Write-Host "[2/3] 마켓플레이스 등록"
claude plugin marketplace add huntinghawk9999-blip/microfluidic-sim-skill
Write-Host "[3/3] 플러그인 설치"
claude plugin install microfluidic-sim@microfluidic-sim
Write-Host "설치 완료. Claude Code를 새로 시작하세요."
Write-Host @"
사용 방법 (Claude Code 안에서 입력)
  /microfluidic-sim:msim 노즐 높이 20 µm, 폭 100 µm, 분산상 점도 10 mPa·s, 목표 비드 80 µm
  /microfluidic-sim:msim 여기서 유량을 2배로 올리면?
  /microfluidic-sim:msim flow 정수압 40 Pa, 겔 투과도 5e-14 m²
  /microfluidic-sim:msim cell 비드 200 µm, 시딩 1e7 cells/mL, 배가시간 18 h
  /microfluidic-sim:msim params        (파라미터 목록과 기본값)
  명령어 없이 "step emulsification 비드 크기 계산해줘"라고 말해도 됩니다.
  결과는 작업 폴더의 msim_runs/ 에 표(summary.md)와 그림(PNG)으로 저장됩니다.

삭제: claude plugin uninstall microfluidic-sim@microfluidic-sim
"@

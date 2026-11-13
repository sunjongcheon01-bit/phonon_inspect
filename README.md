# phonon_inspect

피코초 레이저 초음파(pump-probe, GHz–THz 포논) 검사 시뮬레이터. 기존 SAM 시뮬레이터(주파수 영역·각스펙트럼·Backus 유효매질)와는 별개 코드이고 방식도 다릅니다. 이 시뮬레이터는 **시간 영역 3D 탄성파 FDTD**를 복셀 구조 위에서 직접 풉니다. 같은 엔진으로 가로 평균한 **1D 유효매질** 계산도 함께 돌려서, 두 결과의 차이로 홀 배열에 의한 산란 효과가 얼마나 큰지 봅니다.

## 흐름

```
Cell Stack Studio 프로젝트(.json) ──node studio/studio2vox.mjs──► *.vox.json ─┐
optic_RCWA_inspect model_*.json ────────────────────────────────────────────┼─► phonon (Python) ─► ΔR(t), u_s(t), η(z,t), 그림
```

- `studio/studio2vox.mjs`: Studio 프로젝트를 빌드해 복셀로 바꿉니다.
  - 빌드는 optic_RCWA_inspect에 복사된 Studio 공정 엔진(`web/geom/studio.js`, `build.js`, `defects.js`)과 manifold-3d WASM을 **import만 해서** 씁니다. 그래서 Studio에서 보는 것과 같은 형상이 나옵니다.
  - 결함 케이스(`--case`)와 변수 덮어쓰기(`--set K=10,U=2`)를 지원합니다.
  - 광학 저장소 경로는 환경변수 `OPTIC_REPO`로 바꿀 수 있습니다.
  - W×D 영역 전체를 주기 슈퍼셀로 씁니다. 영역은 주기의 정수배여야 합니다.
- `phonon/structure.py`: 복셀 파일을 읽습니다. 광학 모델 JSON은 직사각 주기셀로 재샘플링하며, 육각 격자는 a × √3a 셀로 바꿉니다.
- `phonon/materials.py`: 재료 표입니다. 밀도, vL, vT, 광열 응력 계수 γ=3Bβ, n+ik(400/800 nm), dn/dη가 들어 있습니다.
  - **γ와 dn/dη는 대략값입니다.** RCWA 광학 자체는 정확하지만, 이 두 값 때문에 ΔR/R의 절대 크기는 아직 대략값입니다.
- `phonon/fdtd.py`: 엇갈린 격자(velocity-stress) 2차 FDTD입니다.
  - 경계: 가로는 주기 경계, 위는 공기(자유표면, 열린 홀 포함), 아래는 기판을 늘린 뒤 흡수층.
  - 음원: 펌프 흡수에서 생긴 순간 열응력입니다.
  - **음향 감쇠:** Kelvin–Voigt 점성 모델을 써서 α(f) = α₁₀₀·(f/100 GHz)²로 감쇠합니다.
    - 재료별 α₁₀₀은 `materials.py`에 있습니다.
    - SiO₂(2e5 /m)는 Devos 등의 2008년 측정값에서 가져왔습니다.
    - poly(5e5 /m), SiN(4e5 /m), 금속(3e5 /m)은 추정값입니다.
    - `atten` 배율(기본 1, 0이면 무손실)로 불확실성 범위를 묶어 볼 수 있습니다.
    - 1D SiO₂에서 25–150 GHz 감쇠가 설정값과 1–3% 안에서 일치하는 것을 확인했습니다.
- `phonon/optics_rcwa.py`: 기본 광학 모델(`--optics rcwa`)입니다.
  - 복셀 격자를 그대로 RCWA 스택으로 바꿉니다. 같은 z면이 이어진 구간 하나가 한 층이 됩니다.
  - optic_RCWA_inspect의 Python 엔진(`engine/aos`)을 import만 해서 풉니다. 수직 입사, s·p 평균이고 광학 DB(실측 n, k)를 씁니다.
  - **펌프:** 흡수 밀도 q = k0·Im(ε)·|E|². 막 간섭(정재파), 홀 안에서의 감쇠, 측벽 흡수가 들어갑니다. 차단 직경보다 작은 홀에서는 빛이 아래로 내려가지 못합니다.
  - **프로브:** 상반성(Born) 감도를 씁니다.
    - 반사 진폭 변화: Δr = (i k0/2)(1/A)∫Δε E·E dV
    - 반사율 변화: ΔR/R = 2 Re(Δr/r)
    - Δε는 두 가지에서 옵니다. 변형에 의한 광탄성 변화와, 수평 계면의 이동(u_z: 표면, 막 계면, 홀 바닥)입니다. 계면 이동은 Johnson의 shifting-boundary 형태로 계산합니다.
  - **검증** (`tests/test_optics_rcwa.py`, RCWA 재계산과 비교):
    - 체적 Δε: 0.1%
    - 매립 계면 이동: 3%
    - 홀 바닥 계면 이동: 20% (모서리 특이점)
    - 흡수 합: 1−R−T와 일치
  - `--optics simple`을 주면 v1 모델(컬럼마다 Beer–Lambert, 가로 평균 Born)을 씁니다.
- `scripts/run_pair.py`: 정상과 결함 구조를 각각 3D와 1D로 계산하고, 그림 한 장(`out/<tag>.png`)과 `npz` 파일을 저장합니다.

## 실행

```bash
node studio/studio2vox.mjs --project studio/projects/stairfree_OP.json --out out/sf_OP_K10.vox.json
node studio/studio2vox.mjs --project studio/projects/stairfree_OP.json --set U=2 --out out/sf_OP_K10_U2.vox.json
python scripts/run_pair.py out/sf_OP_K10.vox.json out/sf_OP_K10_U2.vox.json --tag OP_K10
python scripts/run_pair.py A.json B.json --model --h 5 --tag x      # 광학 모델 JSON 두 개
```

- `studio/projects/stairfree_{OP,ON}.json`은 30쌍 35/35 nm 스택, 캡 50 nm, 100 nm 홀, 160 nm 피치 구조입니다.
  - 변수 `K`: 착지 쌍.
  - 변수 `U`: 미식각 막 수. `U=2`가 1쌍 미식각입니다.
  - 이 파일은 Studio에서도 그대로 열립니다.
- 필요 환경: Node ≥ 22, Python 3 + numpy + matplotlib.
- 계산 시간: 160 nm 셀, dx 5 nm, 깊이 약 2.5 µm에서 3D가 스텝당 약 0.12 s 걸립니다. 800 ps(약 2900스텝)면 약 6분입니다. 1D는 1초 이내입니다.

## 한계 (v1)

- 격자 5 nm라서 약 100–150 GHz까지만 정확합니다(파장의 1/10 이상 해상도 필요). 더 높은 주파수는 dx를 줄여야 하고, 그러면 계산량이 dx⁻⁴ 비율로 늘어납니다.
- RCWA 광학에 빠진 것:
  - 측벽 이동(u_x, u_y)
  - 광탄성 텐서의 이방성. 지금은 Δε를 η_zz에 비례하는 스칼라로 둡니다.
- 펌프 흡수 맵을 RCWA로 계산하는 비용: 행마다 장을 계산하므로 160 nm 셀, 515행 기준 약 1분입니다.
- 주기 단위셀 계산은 "모든 홀이 같은 결함"인 경우입니다. 홀 하나의 결함은 N×N 슈퍼셀(Studio `NX`, `NY`와 결함 케이스)로 계산해야 하고, 신호는 대략 1/N²로 줄어듭니다.
- Si·poly의 전자 변형 퍼텐셜에 의한 발생, 열 확산, 음향 감쇠는 들어 있지 않습니다.

# 3-SAT 문제 해결을 위한 알고리즘 비교

* **Repository URL:** [https://github.com/kwondohyeon1120/C-1/tree/main/SIT_AlgorithmProject_1-2](https://www.google.com/search?q=https%3A%2F%2Fgithub.com%2Fkwondohyeon1120%2FC-1%2Ftree%2Fmain%2FSIT_AlgorithmProject_1-2)

| 알고리즘 | 탐색 패러다임 | 핵심 메커니즘 | 이론적 시간 / 쿼리 복잡도 | 공간 복잡도 | 완전성 | 
| ----- | ----- | ----- | ----- | ----- | ----- | 
| **DPLL** | 고전 결정론적 백트래킹 | 단위 전파(Unit Propagation) + 순수 리터럴 제거 | 최악 $O(2^n)$ | $O(n+m)$ | **Complete** ($100\%$) | 
| **WalkSAT** | 고전 확률적 지역 탐색 | 불만족 절 선택 + `break-count` 최소화 & 노이즈($p$) | $O(\text{flips} \times m)$ | $O(n+m)$ | **Incomplete** | 
| **Grover** | 양자 진폭 증폭 탐색 | 가역 Phase Oracle($U_f$) + 확산 연산자($U_s$) | 쿼리 $O(\sqrt{2^n})$  *(시뮬레이션* $O(2^{n+m})$*)* | $n+m$ 큐비트  *(시뮬레이션* $O(2^{n+m})$*)* | **Probabilistic** | 

## 2. 디렉터리 구조

```
SIT_AlgorithmProject_1-2/
├── data/
│   └── unique_sat_benchmark.json      # 유일해(M=1) 보장 3-SAT 고정 벤치마크 데이터셋 (n=3~6, 각 30개)
├── results/
│   ├── exp1_raw_results.csv           # 실험 1 전체 인스턴스(120개 × 3알고리즘) 원시 측정 데이터
│   ├── exp1_summary.csv               # 실험 1 변수 크기(n) 및 알고리즘별 평균·표준편차 요약표
│   ├── exp2a_walksat_noise.csv        # 실험 2-A WalkSAT 노이즈 확률(p) 민감도 측정 결과
│   ├── exp2b_grover_overrotation.csv  # 실험 2-B Grover 해 개수(M) 및 반복 횟수(R) 과회전 측정 결과
│   ├── fig1_search_operations.png     # [그림 1] 변수 수(n)에 따른 핵심 탐색 연산 수 비교 그래프
│   ├── fig2_execution_time.png        # [그림 2] 변수 수(n)에 따른 실제 CPU 실행 시간(로그 스케일) 비교
│   ├── fig3_success_rate.png          # [그림 3] 알고리즘별 해 도출 성공률(%) 비교 막대 그래프
│   └── fig4_sensitivity_analysis.png  # [그림 4] WalkSAT 노이즈 민감도(좌) 및 Grover 과회전 곡선(우)
├── generate_dataset.py                # Unique-SAT(M=1) 벤치마크 데이터셋 생성 및 전수 검증 스크립트
├── run_experiment1.py                 # [실험 1] 확장성 비교(n=3~6) 실행 및 CSV·그래프 3종 생성
├── run_experiment2.py                 # [실험 2] 파라미터 민감도 및 과회전 분석 실행 및 그래프 생성
└── README.md                          # 프로젝트 소개 및 실험 재현 가이드

```

## 3. 실행 환경 설정 (Installation)

Python 3.9 이상 환경에서 아래 명령어를 실행하여 필요한 라이브러리를 설치합니다.

```
# 저장소 클론 및 프로젝트 디렉터리 이동
git clone https://github.com/kwondohyeon1120/C-1.git
cd C-1/SIT_AlgorithmProject_1-2

# 필수 패키지 설치
pip install qiskit qiskit-aer numpy pandas matplotlib

```

## 4. 실험 재현 방법 (How to Run)

모든 실험은 난수 시드(`seed=42`)와 고정 데이터셋을 기반으로 설계되어, 아래 순서대로 실행하면 보고서에 수록된 CSV 수치와 그래프를 동일하게 재현할 수 있습니다.

### ① Unique-SAT($M=1$) 벤치마크 데이터셋 생성

해의 개수($M$) 변화로 인한 Grover 알고리즘의 과회전 변수를 통제하기 위해, 정확히 $1$개의 해만 존재하는 3-SAT 인스턴스($n \in \{3, 4, 5, 6\}$, 크기별 $30$개, 총 $120$개)를 생성하고 $n+m \le 22$ 큐비트 한계 내에서 검증합니다.

```
python generate_dataset.py

```

* **출력:** `data/unique_sat_benchmark.json` *(이미 저장소에 포함되어 있으므로 생략 가능)*

### ② 실험 1 실행: 문제 규모($n=3 \sim 6$) 확장에 따른 성능 비교

`data/unique_sat_benchmark.json`을 불러와 DPLL, WalkSAT, Qiskit Grover(`shots=1024`)의 **핵심 탐색 연산 수**, **실제 CPU 실행 시간(`ms`)**, 해 도출 성공률(`%`)을 측정합니다.

```
python run_experiment1.py

```

* **출력 파일:** `results/exp1_raw_results.csv`, `results/exp1_summary.csv`, `results/fig1_search_operations.png`, `results/fig2_execution_time.png`, `results/fig3_success_rate.png`

### ③ 실험 2 실행: 확률적 파라미터 민감도 및 과회전 분석

$n=5$ 환경에서 WalkSAT의 노이즈 확률($p \in [0.00, 1.00]$) 변화에 따른 수렴 효율과, 해 개수($M \in \{1, 2, 4\}$) 및 반복 횟수($R \in [0, 8]$) 변화에 따른 Grover 알고리즘의 과회전(Over-rotation) 현상을 측정합니다.

```
python run_experiment2.py

```

* **출력 파일:** `results/exp2a_walksat_noise.csv`, `results/exp2b_grover_overrotation.csv`, `results/fig4_sensitivity_analysis.png`

## 5. 주요 실험 결과 요약

1. **쿼리 복잡도 우위 vs. 고전 시뮬레이션 시간 역전 (실험 1):**

   * **핵심 탐색 연산 수:** Grover의 기댓값 오라클 호출 수는 $2.11 \to 6.02$회($n=3 \to 6$)로 이론 곡선 $\frac{\pi}{4}\sqrt{2^n}$과 일치하며 가장 완만하게 증가했습니다.

   * **실제 CPU 실행 시간:** 연산 수와 반대로 고전 CPU가 $2^{n+m}$ 차원의 상태 벡터 행렬 연산을 수행해야 하므로, Grover의 실행 시간은 $n=6$에서 약 $9,842\text{ ms}$까지 급증하여 DPLL($0.27\text{ ms}$) 및 WalkSAT($1.72\text{ ms}$)보다 느려지는 역전 현상이 나타났습니다.

2. **탐색-활용 균형과 과회전 취약성 (실험 2):**

   * **WalkSAT:** 순수 탐욕 탐색($p=0.00$)에서는 지역 최적해 정체로 성공률이 $88.0\%$까지 하락했으나, $p = 0.30 \sim 0.80$ 구간에서 $100.0\%$ 성공률과 최소 평균 Flip($7.7 \sim 9.0$회)을 달성했습니다.

   * **Grover:** 해의 개수 $M$을 모른 채 $M=1$ 기준 최적 반복 횟수($R=4$)를 $M=4$ 인스턴스에 적용할 경우, 상태 벡터가 정답 축을 지나 과회전(Over-rotation)하면서 관측 성공률이 $1.2\%$까지 급락했습니다.
import json
import math
import random
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit_aer import AerSimulator


# ==============================================================================
# 0. 공통 유틸리티 및 Unique-SAT(M=1) 데이터셋 로더/생성기
# ==============================================================================
def eval_clause_bits(clause: List[int], bits: List[int]) -> bool:
    """1-indexed 변수 리스트 bits([x1, ..., xn])가 절(clause)을 만족하는지 검사"""
    for lit in clause:
        val = bits[abs(lit) - 1]
        if (lit > 0 and val == 1) or (lit < 0 and val == 0):
            return True
    return False


def verify_solution(clauses: List[List[int]], bits: List[int]) -> bool:
    """전체 3-SAT 논리식 만족 여부 검증"""
    return all(eval_clause_bits(c, bits) for c in clauses)


def eval_clause_mask(clause: List[int], state: int) -> bool:
    """정수 비트마스크(state)가 절을 만족하는지 검사 (데이터셋 생성용)"""
    for lit in clause:
        bit_val = (state >> (abs(lit) - 1)) & 1
        if (lit > 0 and bit_val == 1) or (lit < 0 and bit_val == 0):
            return True
    return False


def generate_unique_3sat_instance(
    num_vars: int, max_clauses: int, rng: random.Random
) -> Dict[str, Any]:
    """유일해(M=1) 보장 3-SAT 인스턴스 생성"""
    num_states = 1 << num_vars
    while True:
        target_state = rng.randrange(num_states)
        clauses: List[List[int]] = []
        seen: set[Tuple[int, ...]] = set()
        survivors = list(range(num_states))

        while len(survivors) > 1 and len(clauses) <= max_clauses:
            chosen_vars = sorted(rng.sample(range(1, num_vars + 1), 3))
            clause = [v * rng.choice([-1, 1]) for v in chosen_vars]
            if not eval_clause_mask(clause, target_state):
                idx = rng.randrange(3)
                clause[idx] = -clause[idx]

            c_tuple = tuple(clause)
            if c_tuple in seen:
                continue

            next_survivors = [s for s in survivors if eval_clause_mask(clause, s)]
            if len(next_survivors) == len(survivors):
                continue

            seen.add(c_tuple)
            clauses.append(clause)
            survivors = next_survivors

        if len(survivors) == 1 and survivors[0] == target_state and len(clauses) <= max_clauses:
            sol_bits = [(target_state >> i) & 1 for i in range(num_vars)]
            return {
                "num_vars": num_vars,
                "num_clauses": len(clauses),
                "total_qubits": num_vars + len(clauses),
                "clauses": clauses,
                "solution": sol_bits,
            }


def load_or_create_dataset(
    json_path: str = "data/unique_sat_benchmark.json",
    var_sizes: List[int] = [3, 4, 5, 6],
    instances_per_size: int = 30,
    seed: int = 42,
) -> Dict[str, List[Dict[str, Any]]]:
    """저장된 JSON 데이터셋을 불러오거나, 없을 경우 새로 생성해 저장"""
    path = Path(json_path)
    if path.exists():
        print(f"[데이터 로드] 기존 데이터셋을 불러옵니다: {path}")
        with path.open("r", encoding="utf-8") as f:
            return json.load(f)

    print(f"[데이터 생성] 데이터셋이 없어 새로 생성합니다 (n={var_sizes}, 각 {instances_per_size}개)...")
    rng = random.Random(seed)
    dataset: Dict[str, List[Dict[str, Any]]] = {}
    for n in var_sizes:
        inst_list = []
        for idx in range(instances_per_size):
            inst = generate_unique_3sat_instance(num_vars=n, max_clauses=3 * n, rng=rng)
            inst["instance_id"] = f"n{n}_id{idx:02d}"
            inst_list.append(inst)
        dataset[str(n)] = inst_list

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(dataset, f, indent=2)
    print(f"[데이터 저장] 완료 -> {path}\n")
    return dataset


# ==============================================================================
# 1. 알고리즘 1: DPLL (결정론적 백트래킹 + 단위 전파 + 순수 리터럴 제거)
# ==============================================================================
def _simplify_clauses(clauses: List[List[int]], var: int, val: int) -> List[List[int]]:
    true_lit = var if val == 1 else -var
    false_lit = -true_lit
    new_clauses = []
    for c in clauses:
        if true_lit in c:
            continue
        new_clauses.append([lit for lit in c if lit != false_lit])
    return new_clauses


def _dpll_recursive(
    clauses: List[List[int]],
    assignment: Dict[int, int],
    num_vars: int,
    ops_counter: List[int],
) -> Optional[Dict[int, int]]:
    # 1. 단위 전파 (Unit Propagation)
    while True:
        unit_clauses = [c for c in clauses if len(c) == 1]
        if not unit_clauses:
            break
        lit = unit_clauses[0][0]
        ops_counter[0] += 1
        var = abs(lit)
        val = 1 if lit > 0 else 0
        assignment[var] = val
        clauses = _simplify_clauses(clauses, var, val)
        if any(len(c) == 0 for c in clauses):
            return None

    if not clauses:
        for v in range(1, num_vars + 1):
            assignment.setdefault(v, 0)
        return assignment

    # 2. 순수 리터럴 제거 (Pure Literal Elimination)
    all_lits = {lit for c in clauses for lit in c}
    for v in range(1, num_vars + 1):
        if v not in assignment:
            has_pos = v in all_lits
            has_neg = -v in all_lits
            if has_pos and not has_neg:
                assignment[v] = 1
                clauses = _simplify_clauses(clauses, v, 1)
            elif has_neg and not has_pos:
                assignment[v] = 0
                clauses = _simplify_clauses(clauses, v, 0)

    if any(len(c) == 0 for c in clauses):
        return None
    if not clauses:
        for v in range(1, num_vars + 1):
            assignment.setdefault(v, 0)
        return assignment

    # 3. 분기 및 백트래킹 (Splitting & Backtracking)
    unassigned = [v for v in range(1, num_vars + 1) if v not in assignment]
    branch_var = unassigned[0]

    for val in (1, 0):
        ops_counter[0] += 1
        next_assign = assignment.copy()
        next_assign[branch_var] = val
        next_clauses = _simplify_clauses(clauses, branch_var, val)
        if not any(len(c) == 0 for c in next_clauses):
            res = _dpll_recursive(next_clauses, next_assign, num_vars, ops_counter)
            if res is not None:
                return res

    return None


def run_dpll(num_vars: int, clauses: List[List[int]]) -> Dict[str, Any]:
    ops_counter = [0]
    start = time.perf_counter()
    sol_dict = _dpll_recursive([c[:] for c in clauses], {}, num_vars, ops_counter)
    elapsed_ms = (time.perf_counter() - start) * 1000.0

    if sol_dict is not None:
        sol_bits = [sol_dict[v] for v in range(1, num_vars + 1)]
        success = verify_solution(clauses, sol_bits)
    else:
        success = False

    return {
        "ops": ops_counter[0],
        "time_ms": elapsed_ms,
        "success_rate": 100.0 if success else 0.0,
    }


# ==============================================================================
# 2. 알고리즘 2: WalkSAT (확률적 지역 탐색 휴리스틱, p=0.5)
# ==============================================================================
def run_walksat(
    num_vars: int,
    clauses: List[List[int]],
    max_flips: int,
    p: float = 0.5,
    rng: Optional[random.Random] = None,
) -> Dict[str, Any]:
    if rng is None:
        rng = random.Random()

    start = time.perf_counter()
    # 1-indexed 할당 배열 (인덱스 0은 미사용)
    assign = [0] + [rng.randint(0, 1) for _ in range(num_vars)]

    def is_sat(c: List[int]) -> bool:
        for lit in c:
            val = assign[abs(lit)]
            if (lit > 0 and val == 1) or (lit < 0 and val == 0):
                return True
        return False

    for flip in range(1, max_flips + 1):
        unsat = [c for c in clauses if not is_sat(c)]
        if not unsat:
            elapsed_ms = (time.perf_counter() - start) * 1000.0
            return {
                "ops": flip - 1,
                "time_ms": elapsed_ms,
                "success_rate": 100.0,
            }

        target_clause = rng.choice(unsat)
        cand_vars = [abs(lit) for lit in target_clause]

        zero_break = []
        min_break = float("inf")
        best_vars = []

        for v in cand_vars:
            # v를 뒤집었을 때 기존에 참이던 절이 깨지는 수(break-count) 계산
            b_count = 0
            for c in clauses:
                if is_sat(c):
                    assign[v] ^= 1
                    still_sat = is_sat(c)
                    assign[v] ^= 1
                    if not still_sat:
                        b_count += 1

            if b_count == 0:
                zero_break.append(v)
            if b_count < min_break:
                min_break = b_count
                best_vars = [v]
            elif b_count == min_break:
                best_vars.append(v)

        if zero_break:
            chosen = rng.choice(zero_break)
        elif rng.random() < p:
            chosen = rng.choice(cand_vars)
        else:
            chosen = rng.choice(best_vars)

        assign[chosen] ^= 1

    # max_flips 도달 후 최종 확인
    success = all(is_sat(c) for c in clauses)
    elapsed_ms = (time.perf_counter() - start) * 1000.0
    return {
        "ops": max_flips,
        "time_ms": elapsed_ms,
        "success_rate": 100.0 if success else 0.0,
    }


# ==============================================================================
# 3. 알고리즘 3: Grover 알고리즘 (Qiskit Phase Oracle + Diffuser)
# ==============================================================================
def _build_3sat_oracle(num_vars: int, clauses: List[List[int]]) -> QuantumCircuit:
    num_clauses = len(clauses)
    var_reg = QuantumRegister(num_vars, name="x")
    anc_reg = QuantumRegister(num_clauses, name="anc")
    oracle = QuantumCircuit(var_reg, anc_reg, name="Oracle")

    # [1] Compute
    for j, clause in enumerate(clauses):
        ctrls = []
        for lit in clause:
            idx = abs(lit) - 1
            ctrls.append(var_reg[idx])
            if lit > 0:
                oracle.x(var_reg[idx])
        oracle.x(anc_reg[j])
        oracle.mcx(ctrls, anc_reg[j])
        for lit in clause:
            if lit > 0:
                oracle.x(var_reg[abs(lit) - 1])

    # [2] Phase Flip
    if num_clauses == 1:
        oracle.z(anc_reg[0])
    else:
        oracle.h(anc_reg[-1])
        oracle.mcx(anc_reg[:-1], anc_reg[-1])
        oracle.h(anc_reg[-1])

    # [3] Uncompute (역순)
    for j in reversed(range(num_clauses)):
        clause = clauses[j]
        ctrls = []
        for lit in clause:
            idx = abs(lit) - 1
            ctrls.append(var_reg[idx])
            if lit > 0:
                oracle.x(var_reg[idx])
        oracle.mcx(ctrls, anc_reg[j])
        oracle.x(anc_reg[j])
        for lit in clause:
            if lit > 0:
                oracle.x(var_reg[abs(lit) - 1])

    return oracle


def _build_diffuser(num_vars: int) -> QuantumCircuit:
    qc = QuantumCircuit(num_vars, name="Diffuser")
    qc.h(range(num_vars))
    qc.x(range(num_vars))
    qc.h(num_vars - 1)
    qc.mcx(list(range(num_vars - 1)), num_vars - 1)
    qc.h(num_vars - 1)
    qc.x(range(num_vars))
    qc.h(range(num_vars))
    return qc


def run_grover(
    num_vars: int,
    clauses: List[List[int]],
    simulator: AerSimulator,
    shots: int = 1024,
    sim_seed: int = 42,
) -> Dict[str, Any]:
    num_clauses = len(clauses)
    iterations = math.floor((math.pi / 4.0) * math.sqrt(2**num_vars))

    t0 = time.perf_counter()
    var_reg = QuantumRegister(num_vars, name="x")
    anc_reg = QuantumRegister(num_clauses, name="anc")
    c_reg = ClassicalRegister(num_vars, name="meas")
    qc = QuantumCircuit(var_reg, anc_reg, c_reg)

    qc.h(var_reg)
    oracle_gate = _build_3sat_oracle(num_vars, clauses).to_gate()
    diffuser_gate = _build_diffuser(num_vars).to_gate()

    for _ in range(iterations):
        qc.append(oracle_gate, list(var_reg) + list(anc_reg))
        qc.append(diffuser_gate, list(var_reg))

    qc.measure(var_reg, c_reg)
    compiled_qc = transpile(qc, simulator, optimization_level=1)
    t_build_end = time.perf_counter()

    # 순수 양자 시뮬레이션 실행 구간
    result = simulator.run(compiled_qc, shots=shots, seed_simulator=sim_seed).result()
    counts = result.get_counts()
    t_sim_end = time.perf_counter()

    sim_time_ms = (t_sim_end - t_build_end) * 1000.0
    total_time_ms = (t_sim_end - t0) * 1000.0

    success_shots = 0
    for bitstring, freq in counts.items():
        # Qiskit 리틀 엔디언 비트열을 [x1, x2, ..., xn] 순서로 역전
        candidate = [int(b) for b in bitstring[::-1]]
        if verify_solution(clauses, candidate):
            success_shots += freq

    success_rate = (success_shots / shots) * 100.0
    prob = success_shots / shots
    expected_ops = (iterations / prob) if prob > 0 else float("nan")

    return {
        "raw_oracle_calls": iterations,
        "ops": expected_ops,           # 기댓값 오라클 호출 수 (R / P_success)
        "time_ms": sim_time_ms,        # 순수 시뮬레이터 실행 시간
        "total_time_ms": total_time_ms,# 회로 빌드 + 트랜스파일 + 시뮬레이션 전체 시간
        "success_rate": success_rate,
    }


# ==============================================================================
# 4. 실험 1 실행 파이프라인 및 그래프 생성
# ==============================================================================
def run_experiment_1(
    dataset: Dict[str, List[Dict[str, Any]]],
    output_dir: str = "results",
    shots: int = 1024,
    seed: int = 42,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    simulator = AerSimulator(method="statevector")
    walksat_rng = random.Random(seed)

    # 워밍업(Warm-up) 실행: 첫 호출 초기화 오버헤드 제거
    sample_inst = dataset["3"][0]
    _ = run_grover(sample_inst["num_vars"], sample_inst["clauses"], simulator, shots=64, sim_seed=seed)

    records = []
    for n_str in sorted(dataset.keys(), key=int):
        n = int(n_str)
        instances = dataset[n_str]
        print(f"=== [n = {n}] 벤치마크 시작 (인스턴스 {len(instances)}개, 2^n = {2**n}) ===")

        for idx, inst in enumerate(instances):
            clauses = inst["clauses"]
            m = inst["num_clauses"]
            inst_id = inst.get("instance_id", f"n{n}_id{idx:02d}")

            # 1) DPLL
            dpll_res = run_dpll(n, clauses)
            records.append({
                "n": n,
                "m": m,
                "total_qubits": n + m,
                "instance_id": inst_id,
                "algorithm": "DPLL",
                "ops": dpll_res["ops"],
                "time_ms": dpll_res["time_ms"],
                "total_time_ms": dpll_res["time_ms"],
                "success_rate": dpll_res["success_rate"],
            })

            # 2) WalkSAT (max_flips = 15 * n, p = 0.5)
            ws_res = run_walksat(n, clauses, max_flips=15 * n, p=0.5, rng=walksat_rng)
            records.append({
                "n": n,
                "m": m,
                "total_qubits": n + m,
                "instance_id": inst_id,
                "algorithm": "WalkSAT",
                "ops": ws_res["ops"],
                "time_ms": ws_res["time_ms"],
                "total_time_ms": ws_res["time_ms"],
                "success_rate": ws_res["success_rate"],
            })

            # 3) Grover
            gr_res = run_grover(n, clauses, simulator, shots=shots, sim_seed=seed + idx)
            records.append({
                "n": n,
                "m": m,
                "total_qubits": n + m,
                "instance_id": inst_id,
                "algorithm": "Grover",
                "ops": gr_res["ops"],
                "time_ms": gr_res["time_ms"],
                "total_time_ms": gr_res["total_time_ms"],
                "success_rate": gr_res["success_rate"],
            })

            if (idx + 1) % 10 == 0 or (idx + 1) == len(instances):
                print(f"  -> 진행률: {idx + 1}/{len(instances)} 완료")

    raw_df = pd.DataFrame(records)
    raw_csv = out_path / "exp1_raw_results.csv"
    raw_df.to_csv(raw_csv, index=False, encoding="utf-8-sig")

    # 크기(n) 및 알고리즘별 요약 통계 계산
    summary_df = (
        raw_df.groupby(["n", "algorithm"], as_index=False)
        .agg(
            avg_m=("m", "mean"),
            avg_qubits=("total_qubits", "mean"),
            ops_mean=("ops", "mean"),
            ops_std=("ops", "std"),
            time_ms_mean=("time_ms", "mean"),
            time_ms_std=("time_ms", "std"),
            total_time_ms_mean=("total_time_ms", "mean"),
            success_rate_mean=("success_rate", "mean"),
            success_rate_std=("success_rate", "std"),
        )
    )
    summary_csv = out_path / "exp1_summary.csv"
    summary_df.to_csv(summary_csv, index=False, encoding="utf-8-sig")

    print("\n" + "=" * 85)
    print("실험 1 요약 결과표 (n=3~6, 크기별 30개 Unique-SAT 인스턴스 평균)")
    print("=" * 85)
    print(summary_df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print("=" * 85)
    print(f"CSV 저장 완료: {raw_csv}, {summary_csv}\n")

    plot_experiment_1_results(summary_df, out_path)
    return raw_df, summary_df


def plot_experiment_1_results(summary_df: pd.DataFrame, out_path: Path) -> None:
    """보고서 4장 삽입용 고해상도 그래프 3종 저장"""
    try:
        plt.style.use("seaborn-v0_8-whitegrid")
    except OSError:
        plt.style.use("default")

    colors = {"DPLL": "#1f77b4", "WalkSAT": "#ff7f0e", "Grover": "#2ca02c"}
    markers = {"DPLL": "o", "WalkSAT": "s", "Grover": "^"}
    n_values = sorted(summary_df["n"].unique())

    # --------------------------------------------------------------------------
    # [그림 1] 변수 수(n)에 따른 핵심 탐색 연산 수 비교
    # --------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 5.0), dpi=300)
    for algo in ["DPLL", "WalkSAT", "Grover"]:
        sub = summary_df[summary_df["algorithm"] == algo].sort_values("n")
        label_map = {
            "DPLL": "DPLL (Splits + Unit Propagations)",
            "WalkSAT": "WalkSAT (Variable Flips)",
            "Grover": "Grover (Expected Oracle Calls R / P)",
        }
        ax.errorbar(
            sub["n"],
            sub["ops_mean"],
            yerr=sub["ops_std"],
            label=label_map[algo],
            color=colors[algo],
            marker=markers[algo],
            linewidth=2.2,
            markersize=7,
            capsize=4,
        )

    # 이론적 참조선: pi/4 * sqrt(2^n)
    theo_grover = [(math.pi / 4.0) * math.sqrt(2**n) for n in n_values]
    ax.plot(
        n_values,
        theo_grover,
        linestyle="--",
        color="#2ca02c",
        alpha=0.6,
        linewidth=1.5,
        label=r"Grover Theoretical $\frac{\pi}{4}\sqrt{2^n}$",
    )

    ax.set_title("Comparison of Core Search Operations vs. Number of Variables (n)", fontsize=12, fontweight="bold")
    ax.set_xlabel("Number of Boolean Variables (n)", fontsize=11)
    ax.set_ylabel("Average Search Operations", fontsize=11)
    ax.set_xticks(n_values)
    ax.legend(frameon=True, fontsize=9.5)
    plt.tight_layout()
    fig1_path = out_path / "fig1_search_operations.png"
    fig.savefig(fig1_path)
    plt.close(fig)

    # --------------------------------------------------------------------------
    # [그림 2] 변수 수(n)에 따른 실제 CPU 실행 시간 비교 (로그 스케일)
    # --------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 5.0), dpi=300)
    for algo in ["DPLL", "WalkSAT", "Grover"]:
        sub = summary_df[summary_df["algorithm"] == algo].sort_values("n")
        label_name = "Grover (AerSimulator Run)" if algo == "Grover" else algo
        ax.plot(
            sub["n"],
            sub["time_ms_mean"],
            label=label_name,
            color=colors[algo],
            marker=markers[algo],
            linewidth=2.2,
            markersize=7,
        )

    # Grover 전체 시간(회로 빌드 + 트랜스파일 포함) 점선 추가
    gr_sub = summary_df[summary_df["algorithm"] == "Grover"].sort_values("n")
    ax.plot(
        gr_sub["n"],
        gr_sub["total_time_ms_mean"],
        label="Grover (Build + Transpile + Sim)",
        color=colors["Grover"],
        marker="v",
        linestyle="--",
        alpha=0.75,
        linewidth=1.8,
        markersize=6,
    )

    ax.set_yscale("log")
    ax.set_title("Wall-Clock Execution Time vs. Number of Variables (Log Scale)", fontsize=12, fontweight="bold")
    ax.set_xlabel("Number of Boolean Variables (n)", fontsize=11)
    ax.set_ylabel("Execution Time (ms, log scale)", fontsize=11)
    ax.set_xticks(n_values)
    ax.legend(frameon=True, fontsize=9.5)
    plt.tight_layout()
    fig2_path = out_path / "fig2_execution_time.png"
    fig.savefig(fig2_path)
    plt.close(fig)

    # --------------------------------------------------------------------------
    # [그림 3] 알고리즘별 해 도출 성공률(%) 비교 (그룹 막대 그래프)
    # --------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 5.0), dpi=300)
    x = np.arange(len(n_values))
    width = 0.25

    for idx, algo in enumerate(["DPLL", "WalkSAT", "Grover"]):
        sub = summary_df[summary_df["algorithm"] == algo].sort_values("n")
        offset = (idx - 1) * width
        bars = ax.bar(
            x + offset,
            sub["success_rate_mean"],
            width,
            label=algo,
            color=colors[algo],
            alpha=0.9,
        )
        for bar in bars:
            h = bar.get_height()
            ax.annotate(
                f"{h:.1f}%",
                xy=(bar.get_x() + bar.get_width() / 2, h),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=8,
            )

    ax.set_title("Solution Success Rate (%) by Problem Size (n)", fontsize=12, fontweight="bold")
    ax.set_xlabel("Number of Boolean Variables (n)", fontsize=11)
    ax.set_ylabel("Success Rate (%)", fontsize=11)
    ax.set_xticks(x)
    ax.set_xticklabels([f"n = {n}\n(2^n = {2**n})" for n in n_values])
    ax.set_ylim(0, 115)
    ax.legend(frameon=True, fontsize=10)
    plt.tight_layout()
    fig3_path = out_path / "fig3_success_rate.png"
    fig.savefig(fig3_path)
    plt.close(fig)

    print("그래프 3종 저장 완료:")
    print(f"  1) {fig1_path}")
    print(f"  2) {fig2_path}")
    print(f"  3) {fig3_path}")


if __name__ == "__main__":
    dataset = load_or_create_dataset(
        json_path="data/unique_sat_benchmark.json",
        var_sizes=[3, 4, 5, 6],
        instances_per_size=30,
        seed=42,
    )
    run_experiment_1(dataset=dataset, output_dir="results", shots=1024, seed=42)
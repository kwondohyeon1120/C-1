import json
import math
import random
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit_aer import AerSimulator


# ==============================================================================
# 0. 공통 검증 및 M-SAT(해가 정확히 M개인 3-SAT) 인스턴스 생성기
# ==============================================================================
def eval_clause_bits(clause: List[int], bits: List[int]) -> bool:
    for lit in clause:
        val = bits[abs(lit) - 1]
        if (lit > 0 and val == 1) or (lit < 0 and val == 0):
            return True
    return False


def verify_solution(clauses: List[List[int]], bits: List[int]) -> bool:
    return all(eval_clause_bits(c, bits) for c in clauses)


def eval_clause_mask(clause: List[int], state: int) -> bool:
    for lit in clause:
        bit_val = (state >> (abs(lit) - 1)) & 1
        if (lit > 0 and bit_val == 1) or (lit < 0 and bit_val == 0):
            return True
    return False


def generate_msat_instance(
    num_vars: int,
    target_m: int,
    max_clauses: int = 15,
    rng: Optional[random.Random] = None,
) -> Dict[str, Any]:
    """정확히 target_m개의 해(M = target_m)만 가지는 3-SAT 인스턴스 생성"""
    if rng is None:
        rng = random.Random()

    num_states = 1 << num_vars
    while True:
        # 목표 해 집합 T (크기 M) 무작위 선택
        target_states = set(rng.sample(range(num_states), target_m))
        clauses: List[List[int]] = []
        seen: set[Tuple[int, ...]] = set()
        survivors = list(range(num_states))

        while len(survivors) > target_m and len(clauses) <= max_clauses:
            chosen_vars = sorted(rng.sample(range(1, num_vars + 1), 3))
            clause = [v * rng.choice([-1, 1]) for v in chosen_vars]

            # 목표 해 집합 T의 모든 원소가 이 절을 만족해야 함
            if not all(eval_clause_mask(clause, t) for t in target_states):
                continue

            c_tuple = tuple(clause)
            if c_tuple in seen:
                continue

            next_survivors = [s for s in survivors if eval_clause_mask(clause, s)]
            if len(next_survivors) == len(survivors):
                continue

            seen.add(c_tuple)
            clauses.append(clause)
            survivors = next_survivors

        if set(survivors) == target_states and len(clauses) <= max_clauses:
            solutions = [
                [(s >> i) & 1 for i in range(num_vars)] for s in sorted(target_states)
            ]
            return {
                "num_vars": num_vars,
                "target_m": target_m,
                "num_clauses": len(clauses),
                "total_qubits": num_vars + len(clauses),
                "clauses": clauses,
                "solutions": solutions,
            }


def load_n5_unique_sat(
    json_path: str = "data/unique_sat_benchmark.json",
    count: int = 30,
    seed: int = 42,
) -> List[Dict[str, Any]]:
    """실험 1의 n=5 Unique-SAT 데이터셋 로드 (없을 경우 새로 생성)"""
    path = Path(json_path)
    if path.exists():
        with path.open("r", encoding="utf-8") as f:
            data = json.load(f)
        if "5" in data and len(data["5"]) >= count:
            print(f"[데이터 로드] {path}에서 n=5 인스턴스 {count}개를 불러왔습니다.")
            return data["5"][:count]

    print(f"[데이터 생성] n=5 Unique-SAT 인스턴스 {count}개를 새로 생성합니다.")
    rng = random.Random(seed)
    return [generate_msat_instance(num_vars=5, target_m=1, max_clauses=15, rng=rng) for _ in range(count)]


# ==============================================================================
# 1. 실험 2-A: WalkSAT 노이즈 확률(p) 민감도 실험
# ==============================================================================
def run_walksat_single(
    num_vars: int,
    clauses: List[List[int]],
    max_flips: int,
    p: float,
    rng: random.Random,
) -> Tuple[int, bool]:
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
            return flip - 1, True

        target_clause = rng.choice(unsat)
        cand_vars = [abs(lit) for lit in target_clause]

        zero_break = []
        min_break = float("inf")
        best_vars = []

        for v in cand_vars:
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

    success = all(is_sat(c) for c in clauses)
    return max_flips, success


def run_experiment_2a_walksat_noise(
    instances: List[Dict[str, Any]],
    p_values: List[float] = [0.0, 0.15, 0.3, 0.45, 0.5, 0.65, 0.8, 1.0],
    trials_per_instance: int = 5,
    seed: int = 42,
) -> pd.DataFrame:
    print("\n=== [실험 2-A] WalkSAT 노이즈 확률(p) 민감도 분석 시작 (n=5) ===")
    rng = random.Random(seed)
    records = []

    for p in p_values:
        flips_list = []
        success_list = []
        for inst in instances:
            n = inst["num_vars"]
            clauses = inst["clauses"]
            for _ in range(trials_per_instance):
                flips, ok = run_walksat_single(
                    num_vars=n, clauses=clauses, max_flips=15 * n, p=p, rng=rng
                )
                flips_list.append(flips)
                success_list.append(100.0 if ok else 0.0)

        avg_flips = float(np.mean(flips_list))
        std_flips = float(np.std(flips_list))
        avg_succ = float(np.mean(success_list))
        records.append({
            "p": p,
            "avg_flips": avg_flips,
            "std_flips": std_flips,
            "success_rate": avg_succ,
        })
        print(f"  p = {p:4.2f} | 평균 Flips = {avg_flips:5.2f} (±{std_flips:5.2f}) | 성공률 = {avg_succ:5.1f}%")

    return pd.DataFrame(records)


# ==============================================================================
# 2. 실험 2-B: Grover 해 개수(M) 및 반복 횟수(R)에 따른 과회전(Over-rotation) 실험
# ==============================================================================
def _build_3sat_oracle(num_vars: int, clauses: List[List[int]]) -> QuantumCircuit:
    num_clauses = len(clauses)
    var_reg = QuantumRegister(num_vars, name="x")
    anc_reg = QuantumRegister(num_clauses, name="anc")
    oracle = QuantumCircuit(var_reg, anc_reg, name="Oracle")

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

    if num_clauses == 1:
        oracle.z(anc_reg[0])
    else:
        oracle.h(anc_reg[-1])
        oracle.mcx(anc_reg[:-1], anc_reg[-1])
        oracle.h(anc_reg[-1])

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


def measure_grover_at_iteration(
    num_vars: int,
    clauses: List[List[int]],
    iterations: int,
    simulator: AerSimulator,
    shots: int = 1024,
    sim_seed: int = 42,
) -> float:
    num_clauses = len(clauses)
    var_reg = QuantumRegister(num_vars, name="x")
    anc_reg = QuantumRegister(num_clauses, name="anc")
    c_reg = ClassicalRegister(num_vars, name="meas")
    qc = QuantumCircuit(var_reg, anc_reg, c_reg)

    qc.h(var_reg)
    if iterations > 0:
        oracle_gate = _build_3sat_oracle(num_vars, clauses).to_gate()
        diffuser_gate = _build_diffuser(num_vars).to_gate()
        for _ in range(iterations):
            qc.append(oracle_gate, list(var_reg) + list(anc_reg))
            qc.append(diffuser_gate, list(var_reg))

    qc.measure(var_reg, c_reg)
    compiled_qc = transpile(qc, simulator, optimization_level=1)
    counts = simulator.run(compiled_qc, shots=shots, seed_simulator=sim_seed).result().get_counts()

    success_shots = 0
    for bitstring, freq in counts.items():
        candidate = [int(b) for b in bitstring[::-1]]
        if verify_solution(clauses, candidate):
            success_shots += freq

    return (success_shots / shots) * 100.0


def run_experiment_2b_grover_overrotation(
    num_vars: int = 5,
    m_values: List[int] = [1, 2, 4],
    r_values: List[int] = list(range(0, 9)),
    instances_per_m: int = 5,
    shots: int = 1024,
    seed: int = 42,
) -> pd.DataFrame:
    print("\n=== [실험 2-B] Grover 해 개수(M) 및 반복 횟수(R) 과회전 분석 시작 (n=5) ===")
    rng = random.Random(seed)
    simulator = AerSimulator(method="statevector")
    records = []

    for m_sol in m_values:
        instances = [
            generate_msat_instance(num_vars=num_vars, target_m=m_sol, max_clauses=15, rng=rng)
            for _ in range(instances_per_m)
        ]
        theta = math.asin(math.sqrt(m_sol / (2**num_vars)))
        opt_r = math.floor((math.pi / 4.0) * math.sqrt((2**num_vars) / m_sol))
        print(f"  [M = {m_sol}개 해] 이론적 최적 반복 횟수 R_opt = {opt_r}")

        for r in r_values:
            theo_prob = (math.sin((2 * r + 1) * theta) ** 2) * 100.0
            sim_probs = [
                measure_grover_at_iteration(
                    num_vars=num_vars,
                    clauses=inst["clauses"],
                    iterations=r,
                    simulator=simulator,
                    shots=shots,
                    sim_seed=seed + r + idx,
                )
                for idx, inst in enumerate(instances)
            ]
            avg_sim = float(np.mean(sim_probs))
            records.append({
                "M": m_sol,
                "R": r,
                "optimal_R": opt_r,
                "simulated_success_rate": avg_sim,
                "theoretical_success_rate": theo_prob,
            })

    return pd.DataFrame(records)


# ==============================================================================
# 3. 그래프 4번 (2단 서브플롯: WalkSAT 노이즈 민감도 + Grover 과회전 곡선) 저장
# ==============================================================================
def plot_experiment_2_results(
    df_walksat: pd.DataFrame, df_grover: pd.DataFrame, out_path: Path
) -> None:
    try:
        plt.style.use("seaborn-v0_8-whitegrid")
    except OSError:
        plt.style.use("default")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # --------------------------------------------------------------------------
    # [좌측 패널] WalkSAT 노이즈 확률(p)에 따른 평균 Flip 수 & 성공률
    # --------------------------------------------------------------------------
    color_flips = "#ff7f0e"
    color_succ = "#1f77b4"

    l1 = ax1.plot(
        df_walksat["p"],
        df_walksat["avg_flips"],
        color=color_flips,
        marker="o",
        linewidth=2.3,
        markersize=7,
        label="Avg Flips (Left Axis)",
    )
    ax1.set_title("(a) WalkSAT Sensitivity to Noise Probability p (n = 5)", fontsize=11.5, fontweight="bold")
    ax1.set_xlabel("Noise Probability (p)", fontsize=10.5)
    ax1.set_ylabel("Average Variable Flips (max_flips = 75)", fontsize=10.5, color=color_flips)
    ax1.tick_params(axis="y", labelcolor=color_flips)
    ax1.set_xticks(df_walksat["p"])
    ax1.set_xticklabels([f"{v:.2f}" for v in df_walksat["p"]], rotation=25)

    ax1_twin = ax1.twinx()
    l2 = ax1_twin.plot(
        df_walksat["p"],
        df_walksat["success_rate"],
        color=color_succ,
        marker="s",
        linestyle="--",
        linewidth=2.0,
        markersize=6,
        label="Success Rate % (Right Axis)",
    )
    ax1_twin.set_ylabel("Solution Success Rate (%)", fontsize=10.5, color=color_succ)
    ax1_twin.tick_params(axis="y", labelcolor=color_succ)
    ax1_twin.set_ylim(0, 110)
    ax1_twin.grid(False)

    lines = l1 + l2
    labels = [l.get_label() for l in lines]
    ax1.legend(lines, labels, loc="center right", frameon=True, fontsize=9)

    # --------------------------------------------------------------------------
    # [우측 패널] Grover 반복 횟수(R) 및 해 개수(M)에 따른 과회전 곡선
    # --------------------------------------------------------------------------
    palette = {1: "#2ca02c", 2: "#9467bd", 4: "#d62728"}
    markers = {1: "^", 2: "D", 4: "o"}

    r_dense = np.linspace(0, 8, 200)
    for m_sol in sorted(df_grover["M"].unique()):
        sub = df_grover[df_grover["M"] == m_sol].sort_values("R")
        opt_r = int(sub["optimal_R"].iloc[0])

        # 시뮬레이션 실측 데이터
        ax2.plot(
            sub["R"],
            sub["simulated_success_rate"],
            color=palette[m_sol],
            marker=markers[m_sol],
            linewidth=2.2,
            markersize=7,
            label=f"M = {m_sol} Simulated (Peak R = {opt_r})",
        )

        # 연속 이론 곡선 sin^2((2R+1)theta)
        theta = math.asin(math.sqrt(m_sol / 32.0))
        theo_curve = (np.sin((2 * r_dense + 1) * theta) ** 2) * 100.0
        ax2.plot(
            r_dense,
            theo_curve,
            color=palette[m_sol],
            linestyle=":",
            alpha=0.65,
            linewidth=1.5,
        )

    ax2.set_title("(b) Grover Over-Rotation by Solution Count M (n = 5, N = 32)", fontsize=11.5, fontweight="bold")
    ax2.set_xlabel("Number of Grover Iterations (R)", fontsize=10.5)
    ax2.set_ylabel("Observation Success Rate (%)", fontsize=10.5)
    ax2.set_xticks(range(0, 9))
    ax2.set_ylim(-5, 108)
    ax2.legend(loc="upper right", frameon=True, fontsize=9)

    plt.tight_layout()
    fig4_path = out_path / "fig4_sensitivity_analysis.png"
    fig.savefig(fig4_path)
    plt.close(fig)
    print(f"\n그래프 4번 저장 완료 -> {fig4_path}")


if __name__ == "__main__":
    out_dir = Path("results")
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1) 실험 2-A 실행 및 CSV 저장
    n5_instances = load_n5_unique_sat("data/unique_sat_benchmark.json", count=30, seed=42)
    df_ws = run_experiment_2a_walksat_noise(n5_instances, trials_per_instance=5, seed=42)
    df_ws.to_csv(out_dir / "exp2a_walksat_noise.csv", index=False, encoding="utf-8-sig")

    # 2) 실험 2-B 실행 및 CSV 저장
    df_gr = run_experiment_2b_grover_overrotation(num_vars=5, instances_per_m=5, shots=1024, seed=42)
    df_gr.to_csv(out_dir / "exp2b_grover_overrotation.csv", index=False, encoding="utf-8-sig")

    print("\n=== 실험 2-B 요약 결과표 (Grover 반복 횟수 R별 성공률 %) ===")
    pivot_gr = df_gr.pivot(index="R", columns="M", values="simulated_success_rate")
    pivot_gr.columns = [f"M={c} (Sim %)" for c in pivot_gr.columns]
    print(pivot_gr.to_string(float_format=lambda x: f"{x:.1f}"))

    # 3) 통합 2단 그래프 저장
    plot_experiment_2_results(df_ws, df_gr, out_dir)
    
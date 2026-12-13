import json
import random
from pathlib import Path
from typing import Dict, List, Any


def eval_clause(clause: List[int], state: int) -> bool:
    """
    정수 비트마스크(state)가 단일 3-SAT 절(clause)을 만족하는지 판별합니다.
    - 변수 i (1-indexed)의 값은 state의 (i-1)번째 비트로 표현합니다.
    - lit > 0 이면 x_i == 1, lit < 0 이면 x_i == 0 일 때 참입니다.
    """
    for lit in clause:
        var_idx = abs(lit) - 1
        bit_val = (state >> var_idx) & 1
        if (lit > 0 and bit_val == 1) or (lit < 0 and bit_val == 0):
            return True
    return False


def generate_unique_3sat_instance(
    num_vars: int,
    max_clauses: int | None = None,
    rng: random.Random | None = None,
) -> Dict[str, Any]:
    """
    정확히 1개의 유일해(M=1)만 가지는 3-SAT 인스턴스를 생성합니다.

    Args:
        num_vars: 불리언 변수 개수 n (n >= 3)
        max_clauses: 허용할 최대 절 개수 m (기본값: 3 * n, 시뮬레이터 메모리 제어용)
        rng: 재현성을 위한 random.Random 인스턴스

    Returns:
        {
            "num_vars": n,
            "num_clauses": m,
            "total_qubits": n + m,
            "clauses": [[lit1, lit2, lit3], ...],
            "solution": [x1, x2, ..., xn]
        }
    """
    if num_vars < 3:
        raise ValueError("3-SAT 인스턴스를 생성하려면 변수 개수(num_vars)가 3 이상이어야 합니다.")

    if rng is None:
        rng = random.Random()
    if max_clauses is None:
        max_clauses = 3 * num_vars

    num_states = 1 << num_vars  # 2^n

    while True:
        # 1. 목표 유일해(x*)를 0 ~ 2^n - 1 사이의 정수로 무작위 선택
        target_state = rng.randrange(num_states)

        clauses: List[List[int]] = []
        seen_clauses: set[tuple[int, ...]] = set()
        survivors: List[int] = list(range(num_states))

        # 2. 살아남은 해가 target_state 단 1개만 남을 때까지 절 추가
        while len(survivors) > 1 and len(clauses) <= max_clauses:
            # 서로 다른 3개의 변수 선택 후 오름차순 정렬
            chosen_vars = sorted(rng.sample(range(1, num_vars + 1), 3))
            clause = [v * rng.choice([-1, 1]) for v in chosen_vars]

            # target_state가 이 절을 만족하지 않으면, 임의의 리터럴 1개 부호를 반전해 만족 보장
            if not eval_clause(clause, target_state):
                flip_idx = rng.randrange(3)
                clause[flip_idx] = -clause[flip_idx]

            clause_tuple = tuple(clause)
            if clause_tuple in seen_clauses:
                continue

            # 새로운 절을 통과하는 후보 해만 필터링
            next_survivors = [s for s in survivors if eval_clause(clause, s)]

            # 후보 해를 단 하나도 줄이지 못하는 잉여(Redundant) 절은 건너뜀 (m 최소화)
            if len(next_survivors) == len(survivors):
                continue

            seen_clauses.add(clause_tuple)
            clauses.append(clause)
            survivors = next_survivors

        # 3. 유일해(M=1) 조건 및 최대 절 개수 제한을 만족하면 반환
        if len(survivors) == 1 and survivors[0] == target_state and len(clauses) <= max_clauses:
            solution_bits = [(target_state >> i) & 1 for i in range(num_vars)]
            return {
                "num_vars": num_vars,
                "num_clauses": len(clauses),
                "total_qubits": num_vars + len(clauses),
                "clauses": clauses,
                "solution": solution_bits,
            }


def verify_unique_sat(instance: Dict[str, Any]) -> bool:
    """생성된 인스턴스의 해가 실제로 정확히 1개(M=1)인지 전수 검증합니다."""
    n = instance["num_vars"]
    clauses = instance["clauses"]
    valid_states = []

    for state in range(1 << n):
        if all(eval_clause(c, state) for c in clauses):
            valid_states.append(state)

    if len(valid_states) != 1:
        return False

    expected_bits = [(valid_states[0] >> i) & 1 for i in range(n)]
    return expected_bits == instance["solution"]


def build_benchmark_dataset(
    var_sizes: List[int] = [3, 4, 5, 6],
    instances_per_size: int = 30,
    seed: int = 42,
    output_path: str = "data/unique_sat_benchmark.json",
) -> Dict[str, List[Dict[str, Any]]]:
    """실험 1(n=3~6, 크기별 30개 인스턴스)용 고정 벤치마크 데이터셋을 생성하고 JSON으로 저장합니다."""
    rng = random.Random(seed)
    dataset: Dict[str, List[Dict[str, Any]]] = {}

    for n in var_sizes:
        instances = []
        for idx in range(instances_per_size):
            inst = generate_unique_3sat_instance(num_vars=n, max_clauses=3 * n, rng=rng)
            assert verify_unique_sat(inst), f"Unique-SAT 검증 실패 (n={n}, idx={idx})"
            inst["instance_id"] = f"n{n}_id{idx:02d}"
            instances.append(inst)

        avg_m = sum(i["num_clauses"] for i in instances) / len(instances)
        max_q = max(i["total_qubits"] for i in instances)
        print(f"[n={n}] 생성 완료: {instances_per_size}개 | 평균 절 수(m)={avg_m:.2f} | 최대 큐비트(n+m)={max_q}")
        dataset[str(n)] = instances

    out_file = Path(output_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    with out_file.open("w", encoding="utf-8") as f:
        json.dump(dataset, f, indent=2)

    print(f"\n데이터셋 저장 완료 -> {out_file.resolve()}")
    return dataset


if __name__ == "__main__":
    # 샘플 1개 생성 및 출력 확인
    sample = generate_unique_3sat_instance(num_vars=4, rng=random.Random(42))
    print("=== 샘플 Unique-SAT 인스턴스 (n=4) ===")
    print(f"절 개수(m): {sample['num_clauses']}, 총 필요 큐비트(n+m): {sample['total_qubits']}")
    print(f"논리식(CNF): {sample['clauses']}")
    print(f"유일해(x1..x4): {sample['solution']}\n")

    # 전체 벤치마크 데이터셋(n=3~6, 각 30개) 생성 및 JSON 저장
    build_benchmark_dataset(var_sizes=[3, 4, 5, 6], instances_per_size=30, seed=42)
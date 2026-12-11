import argparse
import csv
import math
import random
from pathlib import Path
from time import perf_counter

from tsp_demo import compile_tsp, distance_matrix, exact_distance, route_length, solve_qubo

CITY_COUNTS = (6, 8, 10)
CASE_SEEDS = range(100, 108)
SAMPLER_SEEDS = (11, 22, 33)
NUM_READS = 64
NUM_SWEEPS = 1_000
TOUR_STEPS = 2_300


def tour_annealing(distances, seed):
    rng = random.Random(seed)
    n = len(distances)
    route = [rng.randrange(n)]
    unvisited = set(range(n)) - set(route)
    while unvisited:
        next_city = min(unvisited, key=lambda city: (distances[route[-1]][city], city))
        route.append(next_city)
        unvisited.remove(next_city)

    length = route_length(route, distances)
    best_route, best_length = route.copy(), length
    temperature = 10 * max(map(max, distances))

    for _ in range(TOUR_STEPS):
        first, second = rng.sample(range(n), 2)
        route[first], route[second] = route[second], route[first]
        candidate_length = route_length(route, distances)
        difference = candidate_length - length
        if difference <= 0 or rng.random() < math.exp(-difference / temperature):
            length = candidate_length
            if length < best_length:
                best_route, best_length = route.copy(), length
        else:
            route[first], route[second] = route[second], route[first]
        temperature *= 0.995

    return best_route


def make_row(n, case_seed, sampler_seed, method, ratio, exact, length,
             valid_reads, num_reads, seconds):
    return {
        "cities": n,
        "case_seed": case_seed,
        "sampler_seed": sampler_seed,
        "method": method,
        "penalty_over_max_distance": ratio,
        "exact_distance": exact,
        "distance": length,
        "gap_percent": None if length is None else max(0.0, (length / exact - 1) * 100),
        "valid_reads": valid_reads,
        "num_reads": num_reads,
        "seconds": seconds,
    }


def run_benchmark():
    for n in CITY_COUNTS:
        for case_seed in CASE_SEEDS:
            rng = random.Random(case_seed)
            cities = [(rng.random(), rng.random()) for _ in range(n)]
            distances = distance_matrix(cities)
            max_distance = max(map(max, distances))
            exact = exact_distance(distances)

            start = perf_counter()
            model = compile_tsp(distances)
            compile_seconds = perf_counter() - start

            for seed in SAMPLER_SEEDS:
                start = perf_counter()
                route = tour_annealing(distances, seed)
                seconds = perf_counter() - start
                yield make_row(n, case_seed, seed, "tour-SA", None, exact,
                               route_length(route, distances), None, None, seconds)

                for ratio in (0.25, 1, 4, 2 * n):
                    start = perf_counter()
                    route, valid_reads = solve_qubo(
                        model, distances, ratio * max_distance,
                        num_reads=NUM_READS, num_sweeps=NUM_SWEEPS, seed=seed,
                    )
                    seconds = compile_seconds + perf_counter() - start
                    length = route_length(route, distances) if route is not None else None
                    yield make_row(n, case_seed, seed, "QUBO-SA", ratio, exact,
                                   length, valid_reads, NUM_READS, seconds)


def main():
    parser = argparse.ArgumentParser(description="Compare two SA implementations on the same TSP cases.")
    parser.add_argument("output", nargs="?", type=Path, default=Path("tsp_benchmark.csv"))
    args = parser.parse_args()
    rows = list(run_benchmark())
    with args.output.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} results saved to {args.output}")


if __name__ == "__main__":
    main()

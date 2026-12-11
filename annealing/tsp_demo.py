from itertools import permutations
from math import dist
from pathlib import Path

from dwave.samplers import SimulatedAnnealingSampler
from pyqubo import Array, Constraint, Placeholder

CITIES = ((0, 0), (1, 2), (3, 1), (2, 3))


def distance_matrix(cities):
    return [[dist(a, b) for b in cities] for a in cities]


def route_length(route, distances):
    return sum(
        distances[city][route[(step + 1) % len(route)]]
        for step, city in enumerate(route)
    )


def exact_distance(distances):
    # Fix city 0 and consider one direction for each symmetric tour.
    return min(
        route_length((0,) + remaining, distances)
        for remaining in permutations(range(1, len(distances)))
        if len(remaining) < 2 or remaining[0] < remaining[-1]
    )


def compile_tsp(distances):
    n = len(distances)
    x = Array.create("x", shape=(n, n), vartype="BINARY")

    visit_once = sum(
        Constraint(
            (sum(x[city][step] for step in range(n)) - 1) ** 2,
            label=f"city_{city}",
        )
        for city in range(n)
    )
    one_per_step = sum(
        Constraint(
            (sum(x[city][step] for city in range(n)) - 1) ** 2,
            label=f"step_{step}",
        )
        for step in range(n)
    )
    distance = sum(
        distances[a][b] * x[a][step] * x[b][(step + 1) % n]
        for step in range(n)
        for a in range(n)
        for b in range(n)
        if a != b
    )
    return (distance + Placeholder("A") * (visit_once + one_per_step)).compile()


def solve_qubo(model, distances, penalty, *, num_reads, num_sweeps, seed):
    feed = {"A": penalty}
    qubo, _ = model.to_qubo(feed_dict=feed)
    samples = SimulatedAnnealingSampler().sample_qubo(
        qubo, num_reads=num_reads, num_sweeps=num_sweeps, seed=seed
    )
    valid = [
        sample for sample in model.decode_sampleset(samples, feed_dict=feed)
        if not sample.constraints(only_broken=True)
    ]
    # This sampler returns one row per read, including repeated samples.
    if not valid:
        return None, 0

    best = min(valid, key=lambda sample: sample.energy)
    n = len(distances)
    route = tuple(
        next(city for city in range(n) if best.sample[f"x[{city}][{step}]"])
        for step in range(n)
    )
    return route, len(valid)


def plot_route(cities, route, destination):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(4.5, 4.5), layout="constrained")
    closed_route = (*route, route[0])
    for before, after in zip(closed_route, closed_route[1:]):
        ax.annotate(
            "", xy=cities[after], xytext=cities[before],
            arrowprops={
                "arrowstyle": "->", "lw": 2, "color": "#225eaa",
                "shrinkA": 10, "shrinkB": 10,
            },
        )
    ax.scatter(*zip(*cities), s=80, color="#225eaa", zorder=3)
    label_offsets = [(-15, -12), (-15, 7), (9, -9), (7, 9)]
    for city, point in enumerate(cities):
        ax.annotate(
            str(city), point, xytext=label_offsets[city], textcoords="offset points"
        )
    ax.set(xlabel="x", ylabel="y", xlim=(-0.4, 3.4), ylim=(-0.4, 3.4),
           aspect="equal")
    ax.set_xticks(range(4))
    ax.set_yticks(range(4))
    ax.grid(color="#e1e6ed")
    fig.savefig(destination, dpi=140)
    plt.close(fig)


def main():
    distances = distance_matrix(CITIES)
    model = compile_tsp(distances)
    reads = 100
    route, valid_reads = solve_qubo(
        model, distances, 2 * len(CITIES) * max(map(max, distances)),
        num_reads=reads, num_sweeps=3_000, seed=42,
    )
    print(f"Valid reads: {valid_reads}/{reads}")
    if route is None:
        raise SystemExit("No feasible tour was sampled.")

    # Rotate the tour to start at city 0 for display.
    start = route.index(0)
    route = route[start:] + route[:start]
    print("Tour:", " -> ".join(map(str, (*route, route[0]))))
    print(f"Sampled distance: {route_length(route, distances):.6f}")
    print(f"Exact distance:   {exact_distance(distances):.6f}")
    destination = Path("tsp_4cities.png")
    plot_route(CITIES, route, destination)
    print(f"Figure: {destination}")


if __name__ == "__main__":
    main()

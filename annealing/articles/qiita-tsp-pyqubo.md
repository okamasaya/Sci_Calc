# PyQUBOで4都市の巡回セールスマン問題を解く ― Colabで定式化から経路の復元まで

巡回セールスマン問題（TSP）では、各都市を1回ずつ訪問して出発地点に戻る経路のうち、総距離が最小のものを探します。今回は4都市の訪問順を **4×4の0/1の表** で表し、PyQUBOで式を作って、シミュレーテッドアニーリングで経路を求めます。最後に、すべての巡回経路を調べた結果と照合します。

PyQUBOは式をQUBO（0/1変数の二次式の最小化問題）に変換します。探索を担当するのは `dwave.samplers.SimulatedAnnealingSampler` です。ColabのCPUランタイムで実行できます。

## 1. 都市の位置を決める

Colabの最初のセルでライブラリをインストールします。コードは Python 3.12、PyQUBO 1.5.0、dwave-samplers 1.9.0 で検証しました。

```python
%pip install pyqubo==1.5.0 dwave-samplers==1.9.0
```

次のセルから、4都市の座標と都市間のユークリッド距離を用意します。

```python
from itertools import permutations
from math import dist, isclose

from dwave.samplers import SimulatedAnnealingSampler
from pyqubo import Array, Constraint, Placeholder

cities = [(0, 0), (1, 2), (3, 1), (2, 3)]
n = len(cities)
distances = [[dist(a, b) for b in cities] for a in cities]
```

## 2. 訪問順を0/1の表にする

`x[city][step] = 1` は「都市 `city` を `step` 番目に訪れる」という意味です。たとえば、巡回路が **0 → 1 → 3 → 2 → 0** なら、表は次のようになります。最後の帰着は、4番目の都市から1番目の都市へ戻る辺で表します。

| 都市 | 1番目 | 2番目 | 3番目 | 4番目 |
|---|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 |
| 1 | 0 | 1 | 0 | 0 |
| 2 | 0 | 0 | 0 | 1 |
| 3 | 0 | 0 | 1 | 0 |

各行の合計が1なら、どの都市も1回ずつ訪れます。各列の合計も1なら、同じ訪問順に複数の都市が入ることを防げます。そこで、各行・各列の合計を `s` として `(s - 1)**2` を足します。合計が1のときだけ、対応する項は0になります。

距離は、都市 `a` の次に都市 `b` を訪れたときだけ加えます。積 `x[a][step] * x[b][(step + 1) % n]` が、その条件に対応します。`% n` を使うと、最後の都市から出発都市への距離も式に入ります。

```python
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

model = (distance + Placeholder("A") * (visit_once + one_per_step)).compile()
```

`Constraint` のラベルを使うと、サンプルごとにどの行・列が制約を破ったかを調べられます。`Placeholder("A")` を使えば、定式化したモデルに後からペナルティ係数を渡せます。

## 3. サンプリングして、制約を満たす経路を取り出す

都市間の最大距離を `max_distance` とすると、どの巡回経路も長さは `n * max_distance` 以下です。一方、この定式化では制約を破るとペナルティ項の合計は少なくとも1です。そこで、この例では `A = 2 * n * max_distance` を使います。これで式の大域最小解は制約を満たします。SAの各試行は近似探索なので、返ってきたサンプルを個別に確認します。

```python
max_distance = max(map(max, distances))
feed = {"A": 2 * n * max_distance}
qubo, _ = model.to_qubo(feed_dict=feed)

samples = SimulatedAnnealingSampler().sample_qubo(
    qubo, num_reads=100, num_sweeps=3_000, seed=42,
)
decoded = model.decode_sampleset(samples, feed_dict=feed)
valid = [sample for sample in decoded if not sample.constraints(only_broken=True)]
print(f"Valid reads: {len(valid)}/100")
if not valid:
    raise RuntimeError("制約を満たす巡回経路が得られませんでした")

best = min(valid, key=lambda sample: sample.energy)
route = [
    next(city for city in range(n) if best.sample[f"x[{city}][{step}]"])
    for step in range(n)
]
start = route.index(0)
route = route[start:] + route[:start]
print("Tour:", " -> ".join(map(str, route + [route[0]])))
```

制約を満たすサンプルではペナルティが0なので、その中でエネルギーが最小のものを選べば、得られた経路のうち総距離が最短になります。

## 4. 全探索と照合して描画する

巡回経路はどの都市から読み始めても同じなので、全探索では出発都市を0に固定して、残りの3都市の順列を調べます。

```python
def tour_length(tour):
    return sum(
        distances[city][tour[(step + 1) % n]]
        for step, city in enumerate(tour)
    )


sampled = tour_length(route)
exact = min(tour_length((0, *tail)) for tail in permutations(range(1, n)))
print(f"Sampled distance: {sampled:.6f}")
print(f"Exact distance:   {exact:.6f}")
assert isclose(sampled, exact)
```

実行例では100回のサンプリングすべてで制約を満たし、全探索と一致する **9.048627** の経路が得られました。同じ経路を逆向きに回っても距離は同じです。

```python
import matplotlib.pyplot as plt

fig, ax = plt.subplots()
ax.scatter(*zip(*cities), zorder=3)
label_offsets = [(-15, -12), (-15, 7), (9, -9), (7, 9)]
for city, point in enumerate(cities):
    ax.annotate(str(city), point, xytext=label_offsets[city], textcoords="offset points")

closed = route + [route[0]]
for source, target in zip(closed, closed[1:]):
    ax.annotate(
        "", xy=cities[target], xytext=cities[source],
        arrowprops={"arrowstyle": "->", "shrinkA": 8, "shrinkB": 8},
    )
ax.set(xlim=(-0.4, 3.4), ylim=(-0.4, 3.4), aspect="equal", xlabel="x", ylabel="y")
plt.show()
```

![4都市の巡回経路を示す図。0から1、3、2の順に訪れ、0に戻る](https://raw.githubusercontent.com/okamasaya/Sci_Calc/baa028cb3a8472d09a4c7aee8d89d66502c4ff66/annealing/articles/tsp_4cities.png)

別の制約付き問題に応用するときも、まずは答えがわかる小さな例で、**制約を満たすか、元の目的関数の値は合っているか**を確かめると、定式化と処理の両方を確認できます。

手元のPythonで実行する場合は、同じ4都市を解くスクリプトを使えます。[tsp_demo.py](https://github.com/okamasaya/Sci_Calc/blob/baa028cb3a8472d09a4c7aee8d89d66502c4ff66/annealing/tsp_demo.py)

## 参考

- [PyQUBO公式ドキュメント](https://pyqubo.readthedocs.io/en/latest/)
- [D-Wave Ocean SDK のサンプラー](https://docs.dwavequantum.com/en/latest/ocean/api_ref_samplers/)

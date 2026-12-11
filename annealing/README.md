# PyQUBOで巡回セールスマン問題を解く

4都市の巡回セールスマン問題を、PyQUBOとCPU上のシミュレーテッドアニーリングで解きます。比較実験では、訪問順を直接入れ替える方法と、0/1変数で表したQUBOを探索する方法を、同じ都市座標で試します。

## 記事原稿

| 投稿先 | 原稿 |
|---|---|
| Qiita | [PyQUBOで4都市の巡回セールスマン問題を解く](articles/qiita-tsp-pyqubo.md) |
| Zenn | [同じTSPを2通りのアニーリングで解く](articles/zenn-tsp-two-annealers.md) |

Qiitaで付けるタグの候補は `Python`、`PyQUBO`、`QUBO`、`組合せ最適化` です。

## 実行方法

リポジトリのルートで実行します。Python 3.12で検証しました。

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r annealing/requirements.txt

python annealing/tsp_demo.py
python annealing/tsp_benchmark.py tsp_benchmark.csv
```

4都市デモは巡回経路と全探索の結果を表示し、作業ディレクトリに `tsp_4cities.png` を保存します。検証時の両者の巡回距離は `9.048627` でした。

比較実験の記録は [tsp_benchmark.csv](results/tsp_benchmark.csv) にあります。ベンチマークスクリプトを再実行すると、指定したパスに新しいCSVを出力します。実行時間は環境によって変わります。

- `case_seed` は都市座標、`sampler_seed` は探索の乱数シードです。
- `penalty_over_max_distance` は最大辺長に対するペナルティ係数の比です。
- `distance` と `gap_percent` は、制約を満たす経路をサンプルできたときの最良値です。実行可能なサンプルがない場合は空欄です。
- `valid_reads` と `num_reads` はQUBO版の制約充足サンプル数と読み出し数です。
- `seconds` は巡回順版では最近傍法による初期化と探索、QUBO版ではモデル構築・コンパイルに加え、QUBO変換・サンプリング・復号を含む実測時間です。距離表の作成と全探索は計測外です。

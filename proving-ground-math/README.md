# proving-ground-math

Vibe Science の最初の実践テーマ。Proving Ground で使われている確率・統計を、論文を起点に追試と手計算で理解する。

- ルールと学ぶ順番: [AGENTS.md](AGENTS.md)
- ノート: [単元1 本編](notes/01-bernoulli-binomial.md) / [まとめ](notes/01-bernoulli-binomial-summary.md)
- 「つまり」×『抽象化』×『検証』のハック:
  - [単元2 ベルヌーイ分布と二項分布](notes/02-hack-bernoulli-binomial.md)
  - [単元3 pass@k と pass^k](notes/03-hack-passk.md)
  - [単元4 標準誤差と中心極限定理（pg plan と 40ドル予算の関係）](notes/04-hack-se-clt.md)
  - [単元5 Wilson 区間](notes/05-hack-wilson.md)
  - [単元6 タスク（クラスタ）単位のブートストラップ](notes/06-hack-cluster-bootstrap.md)
- 検証コード: `experiments/`（`python3 experiments/hack0N_*.py` で再現。必要なのは numpy と scipy。実行結果は `experiments/results/`）

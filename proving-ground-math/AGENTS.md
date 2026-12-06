# AGENTS.md — proving-ground-math

このプロジェクトは、[Vibe Science](../README.md) の最初の実践テーマとして、Proving Ground（AIエージェント評価ハーネス `pg`）で使われている数学を理解するための作業場です。
Vibe Scienceの共通ルールは `../AGENTS.md` に従ってください。ここにはこのプロジェクト固有のルールだけを書きます。

## 対象
- Proving Ground本体（読み取り専用。絶対に変更しない）: `/Users/shiokawataiga/work/dev/apps/proving-ground`
  - 仕様の正本: `SPEC.md`（特に §1.2–1.3、§6.4、§7、§13）
  - 統計の実装: `src/proving_ground/stats/`（`passk.py`, `intervals.py`, `aggregate.py`, `compare.py`, `power.py`, `agreement.py`, `separated.py`）

## 学ぶ順番
1. ベルヌーイ分布と二項分布（平均 np、分散 np(1-p)）。入口はベルヌーイの分散の導出。
2. pass@1 と pass^k（`passk.py`、τ-bench の `C(c,k)/C(n,k)`）
3. 標準誤差とサンプルサイズ（√n則、`power.py` と `pg plan`）
4. 集計の単位と独立性（同じタスクのk回は独立ではない。SPEC §7.2）
5. ブートストラップ区間（本番の主役）と Wilson 区間（正規近似が壊れる理由を学ぶ教材。本番では未使用）
6. 対応のある比較（`compare.py`。「差がない」と「差があるとは言えない」の区別）
7. 後回し: κ係数、層別・加重平均、長さバイアス

## 合格基準
- PGの統計関数を一つずつ開き、数式を紙に書き、小さな例の手計算とコードの出力が一致すること。
- AIが作った測定器を自分の言葉で説明できない状態をゴールにしない。

## 進め方
- 各単元は `../docs/learning-loop.md` のループ（一次情報 → 5点抽出 → 追試 → 反証テスト → 検証ログ）で回す。
- 一次情報の起点: Miller "Adding Error Bars to Evals"（arXiv:2411.00640）、τ-bench（arXiv:2406.12045）。
- 各レッスンには図解を必ず入れる（Mermaid のフロー図と `xychart-beta` のグラフ。`../AGENTS.md` の「説明には必ず図解を使う」に従う）。
- 手計算で照合できる小さな数値例（n=4〜10程度）を必ず添える。
- 単元ごとのノートと検証コードは `notes/` と `experiments/` に置く。

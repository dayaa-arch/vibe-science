# 単元 1：ベルヌーイ分布と二項分布 — 「合否 1 ビット」から誤差棒と必要件数が生まれるまで

この単元のまとめ（考え方の核、Proving Ground での使われ方、なぜ重要か）は [01-bernoulli-binomial-summary.md](01-bernoulli-binomial-summary.md) にあります。

> **この単元の一次情報と位置づけ**
> AI エージェント評価における「誤差棒」の起点となる一次情報は、Evan Miller, *"Adding Error Bars to Evals: A Statistical Approach to Language Model Evaluations"*（arXiv:2411.00640）です（[SPEC.md §1.3](https://github.com/dayaa-arch/proving-ground/blob/main/SPEC.md#L55)・[§7.2](https://github.com/dayaa-arch/proving-ground/blob/main/SPEC.md#L569) で参照）。二値割合の区間補正の原著は Edwin B. Wilson (1927)（[intervals.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py#L56)）。
>
> **一次情報（Miller 2024）の 5 点構造（単元 1 に関わる範囲）**
> - **問い**：LLM 評価で出た「成功率 80%」という点推定は、どれくらい偶然のブレを含んでいるか？
> - **仮説**：各問の合否（0/1）を確率変数として扱えば、中心極限定理と標準誤差によって不確実性を数値化できる。
> - **前提条件**：評価問題が母集団から独立同分布（i.i.d.）に選ばれていること（クラスタや再試行がある場合は別の補正が必要）。
> - **検証手法**：二値結果の標本平均 $\hat{p}$ に対する標準誤差 $\mathrm{SE} = \sqrt{\hat{p}(1-\hat{p})/n}$ と、クラスタ補正・ペア差の標準誤差で区間を構成する。
> - **限界**：同じタスクの繰り返し試行を独立とみなしてプールすると誤差棒が過小になり、また標本が小さい端（$p \approx 0, 1$）では単純な正規近似が破綻する。

---

## (1) つまりどういうことか（構造の直感）

チャットボットを 1 回テストして「合格（1）」か「不合格（0）」かを見ることは、**表の出る確率 $p$ がわからない歪んだコインを 1 回投げる**のと同じです。

ソフトウェアエンジニアの感覚で言えば、ボットの「本当の実力 $p$」は直接読めない内部状態であり、テスト結果の 0/1 列はそこに**測定ノイズ（量子化ノイズ）が乗った観測ログ**です。この現象を支配している構造は、たった 2 つの綱引きで決まります。

1. **「どちらに転ぶかわからない度合い」の綱引き：$p$ と $(1-p)$ の掛け算**
   - 必ず落ちるボット（$p=0$）や、必ず通るボット（$p=1$）の結果は毎回同じなので、**ブレ（分散）は 0** です。
   - いちばんブレが大きいのは、半々で通ったり落ちたりする $p=0.5$ のとき。
   - つまり、1 回の観測のブレは「成功しやすさ $p$」と「失敗しやすさ $1-p$」の掛け算 **$p(1-p)$** で決まります。両端（0 と 1）が 0、真ん中（0.5）が頂点（0.25）になる**上に凸の放物線**です。

2. **「ブレ」と「回数」の綱引き：件数 $n$ はルート $\sqrt{n}$ でしか効かない**
   - コインを $n$ 回投げて平均をとると、偶然の上振れと下振れが打ち消し合います。
   - ただし、誤差（標準誤差）は $1/n$ ではなく **$1/\sqrt{n}$** でしか縮みません。
   - **誤差を半分にするには、テスト件数は 2 倍ではなく 4 倍必要**になります。これが評価コストが急に跳ね上がる根本原因です。

> **一言でいうと**：
> 合否 1 回のブレは $p(1-p)$ で決まり、それを $n$ 回束ねて平均しても、残るノイズの大きさは $\sqrt{p(1-p)/n}$ として最後までついて回る。Proving Ground の区間計算も、必要件数計算（`pg plan`）も、すべてこの 1 つの式が根っこにある。

```mermaid
flowchart LR
    A["1回の試行 X (ベルヌーイ分布): 平均 p, 分散 p(1-p)"]
    -->|"独立に n 回足す"| B["n回の合計 S (二項分布): 平均 np, 分散 np(1-p)"]
    -->|"n で割る (S / n)"| C["標本成功率 p_hat (pass@1): 平均 p, 分散 p(1-p)/n"]
    -->|"平方根をとる"| D["標準誤差 SE: sqrt(p(1-p)/n)"]
```

**この図から読み取ること**：1 回の合否のブレ $p(1-p)$ は $n$ 回足して $n$ で割ることで $1/n$ に縮み、平方根をとった標準誤差としては $1/\sqrt{n}$ の速さでしか小さくならない。

---

## (2) ベルヌーイ分布の平均と分散 $p(1-p)$ の導出（手で追える形）

1 回の独立した合否判定の結果を確率変数 $X$ と書きます。合格なら $X=1$、不合格なら $X=0$ です。

$$
X = \begin{cases}
1 & \text{（確率 } p \text{ で合格）} \\
0 & \text{（確率 } 1-p \text{ で不合格）}
\end{cases}
$$

このように「確率 $p$ で 1、確率 $1-p$ で 0 をとる分布」を**ベルヌーイ分布** $\mathrm{Bernoulli}(p)$ と呼びます。

### ステップ 1：期待値（平均）$E[X]$ を求める

期待値とは「取りうる値 × その確率」をすべて足したものです。値は $1$ と $0$ の 2 つしかないので、そのまま足します。

$$
E[X] = 1 \cdot p + 0 \cdot (1-p) = p
$$

平均はそのまま成功率 $p$ になります。ここまでは直感どおりです。

### ステップ 2：分散 $\mathrm{Var}(X)$ を「定義どおり」に展開する

分散とは「**平均 $p$ からのズレの 2 乗**の期待値」、つまり $\mathrm{Var}(X) = E[(X - p)^2]$ です。
取りうる値はやはり $X=1$ と $X=0$ の 2 パターンしかないので、両方書いて足すだけです。

- $X = 1$ のとき（確率 $p$）：平均からのズレは $(1 - p)$、その 2 乗は $(1 - p)^2$
- $X = 0$ のとき（確率 $1-p$）：平均からのズレは $(0 - p) = -p$、その 2 乗は $p^2$

したがって、

$$
\begin{aligned}
\mathrm{Var}(X)
&= (1 - p)^2 \cdot p + (0 - p)^2 \cdot (1 - p) \\
&= p(1 - p)^2 + p^2(1 - p) \\
&= p(1 - p)\,\bigl\{(1 - p) + p\bigr\} \\
&= p(1 - p) \cdot 1 \\
&= p(1 - p)
\end{aligned}
$$

最後の 1 行で共通因数 $p(1-p)$ をくくり出すと、括弧の中が $(1-p) + p = 1$ と綺麗に消えます。

### 別ルート（もっと速い検算）：$E[X^2] - (E[X])^2$ を使う

0 と 1 は **2 乗しても値が変わらない**（$0^2 = 0,\; 1^2 = 1$、つまり $X^2 = X$）という性質があります。
分散の公式 $\mathrm{Var}(X) = E[X^2] - (E[X])^2$ に当てはめると 2 行で出ます。

$$
E[X^2] = E[X] = p
$$
$$
\mathrm{Var}(X) = E[X^2] - (E[X])^2 = p - p^2 = p(1 - p)
$$

### 形の直感を確認しておく

| 成功率 $p$ | 分散 $p(1-p)$ | 標準偏差 $\sqrt{p(1-p)}$ | Vibe（直感） |
|---:|---:|---:|---|
| 0.00 | 0.0000 | 0.000 | 毎回 0。ブレなし |
| 0.10 | 0.0900 | 0.300 | ほぼ 0 だがたまに 1 が出る |
| 0.20 | 0.1600 | 0.400 | $p=0.80$ と左右対称 |
| **0.50** | **0.2500** | **0.500** | **最大値。いちばん予測不能** |
| 0.80 | 0.1600 | 0.400 | けっこう安定して 1 が出る |
| 0.90 | 0.0900 | 0.300 | ほぼ 1 だがたまに 0 が出る |
| 1.00 | 0.0000 | 0.000 | 毎回 1。ブレなし |

```mermaid
xychart-beta
    title "ベルヌーイ分散 p(1-p) の放物線（p = 0.0〜1.0）"
    x-axis "成功率 p" ["0.0", "0.1", "0.2", "0.3", "0.4", "0.5", "0.6", "0.7", "0.8", "0.9", "1.0"]
    y-axis "分散 p(1-p)" 0 --> 0.30
    line [0.00, 0.09, 0.16, 0.21, 0.24, 0.25, 0.24, 0.21, 0.16, 0.09, 0.00]
```

**この図から読み取ること**：ベルヌーイ分散 $p(1-p)$ は $p=0.5$ を頂点（$0.25$）とする左右対称の放物線になり、両端（$p=0, 1$）に近づくほど 1 回の観測のブレは小さくなる。

---

## (3) そこから二項分布と標準誤差 $\sqrt{p(1-p)/n}$ へ

同じ確率 $p$ を持つ**互いに独立な**ベルヌーイ試行を $n$ 回行い、結果を $X_1, X_2, \dots, X_n$ とします。

### ステップ 1：合計 $S$ が従う「二項分布」

合格数（1 の個数）の合計を $S = X_1 + X_2 + \dots + X_n$ とします。
$n$ 回中ちょうど $c$ 回合格する確率は、「どの $c$ 回が合格するか」の選び方が $\binom{n}{c} = \frac{n!}{c!(n-c)!}$ 通りあり、各パターンの確率が $p^c(1-p)^{n-c}$ なので、

$$
P(S = c) = \binom{n}{c}\, p^c (1 - p)^{n-c} \qquad (c = 0, 1, \dots, n)
$$

これが**二項分布** $\mathrm{Binomial}(n, p)$ です。

合計 $S$ の期待値と分散は、独立な和の性質から一気に出ます。

- **期待値の線形性**（独立でなくても常に成り立つ）：
  $$E[S] = E[X_1] + \dots + E[X_n] = \underbrace{p + \dots + p}_{n\text{ 個}} = np$$
- **独立な和の分散は足し算になる**（ここで**独立性の仮定**を初めて使う）：
  $$\mathrm{Var}(S) = \mathrm{Var}(X_1) + \dots + \mathrm{Var}(X_n) = \underbrace{p(1-p) + \dots + p(1-p)}_{n\text{ 個}} = np(1-p)$$

```mermaid
xychart-beta
    title "二項分布 Binomial(n=10, p=0.7) の確率分布"
    x-axis "合格数 k" [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    y-axis "確率 P(S = k)" 0 --> 0.30
    bar [0.000006, 0.000138, 0.001447, 0.009002, 0.036757, 0.102919, 0.200121, 0.266828, 0.233474, 0.121061, 0.028248]
```

**この図から読み取ること**：真の成功率が $p=0.7$ でも $n=10$ 回では期待値 $k=7$（約 $26.68\%$）を中心に広く散らばり、$k=5$（約 $10.29\%$）や $k=9$（約 $12.11\%$）のように平均から外れた結果も普通に起きる。

### ステップ 2：割合 $\hat{p} = S/n$ の分散と標準誤差（SE）

私たちがレポートに書くのは合計件数 $S$ ではなく、**標本成功率** $\hat{p} = \frac{S}{n}$ です。
変数を定数 $1/n$ 倍すると、期待値は $1/n$ 倍になりますが、**分散は 2 乗の単位なので $(1/n)^2 = 1/n^2$ 倍**になります（$\mathrm{Var}(aY) = a^2 \mathrm{Var}(Y)$）。

$$
E[\hat{p}] = E\!\left[\frac{S}{n}\right] = \frac{np}{n} = p
$$

$$
\mathrm{Var}(\hat{p}) = \mathrm{Var}\!\left(\frac{S}{n}\right) = \frac{1}{n^2}\,\mathrm{Var}(S) = \frac{np(1-p)}{n^2} = \frac{p(1-p)}{n}
$$

これの平方根をとって元の「割合」の単位に戻したものが、**標本比率の標準誤差（Standard Error, SE）**です。

$$
\mathrm{SE}(\hat{p}) = \sqrt{\frac{p(1-p)}{n}}
$$

現実には真の $p$ を知らないので、手元のデータから得た $\hat{p} = c/n$ を差し込んで推定標準誤差 $\widehat{\mathrm{SE}} = \sqrt{\hat{p}(1-\hat{p})/n}$ とします。

```mermaid
xychart-beta
    title "標準誤差 SE = sqrt(0.25 / n) が sqrt(n) で縮む様子（p = 0.5）"
    x-axis "独立な試行回数 n" ["1", "4", "9", "16", "25", "50", "100"]
    y-axis "標準誤差 SE" 0 --> 0.55
    line [0.5000, 0.2500, 0.1667, 0.1250, 0.1000, 0.0707, 0.0500]
```

**この図から読み取ること**：標準誤差は $n=1 \to 4 \to 16$ と件数を 4 倍にするたびに半分（$0.5000 \to 0.2500 \to 0.1250$）になり、$n$ が増えるほど追加コストに対する誤差縮小の効き目は急激に鈍くなる。

> **ここで立ち止まって確認すべき 1 点**
> $\mathrm{Var}(S) = np(1-p)$ へ進んだ瞬間に、「$X_1, \dots, X_n$ が**互いに独立**である」という仮定を使いました。もし $X_i$ 同士が正の相関を持つ（同じタスクを $k$ 回回すなど）と、共分散 $\mathrm{Cov}(X_i, X_j) > 0$ が足し算に混ざるため、**本当の分散は $np(1-p)$ より大きくなります**。つまり $\sqrt{p(1-p)/n}$ をそのまま当てはめると、誤差を実際より小さく見積もってしまいます（セクション (5)・(6) で再登場します）。

---

## (4) $n=5$ と $n=10$ の小さな数値例の手計算

電卓と紙だけで追える 4 つのケースを並べます。

### 例 A：$n = 5,\; c = 4$（独立な 5 タスク中 4 タスク合格）

1. **標本成功率**：
   $$\hat{p} = \frac{4}{5} = 0.80$$
2. **1 タスクあたりのベルヌーイ分散**：
   $$\hat{p}(1-\hat{p}) = 0.80 \times 0.20 = 0.16$$
3. **標準誤差**：
   $$\widehat{\mathrm{SE}} = \sqrt{\frac{0.16}{5}} = \sqrt{0.032} \approx 0.1789$$
4. **二項分布で「本当に $p=0.8$ なら 5 回中何回通るか」を確認**：
   - $P(S=5) = \binom{5}{5}(0.8)^5(0.2)^0 = 1 \times 0.32768 \approx 32.8\%$
   - $P(S=4) = \binom{5}{4}(0.8)^4(0.2)^1 = 5 \times 0.08192 = 40.96\%$
   - $P(S=3) = \binom{5}{3}(0.8)^3(0.2)^2 = 10 \times 0.02048 = 20.48\%$
   - $P(S \le 2) \approx 5.8\%$

   真の実力が 80% のボットでも、$n=5$ では **約 26% の確率で「3/5（60%）以下」という悪い数字が出て、約 33% の確率で「5/5（100%）」という出来すぎた数字が出ます**。
5. **単純な正規近似 95% 区間（Wald 区間）の破綻を見る**：
   $$\hat{p} \pm 1.96\,\widehat{\mathrm{SE}} = 0.80 \pm 1.96 \times 0.1789 = [0.449,\; \mathbf{1.151}]$$
   **上限が 100%（1.0）を突き抜けてしまいます**。小さい $n$ では単純な正規近似が壊れる典型例です。

### 例 B：$n = 10,\; c = 8$（同じ 80% だが $n$ を 2 倍にした場合）

1. $\hat{p} = 8/10 = 0.80$、$\hat{p}(1-\hat{p}) = 0.16$
2. $\widehat{\mathrm{SE}} = \sqrt{0.16 / 10} = \sqrt{0.016} \approx 0.1265$
3. 例 A との比較：件数 $n$ を **2 倍**（$5 \to 10$）にしたのに、SE は半分ではなく $1/\sqrt{2} \approx 0.707$ 倍（$0.1789 \to 0.1265$）にしかなりません。
4. 単純な正規近似 95% 区間：$0.80 \pm 1.96 \times 0.1265 = [0.552,\; \mathbf{1.048}]$（まだ 1.0 をはみ出す）。

### 例 C：$n = 10,\; c = 5$（件数は 10 だが成功率が真ん中の 50%）

1. $\hat{p} = 5/10 = 0.50$、$\hat{p}(1-\hat{p}) = 0.50 \times 0.50 = \mathbf{0.25}$（最大分散）
2. $\widehat{\mathrm{SE}} = \sqrt{0.25 / 10} = \sqrt{0.025} \approx 0.1581$
3. 例 B と比べると、同じ $n=10$ でも $p=0.5$ の方が $p=0.8$ より SE が **1.25 倍大きい**（$\sqrt{0.25/0.16} = 5/4 = 1.25$）。

### 例 D：$n = 10,\; c = 10$（全問合格のワナ）

1. $\hat{p} = 10/10 = 1.00$
2. $\hat{p}(1-\hat{p}) = 1.00 \times 0.00 = \mathbf{0}$
3. $\widehat{\mathrm{SE}} = \sqrt{0 / 10} = \mathbf{0}$
4. 単純な正規近似区間は **$[1.00,\; 1.00]$（幅ゼロ）**に潰れます。しかし「10 回連続で通った」ことは「真の成功率が 100% 確定」を意味しません（もし真の成功率が $0.80$ でも、$0.8^{10} \approx 10.7\%$ の確率で 10 戦全勝します）。

```mermaid
xychart-beta
    title "例 A〜D の推定標準誤差 SE の比較"
    x-axis "ケース (n, c)" ["A (5,4)", "B (10,8)", "C (10,5)", "D (10,10)"]
    y-axis "推定標準誤差 SE" 0 --> 0.20
    bar [0.1789, 0.1265, 0.1581, 0.0000]
```

**この図から読み取ること**：件数を 2 倍にしても SE は 0.707 倍にしかならず（A→B）、同じ $n=10$ でも中央の $p=0.5$（C）は $p=0.8$（B）より大きく、全勝（D）では SE が 0 に潰れて不確実性を見失う。

---

## (5) Proving Ground のコードのどこにつながっているか

`src/proving_ground/stats/` を開くと、いま導出した 3 つのパーツ（$c/n$、$p(1-p)$、$\sqrt{p(1-p)/n}$）がそのまま形になって現れます。

```mermaid
flowchart TD
    V["試行の合否 0/1 (verdicts)"]
    V --> TT["passk.py: task_tallies / TaskTally (S = c, n)"]
    V --> VR["separated.py: violation_rate (違反あり=1 の平均)"]

    TT --> P1["passk.py: pass_at_1 (標本比率 p_hat = c / n)"]
    P1 --> AGG["aggregate.py: _summarize_slice (unit='task')"]
    AGG --> BOOT["intervals.py: bootstrap_interval (本番の区間推定)"]

    TT -. 独立な単位のみ .-> WIL["intervals.py: wilson_interval (p(1-p)/n + 端の補正)"]
    P1 --> CMP["compare.py: compare_tallies (ペア差の SE = s / sqrt(n))"]

    VAR["ベルヌーイ分散 p(1-p)"] --> WIL
    VAR --> PWR["power.py: required_trials_two_proportions (pg plan の必要件数)"]
```

**この図から読み取ること**：合否の集計（`task_tallies`）から標本比率（`pass_at_1`）を経て本番の区間（`bootstrap_interval`）や比較（`compare_tallies`）へ流れる一方、ベルヌーイ分散 $p(1-p)$ の式は `wilson_interval` と `pg plan`（`required_trials_two_proportions`）の心臓部に直接組み込まれている。

### ① 合否のカウントと標本比率 $\hat{p} = c/n$：[passk.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/passk.py)

- [`TaskTally`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/passk.py#L18-L25)（18〜25行目）と [`task_tallies`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/passk.py#L38-L49)（38〜49行目）：
  48行目の `nc[1] += verdicts[trial.trial_id]` で、`bool` の合否（`True=1, False=0`）をそのまま足し上げ、タスクごとの `(n, c)` を作っています。まさに $S = \sum X_i$ の集計です。
- [`pass_at_1`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/passk.py#L67-L70)（67〜70行目）：
  70行目の `return c / n` が標本比率 $\hat{p}$ そのものです。
- 同様に [separated.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/separated.py#L116-L133) の [`violation_rate`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/separated.py#L127)（127行目）でも、`sum(bool(p.violations) for p in task) / len(task)` として「違反あり=1 / なし=0」のベルヌーイ平均を取っています。

### ② 標準誤差の 2 乗 $p(1-p)/n$ が心臓部に入っている区間：[intervals.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py)

[`wilson_interval`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py#L53-L76)（53〜76行目）を見てください。

```python
# src/proving_ground/stats/intervals.py L62-L66
z = _z(level)
p = successes / n
denom = 1 + z**2 / n
center = (p + z**2 / (2 * n)) / denom
half = z * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
```

66行目のルートの中にある **`p * (1 - p) / n`** が、まさに先ほど導出した $\mathrm{Var}(\hat{p}) = p(1-p)/n$ です。
単純な正規近似 $z \sqrt{p(1-p)/n}$ だと、例 A のように 1 を超えたり、例 D（$p=1$）で幅 0 に潰れたりするため、Wilson 区間（1927）はそこに `z**2 / (4 * n**2)` を足し、`denom = 1 + z**2 / n` で割って端での崩壊を防いでいます（詳しい導出は単元 5 で扱います）。

なお、1〜4行目と18行目（`AggregationUnit = Literal["task", "cluster"]`）にあるとおり、**同じタスクの $k$ 回試行は独立ではないため、試行をプールして `wilson_interval` に渡す経路は型と実行時の両方で塞がれています**。本番の集計（[aggregate.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/aggregate.py#L78-L83)）ではタスク単位の [`bootstrap_interval`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py#L92-L128) が主役で、`wilson_interval` は独立とみなせる単位の二値割合に対する関数（かつ正規近似の限界を学ぶ教材）という位置づけです。

### ③ $p(1-p)$ の山が必要件数を決めている：[power.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/power.py)

`pg plan` が呼ぶ [`required_trials_two_proportions`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/power.py#L18-L40)（18〜40行目）を見てください。

```python
# src/proving_ground/stats/power.py L36-L40
p_bar = (p1 + p2) / 2
z_a = norm.ppf(1 - alpha / 2)
z_b = norm.ppf(power)
num = z_a * math.sqrt(2 * p_bar * (1 - p_bar)) + z_b * math.sqrt(p1 * (1 - p1) + p2 * (1 - p2))
return math.ceil(num**2 / delta**2)
```

39行目に、ベルヌーイ分散 **`p(1-p)` が 2 か所**現れています。
- `p1 * (1 - p1) + p2 * (1 - p2)`：独立な 2 群の成功率の差 $\hat{p}_1 - \hat{p}_2$ の分散は $\frac{p_1(1-p_1)}{n} + \frac{p_2(1-p_2)}{n}$ になるため、その分子です。
- `2 * p_bar * (1 - p_bar)`：「2 群に差がない（両方 $\bar{p}$）」という帰無仮説の下での差の分散 $\frac{\bar{p}(1-\bar{p})}{n} + \frac{\bar{p}(1-\bar{p})}{n}$ の分子です。
- そして 40行目の `num**2 / delta**2` が、**「差 $\delta$ が半分になると必要件数は 4 倍、1/3 になると約 9〜10 倍」**（[SPEC.md §7.4](https://github.com/dayaa-arch/proving-ground/blob/main/SPEC.md#L582)）を生む正体です。さらに $p(1-p)$ は $p=0.5$ で最大になるため、**同じ $\delta$ を検出するにも、ベースラインが 0.5 付近のほうが 0.8〜0.9 付近より多くの件数が必要**になります。

### ④ 補足：$\sqrt{n}$ 則の一般形：[compare.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/compare.py)

[`compare_tallies`](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/compare.py#L61-L93) の 89行目にある `se=float(np.std(d, ddof=1)) / math.sqrt(n)` も、同じ「1 単位あたりの標準偏差 ÷ $\sqrt{n}$」の構造（Miller 論文の式 7）です。二値（0/1）の特別な場合が $\sqrt{p(1-p)} / \sqrt{n}$ だった、と捉えると全体がつながります。

---

## (6) このモデルが無視している現実の要因（Guardrails）

ベルヌーイ分布・二項分布は綺麗ですが、現実の AI エージェント評価では**前提が静かに壊れる場所**が少なくとも 5 つあります。ここを見落とすと「それっぽいが嘘の誤差棒」になります。

1. **独立性の崩壊（同じタスクの $k$ 回繰り返し・共有シナリオ）**
   - 同じ（シナリオ × ペルソナ）を $k=8$ 回回した結果は独立ではありません。難しいタスクは 8 回連続で落ちやすく、簡単なタスクは 8 回連続で通りやすい（級内相関がある）。
   - 15 シナリオ × 6 ペルソナ × $k=8 = 720$ 試行を「$n=720$ の二項分布」として $\sqrt{p(1-p)/720}$ に入れると、**真の誤差より大幅に狭い、過信した区間**が出てしまいます。Proving Ground が `unit="task"`（$n=90$）を強制するのはこのためです（単元 4 で深掘り）。
2. **同一確率 $p$ の崩壊（タスクごとの難易度の混在）**
   - 二項分布は「全試行が**同じ**成功率 $p$ を持つ」と仮定します。しかし現実には、簡単なタスク（$p_i = 0.99$）と難問（$p_i = 0.10$）が混ざっています（ポアソン二項分布）。
   - 難易度がばらついていると、タスク単位のばらつきと試行単位のばらつきの関係が単純な $p(1-p)$ からズレます。
3. **非定常性（時刻・モデル更新・キャッシュによるドリフト）**
   - API の裏側のモデルサイレント更新、レートリミットによるタイムアウト、あるいは模擬ユーザーのキャッシュ当たり方で、実行の途中で $p$ 自体が変化することがあります。
4. **測定器そのもののノイズ（採点誤差・模擬ユーザーの Sim2Real Gap）**
   - 二項分布が測っているのは「そのチェック器＋その模擬ユーザーに対して通った割合」のサンプリング誤差だけです。
   - チェック漏れ、LLM ジャッジのぶれ（$\kappa < 1$）、模擬ユーザーが実利用者より協力的すぎるバイアス（[SPEC.md §1.3](https://github.com/dayaa-arch/proving-ground/blob/main/SPEC.md#L60) の Sim2Real Gap）は、**$n$ を 100 万に増やしても 1 ミリも縮みません**（分散ではなくバイアスだから）。
5. **端（$p \approx 0, 1$）と小標本での正規近似の破綻**
   - 例 A・例 D で見たとおり、$n$ が小さいときや $c=0, n$ のときに $\hat{p} \pm 1.96\sqrt{\hat{p}(1-\hat{p})/n}$ を使うと、区間が $[0, 1]$ の外にはみ出したり幅 0 になったりします。

```mermaid
flowchart LR
    subgraph IND["独立な試行モデル (80タスク x 1回)"]
        direction TB
        I1["80 個の異なるタスクを各 1 回試行"]
        I2["試行間の共分散 Cov(Xi, Xj) = 0"]
        I3["有効サンプル数 = 80 / 分散は p(1-p)/80"]
        I4["誤差棒は 1/sqrt(80) で適切に縮む"]
        I1 --> I2 --> I3 --> I4
    end

    subgraph COR["同じタスクの k 回繰り返し (10タスク x 8回)"]
        direction TB
        C1["同じ 10 タスクを各 8 回ずつ試行"]
        C2["同一タスク内で正の相関 Cov(Xi, Xj) > 0"]
        C3["共分散が足され真の分散は p(1-p)/80 より大"]
        C4["n=80 を入れると誤差棒を過小評価 → unit='task' (n=10) が必須"]
        C1 --> C2 --> C3 --> C4
    end
```

**この図から読み取ること**：総試行数が同じ 80 回でも、同一タスクを繰り返すと正の共分散が誤差に上乗せされるため、独立モデルの式に総試行数をそのまま入れると誤差棒を実態より狭く見積もってしまう。

### 反証テスト用スニペット（前提を壊してズレを観察する）

手元で次のスクリプトを動かすと、「独立な $n=80$」と「同じタスク 10 個 × $k=8$ 回（＝合計 80 試行だが独立ではない）」で、標本成功率の実際のブレ幅がどれだけズレるか体感できます。

```python
import random, math

def simulate(n_tasks: int, k: int, task_ps: list[float], trials: int = 5000, seed: int = 42):
    rng = random.Random(seed)
    rates = []
    for _ in range(trials):
        # 母集団から n_tasks 個のタスクを選び、各タスクを k 回試行する
        chosen = [rng.choice(task_ps) for _ in range(n_tasks)]
        passed = sum(1 for p in chosen for _ in range(k) if rng.random() < p)
        rates.append(passed / (n_tasks * k))
    mean = sum(rates) / len(rates)
    empirical_se = math.sqrt(sum((r - mean) ** 2 for r in rates) / (len(rates) - 1))
    naive_se = math.sqrt(mean * (1 - mean) / (n_tasks * k))  # 720試行を独立と誤認したSE
    return mean, empirical_se, naive_se

# 易しいタスク(p=0.95)と難しいタスク(p=0.25)が半々の世界（平均p=0.60）
world = [0.95] * 50 + [0.25] * 50

# ケース1: 独立な80タスク × 1回
print("80タスク×1回:", simulate(80, 1, world))
# ケース2: 10タスク × 8回（総試行数は同じ80）
print("10タスク×8回:", simulate(10, 8, world))
```

ケース 2 では、総試行数は同じ 80 なのに `empirical_se` が `naive_se` の **2 倍以上**に膨らむはずです。「現実データとのズレ（残差）」が独立性違反を教えてくれます。

```mermaid
xychart-beta
    title "独立モデルの予測 SE（naive）と実測 SE（empirical）のズレ（seed=42）"
    x-axis "条件と指標" ["80x1 予測", "80x1 実測", "10x8 予測", "10x8 実測"]
    y-axis "標準誤差 SE" 0 --> 0.14
    bar [0.0548, 0.0548, 0.0548, 0.1178]
```

**この図から読み取ること**：独立な 80×1 では予測と実測が $0.0548$ で一致するのに対し、相関がある 10×8 では予測 $0.0548$ に対して実測が $0.1178$（約 2.15 倍）まで膨らみ、独立性違反の残差がはっきりと現れる。

---

## (7) 手計算とコードを照合するための練習問題（3 問）

紙とペンで解いたあと、`proving-ground` ディレクトリから Python（例：`uv run python -c "..."`）で実際の `proving_ground.stats` の出力と照合してください。解答は末尾にあります。

### 問題 1：ベルヌーイ分散・標準誤差・$\sqrt{n}$ 則（`pass_at_1` と `wilson_interval`）

独立とみなせる **8 タスク** を評価し、**6 タスク** が合格した（$n = 8,\; c = 6$）。

1. 標本成功率 $\hat{p}$、ベルヌーイ分散 $\hat{p}(1-\hat{p})$、推定標準誤差 $\widehat{\mathrm{SE}} = \sqrt{\hat{p}(1-\hat{p})/n}$ を手計算せよ。
2. 同じ成功率 $\hat{p} = 0.75$ のまま、標準誤差を**ちょうど半分**にしたい。独立なタスク数 $n$ はいくつ必要か。
3. 単純な正規近似 95% 区間 $\hat{p} \pm 1.96\,\widehat{\mathrm{SE}}$ を計算したうえで、コードの `pass_at_1(8, 6)` と `wilson_interval(6, 8, unit="task")` の結果と比べ、何が起きているか確認せよ。

### 問題 2：全勝時の崩壊と `wilson_interval` の手計算照合

独立とみなせる **10 タスク** を評価し、**10 タスクすべて**が合格した（$n = 10,\; c = 10$）。

1. $\hat{p}$、$\hat{p}(1-\hat{p})$、$\widehat{\mathrm{SE}}$ を手計算せよ。この結果だけから「真の成功率は 100% $\pm$ 0% である」と報告すると何がまずいか、1 文で説明せよ。
2. [intervals.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py#L64-L66)（64〜66行目）の式に $p = 1,\; n = 10,\; z \approx 1.96$ を代入し、Wilson 95% 区間の下限 `lo` を手計算せよ（ヒント：$p(1-p)=0$ なので式が大きく簡単になり、`lo = 1 / (1 + z**2 / n)` に帰着する）。
3. `wilson_interval(10, 10, unit="task")` の出力と照合せよ。

### 問題 3：$p(1-p)$ の放物線と `required_trials_two_proportions`（`pg plan`）

成功率の **+0.10 の改善**（$\delta = 0.10$）を検出したい（$\alpha = 0.05,\; \text{power} = 0.80$）。次の 2 つのケースを比べる。
- **ケース I**：ベースライン $p_1 = 0.50 \to p_2 = 0.60$
- **ケース II**：ベースライン $p_1 = 0.80 \to p_2 = 0.90$

1. 計算する前に、どちらがより多くの件数を必要とするか、**$p(1-p)$ の形だけ**から予測せよ。
2. [power.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/power.py#L36-L40)（36〜40行目）の式に $z_{0.975} \approx 1.960$、$z_{0.80} \approx 0.8416$ を代入し、両ケースの必要件数を手計算せよ（ヒント：$p_1(1-p_1) + p_2(1-p_2)$ の平方根はどちらも綺麗な小数になる）。
3. `required_trials_two_proportions(0.5, 0.1)` と `required_trials_two_proportions(0.8, 0.1)` の出力と照合せよ。

---

## 練習問題の解答と照合コマンド

### 照合用 Python ワンライナー

```python
from proving_ground.stats.passk import pass_at_1
from proving_ground.stats.intervals import wilson_interval
from proving_ground.stats.power import required_trials_two_proportions

print("Q1 pass_at_1:", pass_at_1(8, 6))
print("Q1 wilson:   ", wilson_interval(6, 8, unit="task"))
print("Q2 wilson:   ", wilson_interval(10, 10, unit="task"))
print("Q3 case I:   ", required_trials_two_proportions(0.5, 0.1))
print("Q3 case II:  ", required_trials_two_proportions(0.8, 0.1))
```

### 問題 1 の答え

1. - $\hat{p} = 6 / 8 = 0.75$
   - $\hat{p}(1-\hat{p}) = 0.75 \times 0.25 = 0.1875$
   - $\widehat{\mathrm{SE}} = \sqrt{0.1875 / 8} = \sqrt{0.0234375} \approx \mathbf{0.1531}$
2. $\widehat{\mathrm{SE}} \propto 1/\sqrt{n}$ なので、SE を $1/2$ 倍にするには $n$ を **$2^2 = 4$ 倍**にする必要がある。よって $n = 8 \times 4 = \mathbf{32}$ タスク。
3. - 単純な正規近似 95% 区間：$0.75 \pm 1.96 \times 0.1531 = [0.4499,\; \mathbf{1.0501}]$（上限が 1.0 を超える）。
   - コード照合：`pass_at_1(8, 6) == 0.75`、`wilson_interval(6, 8, unit="task")` は `lo ≈ 0.4093, hi ≈ 0.9285`。Wilson 区間は $[0, 1]$ の内側に収まり、中央がやや 0.5 側へ引き戻される。

### 問題 2 の答え

1. - $\hat{p} = 10/10 = 1.0$、$\hat{p}(1-\hat{p}) = 0$、$\widehat{\mathrm{SE}} = 0$。
   - **何がまずいか**：有限の 10 回すべてに合格しただけで真の失敗確率が 0 とは言えず（例：真の成功率 80% でも $0.8^{10} \approx 10.7\%$ で 10 戦全勝する）、誤差 0 と報告すると実力の上限を根拠なく断定してしまう。
2. $p = 1,\; n = 10,\; z \approx 1.96$ より $z^2 \approx 3.8416$：
   - $\text{denom} = 1 + 3.8416 / 10 = 1.38416$
   - $\text{center} = (1 + 3.8416 / 20) / 1.38416 = 1.19208 / 1.38416 \approx 0.86123$
   - $\text{half} = 1.96 \times \sqrt{0 + 3.8416 / 400} / 1.38416 = (3.8416 / 20) / 1.38416 = 0.19208 / 1.38416 \approx 0.13877$
   - $\text{lo} = \text{center} - \text{half} = \dfrac{1}{1.38416} \approx \mathbf{0.7225}$、$\text{hi} = \mathbf{1.0000}$
3. コード照合：`wilson_interval(10, 10, unit="task")` は `lo ≈ 0.7225, hi = 1.0`。手計算と 4 桁一致する。「10 回全勝しても、95% 区間の下限は 72% 程度まで下がりうる」という実務上の感覚が手に入る。

### 問題 3 の答え

1. **予測**：**ケース I（$0.50 \to 0.60$）** の方が多くの件数を必要とする。ベルヌーイ分散 $p(1-p)$ は $p=0.5$ で最大（$0.25$）になり、$0.8 \sim 0.9$ に近づくほど小さく（$0.16 \sim 0.09$）なるため、同じ差 $\delta = 0.10$ でも 0.5 付近の方がノイズが大きく埋もれやすいから。
2. **手計算**：
   - **ケース I**（$p_1=0.5,\; p_2=0.6,\; \bar{p}=0.55$）：
     - $2\bar{p}(1-\bar{p}) = 2 \times 0.55 \times 0.45 = 0.495 \;\Rightarrow\; \sqrt{0.495} \approx 0.7036$
     - $p_1(1-p_1) + p_2(1-p_2) = 0.25 + 0.24 = 0.49 \;\Rightarrow\; \sqrt{0.49} = \mathbf{0.7000}$
     - $\text{num} = 1.960 \times 0.7036 + 0.8416 \times 0.7000 \approx 1.3790 + 0.5891 = 1.9681$
     - $\text{num}^2 / \delta^2 = 1.9681^2 / 0.01 \approx 387.34 \;\Rightarrow\; \lceil 387.34 \rceil = \mathbf{388}$
   - **ケース II**（$p_1=0.8,\; p_2=0.9,\; \bar{p}=0.85$）：
     - $2\bar{p}(1-\bar{p}) = 2 \times 0.85 \times 0.15 = 0.255 \;\Rightarrow\; \sqrt{0.255} \approx 0.5050$
     - $p_1(1-p_1) + p_2(1-p_2) = 0.16 + 0.09 = 0.25 \;\Rightarrow\; \sqrt{0.25} = \mathbf{0.5000}$
     - $\text{num} = 1.960 \times 0.5050 + 0.8416 \times 0.5000 \approx 0.9898 + 0.4208 = 1.4106$
     - $\text{num}^2 / \delta^2 = 1.4106^2 / 0.01 \approx 198.97 \;\Rightarrow\; \lceil 198.97 \rceil = \mathbf{199}$
3. **コード照合**：`required_trials_two_proportions(0.5, 0.1) == 388`、`required_trials_two_proportions(0.8, 0.1) == 199`。どちらも手計算と完全一致し、同じ +10 ポイントの改善でも $p=0.5$ 付近は $p=0.8$ 付近の**約 2 倍**の件数が要ることがわかる。

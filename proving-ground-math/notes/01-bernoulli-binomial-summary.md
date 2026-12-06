# まとめ：ベルヌーイ分布と二項分布 — 考え方の核・Proving Ground での使われ方・なぜ重要か

このノートは、単元 1 の本編 [01-bernoulli-binomial.md](01-bernoulli-binomial.md) の要点を実務目線で振り返るためのまとめです。導出の詳細や反証テストのコード、練習問題と解答を確認したいときは本編ノートを参照してください。ここでは「ベルヌーイ分布と二項分布の核（なぜ $\sqrt{n}$ が出てくるのか）」「Proving Ground のどの関数・CLI がどの考え方を使っているか」「AI エージェント評価でなぜこれが外せないのか」の 3 点に絞って整理します。

---

## (a) ベルヌーイ分布と二項分布の核と関係

### 1. 1 回の合否は「歪んだコイン」（ベルヌーイ分布）

チャットボットを 1 回テストして合格（1）か不合格（0）かを見ることは、表が出る確率 $p$ のわからない歪んだコインを 1 回投げるのと同じです。1 回の結果 $X \in \{0, 1\}$ は **ベルヌーイ分布** に従い、平均は $p$、1 回のブレ（分散）は「通りやすさ $p$」と「落ちやすさ $1-p$」の掛け算 **$p(1-p)$** で決まります。

- 必ず落ちる（$p=0$）や必ず通る（$p=1$）なら毎回同じ結果なので分散は $0$。
- いちばん予測しにくい真ん中（$p=0.5$）で分散は最大値 $0.5 \times 0.5 = \mathbf{0.25}$ をとる。
- 成功率が高い $p=0.9$ では分散は $0.9 \times 0.1 = \mathbf{0.09}$ まで小さくなる。

つまり：1 回の合否のブレは $p(1-p)$ で決まり、結果が半々に割れる $p=0.5$ 付近がいちばんブレる。

### 2. 独立に $n$ 回足すと二項分布、$n$ で割ると標本成功率

同じ条件で**互いに独立な**試行を $n$ 回行ったときの合格数の合計 $S = X_1 + \dots + X_n$ が **二項分布** $\mathrm{Binomial}(n, p)$ です。独立なものを足すだけなので、合計の平均は $np$、合計の分散は $np(1-p)$ になります。さらに合計を $n$ で割った標本成功率 $\hat{p} = S/n$ では、偶然の上振れと下振れが打ち消し合い、分散は $1/n$ に縮みます。

```mermaid
flowchart LR
    A["1回の合否 X (ベルヌーイ): 平均 p, 分散 p(1-p)"]
    -->|"独立に n 回足す"| B["合格数 S (二項分布): 平均 np, 分散 np(1-p)"]
    -->|"n で割る (S / n)"| C["標本成功率 p_hat: 平均 p, 分散 p(1-p)/n"]
    -->|"ルートで元の単位へ"| D["標準誤差 SE: sqrt(p(1-p)) / sqrt(n)"]
```

**この図から読み取ること**：1 回の合否（ベルヌーイ）から合計（二項）・成功率を経て標準誤差に至るまで、すべての数式は $p(1-p)$ と $n$ の 2 要素だけで繋がっている。

つまり：独立な試行を $n$ 回束ねて平均することで初めて偶然のブレが相殺され、成功率の分散は $p(1-p)/n$ になる。

### 3. なぜルート（$\sqrt{n}$）で表すのか

「ズレをそのまま足して $n$ で割ればいいのでは？」と思いがちですが、平均からのズレ（$+$ と $-$）をそのまま足すと打ち消し合って $0$ になってしまいます。そこでズレを **2 乗して平均したもの（分散）** を使います。独立なノイズ同士は、直角三角形の斜辺が $a^2 + b^2 = c^2$ になるのと同じ形で、**2 乗した分散の世界でだけきれいに足し算できます**。

1. **合計すると分散は $n$ 倍**：独立な 1 回の分散 $p(1-p)$ を $n$ 個足すので $\mathrm{Var}(S) = np(1-p)$。
2. **平均すると分散は $1/n^2$ 倍**：全体を $1/n$ 倍すると、2 乗の単位である分散は $(1/n)^2 = 1/n^2$ 倍になる。差し引き $\mathrm{Var}(\hat{p}) = \frac{np(1-p)}{n^2} = \frac{p(1-p)}{n}$。
3. **単位を戻すためにルートを取る**：分散の単位は「割合の 2 乗（% の 2 乗）」なので、平方根をとって元の「割合」の単位へ戻す。その結果、標準誤差（SE）は次のように **$1/\sqrt{n}$** の形になる。

$$
\mathrm{SE}(\hat{p}) = \sqrt{\frac{p(1-p)}{n}} = \frac{\sqrt{p(1-p)}}{\sqrt{n}}
$$

いちばんブレが大きい $p=0.5$（1 回の分散 $0.25$、標準偏差 $0.5$）で検算すると、$\mathrm{SE} = 0.5 / \sqrt{n}$ になります。

| 独立な件数 $n$ | 成功率の分散 $0.25 / n$ | 標準誤差 $\mathrm{SE} = 0.5 / \sqrt{n}$ | $n=1$ と比べた誤差の倍率 |
|---:|---:|---:|---:|
| 1 | 0.250000 | **0.500** | 1 倍 |
| 4 | 0.062500 | **0.250** | 1/2 倍（件数 4 倍） |
| 16 | 0.015625 | **0.125** | 1/4 倍（件数 16 倍） |
| 25 | 0.010000 | **0.100** | 1/5 倍（件数 25 倍） |
| 100 | 0.002500 | **0.050** | 1/10 倍（件数 100 倍） |

```mermaid
xychart-beta
    title "p = 0.5 の標準誤差 SE = 0.5 / sqrt(n) の縮み方"
    x-axis "独立な件数 n" ["1", "4", "16", "25", "100"]
    y-axis "標準誤差 SE" 0 --> 0.55
    line [0.500, 0.250, 0.125, 0.100, 0.050]
```

**この図から読み取ること**：標準誤差を半分にするには件数を 4 倍（$n=1 \to 4 \to 16$、$25 \to 100$）にする必要があり、件数が増えるほど追加コストに対する誤差縮小の効き目は急激に鈍る。

なお、[compare.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/compare.py#L89) の `se = float(np.std(d, ddof=1)) / math.sqrt(n)` も同じ一般形「**1 単位の標準偏差 ÷ $\sqrt{n}$**」です。0/1 データなら分子が理論式 $\sqrt{p(1-p)}$ になりますが、比較ではタスクごとのスコア差 $d$ の標準偏差をデータから測っています。そして、この $\sqrt{n}$ の割り算で縮むのは**偶然のブレ（分散）だけ**であり、採点基準の偏りのような系統的なズレ（バイアス）は $n$ をいくら増やしても減りません。

つまり：分散の足し算から元の単位へ戻すためにルートが現れるので、誤差を半分にするコストは常に 4 倍（必要件数は $1/\delta^2$）になり、しかも $n$ で縮むのは偶然のブレに限られる。

---

## (b) Proving Ground のどこでどの考え方を使っているか

単元 1 の考え方は、Proving Ground の統計・検証・レポート実装に直接組み込まれています。

| 考え方 | PG のファイル / 関数 | CLI コマンド | それで何を決めているか |
|---|---|---|---|
| 1 回の合否（0/1）の集計・標本比率 $c/n$・$k$ 回すべて成功する確率の不偏推定量 $\mathrm{C}(c,k)/\mathrm{C}(n,k)$ | [stats/passk.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/passk.py#L38-L70) の `task_tallies` / `pass_at_1` / `pass_hat_k` | `pg report` / `pg compare` | 試行ごとの合否をタスク `(scenario_id, persona_id)` ごとの `(n, c)` に集計し、`pass@1` と主指標 `pass^k` の土台を作る |
| ベルヌーイ分散 $p(1-p)$ と必要件数 $\propto 1/\delta^2$（`math.ceil(num**2 / delta**2)`） | [stats/power.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/power.py#L18-L40) の `required_trials_two_proportions` | `pg plan`（[cli.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/cli.py#L151-L188)） | 想定成功率 `baseline` から差 `delta` を検出するのに必要な群あたりの件数を見積もる（単位の注記は後述） |
| 上記の必要件数をスイート設計の安全網に使う | [schema/loader.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/schema/loader.py#L288-L297) の `validate_suite` | `pg validate`（[cli.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/cli.py#L94-L131)） | `total_trials`（`k × シナリオ数 × ペルソナ数`）が必要件数に足りなければ実行前に件数不足を警告する |
| 独立な単位だけを $n$ に数えるガードと、本番の区間推定 | [stats/intervals.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py#L18-L44) の `AggregationUnit` / `_check_unit`、[bootstrap_interval](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py#L92-L128)、[stats/aggregate.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/aggregate.py#L56-L86) の `_summarize_slice` | `pg report` / `pg compare` | 集計単位を `Literal["task", "cluster"]` に限定して試行プーリングを型と実行時で塞ぎ、`unit="task"` の 95% ブートストラップ区間を出す |
| $p(1-p)/n$ の端での崩壊を防ぐ二値割合の区間（教材・テスト専用） | [stats/intervals.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/intervals.py#L53-L76) の `wilson_interval` | なし（テスト専用：[test_stats_intervals.py](https://github.com/dayaa-arch/proving-ground/blob/main/tests/test_stats_intervals.py#L27) のみ） | 単純な正規近似が $p \approx 0, 1$ や小標本で壊れる理由を扱う関数。本番 CLI の集計経路からは呼ばれない |
| 点推定ではなく区間の下限で意思決定する | [report/build.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/report/build.py#L280-L332) の `_verdict` | `pg report`（[cli.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/cli.py#L415-L459)） | `hard_stops` 違反がなければ `slice_.pass_hat_k.lo`（95% 区間下限）を閾値と比べ、業務ごとに「出せる／条件付き／出せない」を決める |
| $\sqrt{n}$ 則の一般形と、0 をまたぐ区間によるノイズ判定 | [stats/compare.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/compare.py#L61-L93) の `compare_tallies`（`diff`・`se`・`within_noise`） | `pg compare`（[cli.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/cli.py#L361-L412)） | 同じタスクのペア差 $d$ から `bootstrap_interval(..., unit="task")` で差の区間を出し、`se = np.std(d, ddof=1) / math.sqrt(n)` を併記。`diff.lo <= 0 <= diff.hi` なら「差は誤差の範囲内（`within_noise=True`）」と判定する |

実コードを読むうえで押さえておくべき実装上の事実は次の 3 点です。

- **本番の区間は `bootstrap_interval(..., unit="task")`**：[aggregate.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/aggregate.py#L78-L83) や [build.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/report/build.py#L350) をはじめ、本番 CLI はすべてタスク単位のブートストラップを使います。`wilson_interval` は二項分布と正規近似の限界を理解する教材として重要ですが、現在の呼び出し元は [tests/test_stats_intervals.py](https://github.com/dayaa-arch/proving-ground/blob/main/tests/test_stats_intervals.py#L27) に限られます。
- **`pg plan` の出力単位には未決事項がある**：[cli.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/cli.py#L188) の端末表示には「単位: 試行（集計単位をタスクにした後、これをタスク数と読み替えるかは未決）」と明記されています。`pg validate` も [loader.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/schema/loader.py#L289) で `loaded.total_trials < required` として試行数と比較しています。
- **`pg compare` はブートストラップ区間と $\sqrt{n}$ 則の SE を両方出す**：[compare.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/compare.py#L83-L92) では差の区間 `diff` を `bootstrap_interval(d, unit="task", seed=seed)` で作り、`within_noise` を `diff.lo <= 0 <= diff.hi` で判定しつつ、同じ関数内でペア差の標準誤差 `se` を `float(np.std(d, ddof=1)) / math.sqrt(n)` として出力します。

```mermaid
flowchart LR
    M1["0/1 合否の集計と割合"] --> F1["passk.py: task_tallies / pass_at_1 / pass_hat_k"]
    M2["分散 p(1-p) と 1/delta^2"] --> F2["power.py: required_trials_two_proportions"]
    M3["独立な単位のみ (unit='task')"] --> F3["intervals.py: _check_unit / bootstrap_interval"]
    M4["SD/sqrt(n) と差の区間"] --> F4["compare.py: compare_tallies (se / within_noise)"]

    F1 --> F3
    F1 --> F4
    F2 --> C1["pg plan (必要件数の算出)"]
    F2 --> F5["loader.py: validate_suite"] --> C2["pg validate (件数不足の警告)"]
    F3 --> F6["aggregate.py / build.py: _verdict (下限 lo)"] --> C3["pg report (業務判定)"]
    F4 --> C4["pg compare (改善差とノイズ判定)"]
```

**この図から読み取ること**：ベルヌーイ・二項の基本概念が、事前設計（`pg plan` / `pg validate`）、本番判定（`pg report`）、前後比較（`pg compare`）の 4 つの CLI へ枝分かれして実装されている。

つまり：Proving Ground の主要 CLI は、合否のカウント・$p(1-p)$ に基づく件数設計・独立単位の区間推定という単元 1 の骨格をそのままコード化したものになっている。

---

## (c) Proving Ground でなぜこれが重要なのか

Proving Ground が目指すのは、AI エージェントを「社内の数人が触って良さそうだから出す」状態から脱し、安全性や品質について**疑わなくて済む評価**を行うことです。ベルヌーイ分布と二項分布の理解がここで効いてくる理由は 3 つあります。

### 1. 確率的なエージェントでは、1 回の実行（点推定）は信じられない

LLM エージェントの応答は毎回揺れ、合否は確率的に出ます。真の実力が 80% でも少ない件数なら 100% にも 60% にも簡単に振れます。点推定の「80% 出た」「前回より +5% 上がった」だけを見て出荷やモデル乗り換えを決めると、偶然の上振れを実力と誤認するリスクを抱えたままになります。

つまり：点推定だけを信じる評価は、偶然の当たりを引いただけの危険なボットを通過させてしまう。

### 2. 「区間（下限）」「正直な $n$」「コスト計画」の 3 点が揃って初めて疑わなくて済む

- **区間の下限 `lo` で判定する**：[build.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/report/build.py#L318-L327) の `_verdict` が平均値ではなく `lo` を閾値と比べ、[compare.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/compare.py#L92) が 0 をまたぐ差を `within_noise` として弾くことで、「たまたま良く見えただけ」をシステム側で止められます。
- **正直な $n$（独立な単位）を守る**：同じタスクを $k$ 回繰り返した試行数を $n$ に入れると、誤差棒が見せかけだけ細くなり、`lo` が不当に高く出てしまいます。`unit="task"` の強制は、安全側の判定を嘘にしないための生命線です。
- **$1/\delta^2$ のコスト計画を事前に知る**：細かい差（小さな $\delta$）を統計的に見分けようとすると、必要件数と LLM 費用は 2 乗で跳ね上がります。`pg plan` と `pg validate` で先に件数とコストの現実を突きつけるからこそ、「測れない差を測ったつもりになる」無駄な実験を防げます。

つまり：区間下限による保守的な判定、独立な単位による正直な $n$、$1/\delta^2$ を見込んだ事前設計の 3 つが噛み合って初めて、結果を疑わなくて済む評価になる。

### 3. $n$ を増やしても縮まない「系統的バイアス」の限界を知っておく

標準誤差 $1/\sqrt{n}$ が減らしてくれるのは**サンプリングの偶然のブレだけ**です。たとえば、チェック条件の漏れ、LLM ジャッジの採点バイアス、模擬ユーザーが実際の人間より協力的すぎるズレ（[SPEC.md §1.3](https://github.com/dayaa-arch/proving-ground/blob/main/SPEC.md#L60) の Sim2Real Gap）は、件数 $n$ を何倍に増やしても 1 ミリも縮みません。だからこそ Proving Ground は、統計の区間推定だけでなく、決定論的チェック・ジャッジ校正（$\kappa$）・退化ボット検査（`pg sanity`）・模擬ユーザーの忠実さ計測を別軸で組み合わせています。

つまり：二項モデルの守備範囲（偶然のブレ）と守備範囲外（採点や模擬の偏り）を切り分けられるからこそ、数値を過信せずに安全性を担保できる。

---

## (d) 一枚で振り返るまとめ図

```mermaid
flowchart TD
    S1["1. 1回の合否は歪んだコイン (ベルヌーイ: 平均 p)"]
    --> S2["2. 1回のブレは p(1-p) (p=0.5 で最大 0.25、p=0.9 で 0.09)"]
    --> S3["3. 独立に n 回平均しても誤差 SE は 1/sqrt(n) でしか縮まない"]
    --> S4["4. 必要件数とコストは 1/delta^2 で急増 (pg plan / pg validate)"]
    --> S5["5. n に数えてよいのは独立な単位だけ (unit='task' を型と実行時で強制)"]
    --> S6["6. 点推定ではなく区間下限 lo と within_noise で判定 (pg report / pg compare)"]
```

**この図から読み取ること**：「1 回の合否＝歪んだコイン」という出発点から、分散 $p(1-p)$・$1/\sqrt{n}$・$1/\delta^2$・独立な単位・区間下限での判定までが、Proving Ground の設計思想として一本の線で繋がっている。

**つまり：** ベルヌーイ分布と二項分布は単なる確率の教科書知識ではなく、AI エージェントの偶然のブレを正直に見積もり、件数・コスト・出荷判定を根拠あるものにするための Proving Ground の骨格そのものである。

---

## (e) よくある罠

1. **試行回数をそのまま $n$ に数えてしまう**
   - 同じタスク（シナリオ × ペルソナ）を $k$ 回回した結果は互いに独立ではない。総試行数を $n$ に入れると誤差棒が過小になり、実際より自信満々な区間が出てしまう。Proving Ground が `AggregationUnit = Literal["task", "cluster"]` と `_check_unit` で試行プーリングを塞いでいるのはこのため。
   - つまり：繰り返した試行回数は $n$ ではなく、独立なタスク数だけを $n$ に数える。

2. **点推定（平均値）だけで良し悪しや改善を判定する**
   - 「成功率 85% だから出荷」「前回より +4% だから改善」と点推定だけで決めると、$n$ が小さいときの偶然の上振れを実力と取り違える。本番では `_verdict` が区間下限 `lo` で判定し、`pg compare` が `within_noise`（0 を含むか）でノイズを弾く。
   - つまり：意思決定に使うのは点推定ではなく、区間の下限 `lo` と差の区間が 0 をまたがないかの確認である。

3. **$n$ を増やせば解決しない偏り（系統誤差）を無視する**
   - $\mathrm{SE} \propto 1/\sqrt{n}$ で縮むのは偶然のブレだけ。採点基準の甘さ、チェック漏れ、模擬ユーザーと実利用者のギャップ（Sim2Real Gap）といった系統的ズレは、試行を何千回回しても消えない。
   - つまり：件数 $n$ はブレを縮めるだけで、測定器や模擬ユーザーの偏りそのものは別の検証で潰す必要がある。

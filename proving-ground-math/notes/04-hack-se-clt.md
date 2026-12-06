# 単元4 ハック：標準誤差と中心極限定理 — 「4倍やって、やっと半分」

検証コード：[experiments/hack04_se_clt.py](../experiments/hack04_se_clt.py)（実行結果：[results/hack04_se_clt.txt](../experiments/results/hack04_se_clt.txt)）

---

## (A) つまりどういうことなのか

**一言で：独立な $n$ 回の平均のブレ（標準誤差）は $\sqrt{p(1-p)/n}$ で、精度は件数の平方根でしか上がらない。そして $n$ が十分大きければ、そのブレは正規分布（釣り鐘）の形になる。**

- つまり①：標準誤差 SE は「成功率の推定値が、やり直すたびにどれくらい揺れるか」。$\mathrm{SE}=\sqrt{p(1-p)}/\sqrt{n}$。
- つまり②：分母が $\sqrt{n}$ なので、誤差を半分にするには件数4倍、1/10にするには100倍。精度は「買える」が、値段は2乗で上がる。
- つまり③：中心極限定理（CLT）は「独立なブレを大量に足すと、元の形に関係なく釣り鐘になる」という定理。だから「推定値 ± 1.96 SE」で95%区間が作れる。
- つまり④：ただし CLT は「$n$ が十分大きい」ときの近似。$p$ が 0 や 1 に近いほど、必要な $n$ は大きくなる（分布が片側に押しつけられて歪む）。
- つまり⑤：`pg plan` が出す必要件数は、この SE の構造から「見分けたい差 $\delta$ の2乗に反比例」で決まる。**ただし 40ドルの予算はこの式からは出てこない**（下の (C)(iii)）。

**日常のたとえ**：体重計の誤差を、何回も量って平均することで減らす。4回量れば誤差は半分、16回で1/4。でも100回量っても体重計自体が1kgずれていたら（偏り）、そのずれは消えない。

**こういう意味ではない（よくある誤読）**
- ✗「件数を2倍にすれば誤差は半分」→ 半分にするには4倍。
- ✗「CLT があるから、どんな $n$ でも正規分布で区間を作ってよい」→ $n$ が小さい・$p$ が端に近いと壊れる（→ [単元5 Wilson](05-hack-wilson.md)）。
- ✗「$n$ は試行の回数」→ $n$ は独立な単位の数。同じタスクの繰り返しは数えない（→ [単元6](06-hack-cluster-bootstrap.md)）。
- ✗「PG の 40ドルは $\sqrt{n}$ 則で計算された金額」→ コードと仕様を読むと、40ドルは人間が決めた上限で、$\sqrt{n}$ 則から計算された値ではない。

```mermaid
flowchart LR
    A["1回の読めなさ p(1-p)"] -->|"独立な n 回の平均 (分散は 1/n)"| B["SE = sqrt(p(1-p)/n)"]
    B -->|"CLT: n が大きければ釣り鐘"| C["95%区間 = 推定値 ± 1.96 SE"]
    B -->|"差 δ を見分けたい"| D["必要件数 ∝ 1/δ² (pg plan)"]
```
**この図から読み取ること**：「区間の作り方」と「必要件数の計算」は、同じ SE という1本の幹から生えた2本の枝。

---

## (B) 『抽象化』— 最小モデルと、それが壊れる場所

| 項目 | 内容 |
|---|---|
| 最小モデル | $\hat p = S/n$、$\mathrm{SE}=\sqrt{p(1-p)/n}$。CLT により $(\hat p - p)/\mathrm{SE} \approx N(0,1)$ |
| 必要件数のモデル（PG） | $n = \dfrac{\left(z_{1-\alpha/2}\sqrt{2\bar p(1-\bar p)} + z_{1-\beta}\sqrt{p_1(1-p_1)+p_2(1-p_2)}\right)^2}{\delta^2}$（二項比率の差・両側・正規近似） |
| 前提1 | $n$ 個が独立 |
| 前提2 | $n$ が十分大きく、$p$ が端に寄りすぎていない（CLT が効く） |
| 壊れる場所1 | $p=0.98$、$n=10$ のように端で小さいと、分布が片側に潰れて釣り鐘にならない |
| 壊れる場所2 | `pg plan` は「試行が独立」と仮定した件数（JSON 出力の `"unit": "trial"`）。同じタスクの繰り返しを含めると、本当に必要な数はもっと多い（単元6） |

---

## (C) 『検証』

| 予測 | 外れたら抽象が間違い |
|---|---|
| 予測1：$n$ を4倍にするたびに SE は 0.5 倍 | 比が 0.5 から離れる |
| 予測2（CLT）：$n$ を増やすと $\hat p$ の分布の歪み（歪度）が0に近づく。$p$ が端に近いほど遅い | 歪度が減らない / $p$ によらない |
| 予測3：`pg plan` の件数 × $\delta^2$ はほぼ一定（$\propto 1/\delta^2$） | $\delta$ によって大きく変わる |

### (i) 手計算
- $p=0.7$：$\sqrt{0.21}=0.458$。$n=25$ → $0.458/5=0.0917$、$n=100$ → $0.458/10=0.0458$（半分）。
- 必要件数：$\delta$ を 0.10 → 0.05（半分）にすると、件数は $2^2=4$ 倍くらい。

### (ii) シミュレーション（seed=20261206、各20万回）

予測1（$p=0.7$）：

| $n$ | 理論 SE | シミュ SE | 残差 | 前の $n$ との比 |
|---:|---:|---:|---:|---:|
| 25 | 0.0917 | 0.0916 | −0.00007 | — |
| 100 | 0.0458 | 0.0458 | −0.00001 | 0.500 |
| 400 | 0.0229 | 0.0229 | +0.00002 | 0.501 |
| 1600 | 0.0115 | 0.0114 | −0.00001 | 0.499 |

```mermaid
xychart-beta
    title "n を4倍ずつ: 理論SE (線) とシミュSE (棒), p = 0.7"
    x-axis "n" ["25", "100", "400", "1600"]
    y-axis "SE" 0 --> 0.1
    bar [0.0916, 0.0458, 0.0229, 0.0114]
    line [0.0917, 0.0458, 0.0229, 0.0115]
```
**この図から読み取ること**：棒と線は重なり（残差 0.0001 未満）、4倍ごとにきっちり半分になる。

予測2（CLT、標本成功率の歪度。正規分布なら 0）：

| $p$ | $n=10$ | $n=30$ | $n=100$ | $n=1000$ |
|---:|---:|---:|---:|---:|
| 0.50 | −0.005 | −0.006 | +0.007 | −0.006 |
| 0.90 | −0.840 | −0.487 | −0.262 | −0.076 |
| 0.98 | −2.180 | −1.253 | −0.678 | −0.217 |

```mermaid
xychart-beta
    title "p = 0.98 の歪度の絶対値: n が増えると釣り鐘に近づく"
    x-axis "n" ["10", "30", "100", "1000"]
    y-axis "|歪度|" 0 --> 2.5
    bar [2.180, 1.253, 0.678, 0.217]
```
**この図から読み取ること**：$p=0.5$ では $n=10$ でもほぼ左右対称だが、$p=0.98$ では $n=1000$ でもまだ歪みが残る。CLT の「十分大きい $n$」は $p$ しだい。

予測3（`pg plan` と同じ式を再実装、baseline 0.60、α=0.05、検出力0.8）：

| $\delta$ | 必要試行数/群 | $\delta^2 \times n$ |
|---:|---:|---:|
| 0.30 | 32 | 2.88 |
| 0.20 | 82 | 3.28 |
| 0.10 | **356** | 3.56 |
| 0.05 | 1,471 | 3.68 |
| 0.03 | 4,129 | 3.72 |

```mermaid
xychart-beta
    title "δ² × 必要件数 (一定なら 1/δ² 則)"
    x-axis "δ" ["0.30", "0.20", "0.10", "0.05", "0.03"]
    y-axis "δ² × n" 0 --> 4
    bar [2.88, 3.28, 3.56, 3.68, 3.72]
```
**この図から読み取ること**：$\delta$ を10分の1にすると件数は約130倍になり、$\delta^2 n$ はほぼ一定（3〜3.7）。$1/\delta^2$ 則は成り立つ。少しずつ増えるのは、$\delta$ が小さいほど比べる2つの $p$ が0.5に近づき $p(1-p)$ が大きくなるため。$\delta=0.10$ の356は、PG の `pg validate` の既定値（0.60 / 0.10）で出る値と一致する。

### (iii) Proving Ground のどこに埋め込まれているか
- 必要件数：[stats/power.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/power.py) の `required_trials_two_proportions`（`math.ceil(num**2 / delta**2)`）。CLI は [cli.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/cli.py) の `plan`、スイート検証時は [schema/loader.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/schema/loader.py) の `validate_suite`（`DEFAULT_PLAN_BASELINE=0.60`、`DEFAULT_PLAN_DELTA=0.10` で356を出し、`total_trials` が足りなければ警告）。
- SE ÷ $\sqrt{n}$ の形：[stats/compare.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/stats/compare.py) の `se = float(np.std(d, ddof=1)) / math.sqrt(n)`（$n$ はタスク数）。
- **40ドルの予算について（コードと仕様で確かめた事実）**
  - 40ドルは計算された値ではなく、人間が決めた上限。根拠は [SPEC.md](https://github.com/dayaa-arch/proving-ground/blob/main/SPEC.md) 12章の受け入れ基準「1スイート（15シナリオ×6ペルソナ×k=8＝720試行、平均6ターン）のLLMコストが 40 USD 以下」と、5.4 の例 `budget_usd: 40 # 超えたら停止`。
  - コードでは [schema/suite.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/schema/suite.py) の `budget_usd: float = Field(gt=0)`（必須・既定値なし）として YAML から読むだけで、[runner/runner.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/runner/runner.py) と [judge/run.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/judge/run.py) の `over_budget` が「累計費用が上限を超えたら新しい試行・採点を始めない」ブレーキとして使う。
  - `power.py` は費用を一切扱わず、`pg plan` と予算はコード上つながっていない。費用は [llm/pricing.py](https://github.com/dayaa-arch/proving-ground/blob/main/src/proving_ground/llm/pricing.py) の `price_usd`（トークン数 × 単価）で実行時に積算するだけ。
  - 両者がつながるのは人間の手順の中だけ：[docs/pilot.md](https://github.com/dayaa-arch/proving-ground/blob/main/docs/pilot.md) では「`pg plan` の356 ÷ 90タスク → k=4」を出し、実測単価 0.0056 USD/試行と掛けて40ドルと比べた。720試行の見積もりは約 4.1 USD で、40ドルに収まると判断している。
  - つまり：**$\sqrt{n}$ 則が決めているのは「何件必要か」であって、「40ドル」ではない。** 40ドルは「この金額を超えたら止める」という人間の安全柵で、$\sqrt{n}$ 則はその柵の中で「何件買えば足りるか」を教える。

```mermaid
flowchart LR
    S["√n 則 / 1/δ² 則 (power.py)"] --> N["必要件数 356 (pg plan)"]
    U["実測単価 0.0056 USD/試行 (pricing.py で積算)"] --> C["見積もり費用 = 件数 × 単価"]
    N --> C
    H["人間が決めた上限 40 USD (SPEC 12章 / budget_usd)"] --> J{"見積もり ≤ 40?"}
    C --> J
    H -.->|"実行中に超えたら止める"| R["runner / judge の over_budget"]
```
**この図から読み取ること**：40ドルは $\sqrt{n}$ 則の出力ではなく、外から与えられた上限。両者は人間の判断の場（ひし形）で初めて出会う。

---

## 検証ログ
- 予測1：4倍ごとの比 0.500 / 0.501 / 0.499。外れなし。
- 予測2：$p=0.98, n=10$ で歪度 −2.18。CLT の近似は端の $p$ と小さい $n$ で壊れる（→ 単元5 へ）。
- 予測3：$\delta^2 n$ は 2.9〜3.7 でほぼ一定。
- 発見1（ユーザーの主張の修正）：「pg plan と40ドルの予算は $\sqrt{n}$ 則で決まる」のうち、**pg plan は正しい、40ドルは正しくない**。40ドルは SPEC の受け入れ基準として人間が置いた上限。
- 発見2（PG の仕様とコードのズレ）：SPEC 7.4 の目安「30%→約10、10%→約100、3%→約1,000」は、実際の式（baseline 0.60）の 32 / 356 / 4,129 より 3〜4 倍少ない。「差が1/3になるごとに約10倍」という比は合っているが、絶対値は過小。PG は読み取り専用なので直していない（PG 開発側への申し送り候補）。
- 発見3：`pg plan` は試行を独立とみなした件数（`"unit": "trial"`）。これをタスク数で割って $k$ にする読み替えは SPEC 13章で未決 → 単元6で検証。

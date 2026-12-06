"""単元3 検証: pass@k と pass^k。

予測1: p=0.9, k=4 で pass@k = 1-(1-p)^k = 0.9999、pass^k = p^k = 0.6561。
予測2: 有限の n 回から pass^k を推定するとき、(c/n)^k は過小・過大に偏るが、
       C(c,k)/C(n,k)（τ-bench、PG の pass_hat_k）は不偏。
予測3: タスクごとに p が違うと、タスク平均の pass^k（mean p_t^k）は (mean p_t)^k と一致しない（Jensen）。
"""
import math
import numpy as np

rng = np.random.default_rng(20261206)
p, k = 0.9, 4
R = 1_000_000

print("== 予測1: p=0.9, k=4 ==")
X = rng.random((R, k)) < p
print(f"pass@k  公式 {1-(1-p)**k:.6f}  モンテカルロ {X.any(axis=1).mean():.6f}")
print(f"pass^k  公式 {p**k:.6f}  モンテカルロ {X.all(axis=1).mean():.6f}")
print("k を増やしたとき（p=0.9）:")
for kk in [1, 2, 4, 8, 16]:
    print(f"  k={kk:2d}  pass@k={1-(1-p)**kk:.6f}  pass^k={p**kk:.4f}")

print("\n== 予測2: n=8 回の試行から pass^4 を推定（真値 0.9^4=0.6561） ==")
n = 8
c = rng.binomial(n, p, size=R)
naive = (c / n) ** k
comb = np.array([math.comb(int(ci), k) / math.comb(n, k) for ci in range(n + 1)])[c]
print(f"(c/n)^k の平均        {naive.mean():.4f}  偏り {naive.mean()-p**k:+.4f}")
print(f"C(c,k)/C(n,k) の平均  {comb.mean():.4f}  偏り {comb.mean()-p**k:+.4f}")
print("手計算: n=8, c=7, k=4 → C(7,4)/C(8,4) =", math.comb(7, 4), "/", math.comb(8, 4), "=", round(math.comb(7, 4) / math.comb(8, 4), 4))

print("\n== 予測3: タスクごとに p が違う（平均 0.9） ==")
for a, b in [(90, 10), (9, 1), (1.8, 0.2)]:
    pt = rng.beta(a, b, size=R)
    print(f"Beta({a},{b}): mean p={pt.mean():.4f}  (mean p)^4={pt.mean()**4:.4f}  mean(p^4)={np.mean(pt**4):.4f}")

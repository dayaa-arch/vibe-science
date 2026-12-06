"""単元4 検証: 標準誤差と中心極限定理。

予測1: 標本成功率の標準偏差（SE）は sqrt(p(1-p)/n)。n を4倍にすると SE は半分。
予測2（CLT）: n が大きいと標本成功率の分布は正規分布に近づく。p が1に近く n が小さいと歪む。
予測3: pg plan の必要件数は 1/δ² に比例（SPEC 7.4 の目安 30%→約10、10%→約100、3%→約1,000）。
"""
import math
import numpy as np
from scipy.stats import norm

rng = np.random.default_rng(20261206)
R = 200_000

print("== 予測1: SE と n（p=0.7） ==")
p = 0.7
prev = None
for n in [25, 100, 400, 1600]:
    ph = rng.binomial(n, p, size=R) / n
    theo = math.sqrt(p * (1 - p) / n)
    ratio = "" if prev is None else f"  前の n との比 {ph.std()/prev:.3f}"
    print(f"n={n:5d}  理論SE {theo:.4f}  シミュSE {ph.std():.4f}  残差 {ph.std()-theo:+.5f}{ratio}")
    prev = ph.std()

print("\n== 予測2: CLT。標本成功率の歪度（正規なら 0）と ±1.96SE に入る割合（正規なら 0.95） ==")
for p in [0.5, 0.9, 0.98]:
    for n in [10, 30, 100, 1000]:
        ph = rng.binomial(n, p, size=R) / n
        se = math.sqrt(p * (1 - p) / n)
        skew = ((ph - ph.mean()) ** 3).mean() / ph.std() ** 3
        inside = (np.abs(ph - p) <= 1.959964 * se).mean()
        print(f"p={p:4.2f} n={n:5d}  歪度 {skew:+6.3f}  ±1.96SE内 {inside:.3f}")

print("\n== 予測3: pg plan の式（power.py と同じ式を再実装） ==")
def required(baseline, delta, alpha=0.05, power=0.8):
    p1 = baseline
    p2 = baseline + delta if baseline + delta < 1 else baseline - delta
    pb = (p1 + p2) / 2
    za, zb = norm.ppf(1 - alpha / 2), norm.ppf(power)
    num = za * math.sqrt(2 * pb * (1 - pb)) + zb * math.sqrt(p1 * (1 - p1) + p2 * (1 - p2))
    return math.ceil(num**2 / delta**2)
for d in [0.30, 0.20, 0.10, 0.05, 0.03]:
    print(f"baseline=0.60 delta={d:.2f}  必要試行数/群 {required(0.6, d):6d}  δ²×n={required(0.6,d)*d*d:.2f}")

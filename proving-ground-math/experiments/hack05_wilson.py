"""単元5 検証: Wald（正規近似）区間と Wilson 区間の被覆率。

被覆率 = 「真の p が95%区間に入る確率」。二項分布の確率で厳密に足し上げる（乱数を使わない）。
予測1: Wald は n が小さいとき、p が 0/1 に近いときに 95% を大きく下回る。
予測2: Wilson は同じ条件でも 95% 付近を保つ。
予測3: c=0（全部不合格）や c=n（全部合格）のとき Wald の幅は 0 になる。
"""
import math
import numpy as np
from scipy.stats import binom

z = 1.959963984540054

def wald(c, n):
    ph = c / n
    h = z * math.sqrt(ph * (1 - ph) / n)
    return ph - h, ph + h

def wilson(c, n):  # PG の intervals.wilson_interval と同じ式
    ph = c / n
    d = 1 + z * z / n
    ctr = (ph + z * z / (2 * n)) / d
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
    return ctr - h, ctr + h

def coverage(f, n, p):
    cs = np.arange(n + 1)
    pmf = binom.pmf(cs, n, p)
    inside = [lo <= p <= hi for lo, hi in (f(int(c), n) for c in cs)]
    return float(pmf[np.array(inside)].sum())

print("== 予測1・2: 厳密な被覆率（目標 0.950） ==")
print(f"{'p':>5} {'n':>4} {'Wald':>7} {'Wilson':>7}")
for p in [0.5, 0.9, 0.98]:
    for n in [10, 30, 100]:
        print(f"{p:5.2f} {n:4d} {coverage(wald,n,p):7.3f} {coverage(wilson,n,p):7.3f}")

print("\n== 予測3: 端の手計算（n=10） ==")
for c in [0, 1, 9, 10]:
    a, b = wald(c, 10); w1, w2 = wilson(c, 10)
    print(f"c={c:2d}/10  Wald [{a:+.3f}, {b:.3f}]  Wilson [{w1:.3f}, {w2:.3f}]")
print(f"p=0.98, n=10 で c=10 になる確率 = 0.98^10 = {0.98**10:.3f}")

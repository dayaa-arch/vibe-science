"""単元2 検証: ベルヌーイ分布と二項分布の抽象化を反証テストする。

予測1: 0/1 の1回の分散は p(1-p)（p=0.5 で最大 0.25）。
予測2: 独立な n 回の合計 S は平均 np、分散 np(1-p)。
予測3（壊れる条件）: 試行が独立でない（同じタスクの繰り返しで p がタスクごとに違う）と、
       合計の分散は np(1-p) より大きくなる（過分散）。
numpy のみ。seed 固定。
"""
import numpy as np

rng = np.random.default_rng(20261206)
R = 200_000

print("== 予測1: 1回の分散 = p(1-p) ==")
print(f"{'p':>5} {'理論 p(1-p)':>12} {'シミュ':>10} {'残差':>9}")
for p in [0.1, 0.3, 0.5, 0.7, 0.9]:
    x = rng.random(R) < p
    sim = x.var()
    print(f"{p:5.1f} {p*(1-p):12.4f} {sim:10.4f} {sim-p*(1-p):+9.4f}")

print("\n== 予測2: n=10 回の合計 S ~ Binomial(10, 0.7) ==")
n, p = 10, 0.7
S = rng.binomial(n, p, size=R)
print(f"平均  理論 {n*p:.3f}  シミュ {S.mean():.3f}")
print(f"分散  理論 {n*p*(1-p):.3f}  シミュ {S.var():.3f}")

print("\n== 予測3（壊れる条件）: 同じタスクを k=10 回。タスクごとに p が違う ==")
# 平均 0.7 のまま、タスクごとの p を Beta(a,b) からばらつかせる
for label, (a, b) in {"ばらつき無し(p=0.7固定)": (None, None),
                      "弱いばらつき Beta(7,3)": (7, 3),
                      "強いばらつき Beta(1.4,0.6)": (1.4, 0.6)}.items():
    if a is None:
        pt = np.full(R, 0.7)
    else:
        pt = rng.beta(a, b, size=R)
    S = rng.binomial(n, pt)
    print(f"{label:28s} 合計の分散 シミュ {S.var():6.3f}  vs 独立の公式 np(1-p) {n*0.7*0.3:.3f}  比 {S.var()/(n*0.21):.2f}")

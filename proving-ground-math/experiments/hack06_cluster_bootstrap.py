"""単元6 検証: 試行プールの区間 vs タスク（クラスタ）単位のブートストラップ。

設定: 30 タスク × k=8 試行。タスクごとの真の成功率 p_t ~ Beta(a,b)（平均 0.7）。
推定したいもの: タスクの母集団での平均成功率 0.7。
予測1: 試行 240 件を独立とみなす区間（Wald / 試行ブートストラップ）は狭すぎ、被覆率が 95% を下回る。
予測2: タスクを単位に復元抽出するブートストラップ（PG の bootstrap_interval, unit="task"）は 95% 付近。
予測3: ばらつきが無ければ（p_t が全部 0.7）両者はほぼ同じ。
予測5: タスク数を固定して k を増やしても区間はあまり狭まらない。同じ総試行数ならタスクを増やす方が狭い。
予測4（PG の単位の限界）: タスク = シナリオ×ペルソナ。同じシナリオのタスクどうしが似ていると、
       タスク単位でもまだ狭く、シナリオ単位のブートストラップが必要になる。
"""
import numpy as np

z = 1.959963984540054
B, REPS = 1000, 1000

def boot_ci(values, rng):
    n = values.shape[0]
    idx = rng.integers(0, n, size=(B, n))
    m = values[idx].mean(axis=1)
    return np.percentile(m, [2.5, 97.5])

def part1():
    T, k, mu = 30, 8, 0.7
    print("== 予測1〜3: 30タスク×k=8、真の平均 0.7 ==")
    print(f"{'タスク間のばらつき':24s} {'ICC':>5} {'試行Wald被覆':>11} {'試行boot被覆':>11} {'タスクboot被覆':>12} {'幅の比(タスク/試行)':>14}")
    for label, ab in [("無し (p=0.7固定)", None), ("弱い Beta(14,6)", (14, 6)),
                      ("中 Beta(3.5,1.5)", (3.5, 1.5)), ("強い Beta(0.7,0.3)", (0.7, 0.3))]:
        rng = np.random.default_rng(20261206)
        icc = 0.0 if ab is None else 1 / (ab[0] + ab[1] + 1)
        hit = np.zeros(3); wsum = np.zeros(3)
        for _ in range(REPS):
            pt = np.full(T, mu) if ab is None else rng.beta(*ab, size=T)
            y = (rng.random((T, k)) < pt[:, None]).astype(float)
            flat = y.ravel(); ph = flat.mean()
            h = z * np.sqrt(ph * (1 - ph) / flat.size)
            cis = [(ph - h, ph + h), tuple(boot_ci(flat, rng)), tuple(boot_ci(y.mean(axis=1), rng))]
            for j, (lo, hi) in enumerate(cis):
                hit[j] += lo <= mu <= hi; wsum[j] += hi - lo
        cov = hit / REPS
        print(f"{label:24s} {icc:5.2f} {cov[0]:11.3f} {cov[1]:11.3f} {cov[2]:12.3f} {wsum[2]/wsum[1]:14.2f}")
    print("設計効果の理論値 sqrt(1+(k-1)ICC):", ", ".join(f"ICC={i:.2f}→{np.sqrt(1+7*i):.2f}" for i in [0, 0.05, 0.167, 0.5]))

def part2():
    S, P, k = 15, 6, 8
    print("\n== 予測4: 15シナリオ×6ペルソナ×k=8。シナリオごとの難しさ（ロジット上の効果）だけを変える ==")
    print(f"{'シナリオ効果の標準偏差':22s} {'タスクboot被覆':>12} {'シナリオboot被覆':>14} {'幅の比(シナリオ/タスク)':>16}")
    for sd in [0.0, 0.5, 1.0, 1.5]:
        rng = np.random.default_rng(20261206)
        persona = np.linspace(-0.5, 0.5, P)  # ペルソナの違い（固定）
        # 真値 = シナリオ母集団での平均成功率（数値積分の代わりに大量サンプルで求める）
        a_big = rng.normal(0, sd, size=(400_000, 1))
        truth = (1 / (1 + np.exp(-(1.0 + a_big + persona)))).mean()
        hit = np.zeros(2); wsum = np.zeros(2)
        for _ in range(REPS):
            a = rng.normal(0, sd, size=(S, 1))
            p = 1 / (1 + np.exp(-(1.0 + a + persona)))          # S×P のタスク成功率
            y = rng.binomial(k, p) / k                          # タスクごとの pass@1
            lo1, hi1 = boot_ci(y.ravel(), rng)                  # タスク単位
            lo2, hi2 = boot_ci(y.mean(axis=1), rng)             # シナリオ単位（各シナリオのタスク数は同じ）
            hit += [lo1 <= truth <= hi1, lo2 <= truth <= hi2]; wsum += [hi1 - lo1, hi2 - lo2]
        cov = hit / REPS
        print(f"{sd:22.1f} {cov[0]:12.3f} {cov[1]:14.3f} {wsum[1]/wsum[0]:16.2f}")

def part3():
    print("\n== 予測5: k を増やすか、タスクを増やすか（タスク間のばらつき 中 Beta(3.5,1.5)、タスク単位ブートストラップの平均幅） ==")
    print(f"{'タスク数T':>8} {'k':>3} {'総試行':>6} {'平均幅':>8} {'被覆':>6}")
    for T, k in [(30, 2), (30, 8), (30, 32), (60, 4), (120, 2)]:
        rng = np.random.default_rng(20261206)
        w = 0.0; hit = 0
        for _ in range(REPS):
            pt = rng.beta(3.5, 1.5, size=T)
            y = rng.binomial(k, pt) / k
            lo, hi = boot_ci(y, rng)
            w += hi - lo; hit += lo <= 0.7 <= hi
        print(f"{T:8d} {k:3d} {T*k:6d} {w/REPS:8.3f} {hit/REPS:6.3f}")

part1()
part2()
part3()

"""Steady eight-sector check. Run: python steady_ring.py NEW_OUTPUT_DIRECTORY"""
from fractions import Fraction as F
from pathlib import Path
import csv
import sys

# Unit reference sink conductance, neighbour conductance and driving temperature.
N = 8
eta = F(94, 100)
half = F(1, 2)


def direct(loss):
    """Eliminate eight absolute driving temperatures and the total source.
    The ninth equation enforces the reference mean. No response weights enter.
    """
    rows = []
    for j in range(N):
        row = [F(0)] * (N + 2)
        row[j] = 3 - loss[j]
        row[(j-1) % N] = row[(j+1) % N] = F(-1)
        row[N] = -F(1, N)
        rows.append(row)
    rows.append([F(1)] * N + [F(0), F(N)])
    for j in range(N + 1):
        pivot = rows[j][j]
        rows[j] = [v / pivot for v in rows[j]]
        for k, row in enumerate(rows):
            if k != j:
                rows[k] = [v - row[j] * c for v, c in zip(row, rows[j])]
    return [row[-1] - 1 for row in rows[:N]], rows[N][-1] - N


def check(y, dq, loss):
    t = [1 + v for v in y]
    sinks = [(1 - h) * v for h, v in zip(loss, t)]
    local = [sinks[j] + (t[j]-t[j-1]) + (t[j]-t[(j+1) % N])
             - (1+dq/N) for j in range(N)]
    return max(map(abs, local)), sum(y)/N, sum(sinks) - (N+dq)


def estimate(z, dq1, k, reduction):
    # Evaluate the two simultaneous weights explicitly by Cramer's rule.
    # X=1, d1=1, d2=reduction/(1/2). Positive indices go clockwise.
    s, up, um = z[0], z[-k], z[k]
    d = reduction / half
    a, b, c, e = F(1), -up, -d * um, 1 + (1-d)*s
    det = a*e - b*c
    w1, w2 = (e-b*d)/det, (a*d-c)/det
    y = [w1*z[j] + w2*z[j-k] for j in range(N)]
    return y, (w1+w2) * (dq1/eta), w1, w2, det


def save(name, rows):
    with (out/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


out = Path(sys.argv[1])
out.mkdir()
loss1 = [half] + [F(0)] * (N-1)
z, dq1 = direct(loss1)
assert check(z, dq1, loss1) == (0, 0, 0)
profiles, results = [], []
for k in (1, 4):
    for reduction in (half, F(1, 4)):
        pred, power, w1, w2, det = estimate(z, dq1, k, reduction)
        loss = loss1.copy()
        loss[k] = reduction
        y, dq = direct(loss)
        l0, m0, g0 = check(y, dq, loss)
        l1, m1, g1 = check(pred, eta*power, loss)
        error = max(abs(v-u) for v, u in zip(pred, y))
        dp = power - dq/eta
        assert not any((l0, m0, g0, l1, m1, g1, error, dp))
        results.append(dict(angle_deg=k*45, loss_0=half, loss_k=reduction,
            w1=w1, w2=w2, determinant=det, single_dQ=dq1, single_dP=dq1/eta,
            direct_dQ=dq, estimated_dQ=eta*power, direct_dP=dq/eta, estimated_dP=power,
            range_direct=max(y)-min(y), range_estimated=max(pred)-min(pred),
            max_abs_error=error, power_error=dp, direct_local_max=l0,
            direct_mean=m0, direct_balance=g0, estimated_local_max=l1,
            estimated_mean=m1, estimated_balance=g1))
        for j in range(N):
            profiles.append(dict(angle_deg=k*45, loss_k=reduction, sector=j,
                single=z[j], rotated=z[j-k], direct=y[j], estimate=pred[j]))
save('steady_cases.csv', results)
save('steady_profiles.csv', profiles)
print('Four exact comparisons, 32 sector values. All errors and residuals are zero.')

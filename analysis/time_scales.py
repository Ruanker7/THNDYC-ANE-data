"""Check Figs. 2 & 7 and the lumped heat-capacity model using data from the supplement."""
import csv, gzip, json, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

data=Path(sys.argv[1])
report={}
def table(name):
    with (data / (name + '.csv')).open() as f:
        return list(csv.DictReader(f))


def values(row, *cols):
    return [float(row[col]) for col in cols]


base = table('stage_benchmark')[0]
pre, pre_eps, lo, hi = [x * 1000 for x in values(
    base, 'fission_power_mean_kW', 'power_mean_plot_uncertainty_kW',
    'fission_power_sample_min_kW', 'fission_power_sample_max_kW')]
report['baseline_W'] = dict(mean=pre, point_mean_allowance=pre_eps, minimum=lo, maximum=hi)
plot = table('benchmark_timeseries')
events = {}
# Intersect with legible nominal power times, as for the window means. Do not shift either series.
for hour in (12, 13):
    points = [r for r in plot if hour <= float(r['nominal_time_h']) < hour + 0.5 and r['fission_power_kW']]
    t, p, err, t_err = np.array([values(
        r, 'nominal_time_h', 'fission_power_kW', 'fission_power_plot_uncertainty_kW',
        'time_uncertainty_h') for r in points]).T
    t = np.rint(3600 * (t - hour)).astype(int)
    p, err = 1000*p, 1000*err
    i = p.argmin()
    # A candidate reading can be the lowest if its lower end does not exceed
    # the smallest upper end. This is a screen, not a statistical interval.
    candidates = t[p-err <= min(p+err)]
    e = events[hour] = dict(
        samples=len(t), plot_min_s=int(t[i]), plot_min_W=p[i],
        point_allowance_W=err[i], x_axis_allowance_s=t_err[i]*3600,
        possible_sample_times_s=candidates.tolist(), plot_delta_pre12_W=p[i]-pre,
        plot_change_allowance_W=err[i]+pre_eps, plot_delta_event_W=p[i]-p[0],
        plot_min_interval_W=[min(p-err), min(p+err)])
    for model in (0, 1):
        with gzip.open(data / ('hsq%d.csv.gz' % model), 'rt') as stream:
            series = np.loadtxt(stream, delimiter=',', skiprows=1, usecols=(0, 1))
        time = series[:, 0] - (hour-12)*3600
        segment = (time >= 0) & (time < 1800)
        tt, pp = time[segment], series[segment, 1]
        idx = np.searchsorted(tt, t)
        assert np.array_equal(tt[idx], t)
        j, k = pp.argmin(), pp[idx].argmin()
        e['B'+str(model)] = dict(
            native_min_s=tt[j], native_min_W=pp[j], native_delta_event_W=pp[j]-pp[0],
            common_min_s=int(t[k]), common_min_W=pp[idx[k]], at_plot_min_W=pp[idx[i]],
            common_delta_pre12_W=pp[idx[k]]-series[0, 1],
            common_delta_event_W=pp[idx[k]]-pp[0], delta_at_plot_min_pre12_W=pp[idx[i]]-series[0, 1])
report['events'] = events

w = [r for r in table('windows') if r['model']=='B1']
first_plot, first_calc = values(w[1], 'dP_plot_W','dP_calc_W')
report['windows'] = dict(pre_model_minus_plot_W=2750-pre,
    first_mean_model_minus_plot_W=(2750+first_calc)-(pre+first_plot),
    first_change_model_minus_plot_W=first_calc-first_plot,
    second_minus_first_K={key:float(w[2][key])-float(w[1][key]) for key in ('dG_plot_K','G_calc_K')},
    readable_power_counts=[int(r['Np']) for r in w])
g = [float(r['base_difference_K']) for r in table('sensors1/groups') if r['stage']=='1']
report['initial_differences_K'] = dict(
    mid=float(table('sensors1/sensor_changes')[0]['mid_K']),
    at_TC_positions=[min(g),max(g)], plot=float(base['blue_minus_green_mean_C']))

if '--samples-only' in sys.argv:
    print(json.dumps(report, indent=2, allow_nan=False))
    sys.exit(0)

# Independent audit of the lumped heat-capacity model with unchanged coefficients. Extra capacities
# are hypothetical single-node comparisons, not estimates of apparatus properties.
reduced = table('reduced')
transfer = json.loads((data / 'transfer_check.json').read_text())
generation = transfer['generation']
loss, conductance = values(reduced[0], 'lost_W', 'G_W_K')
beta = .0069
fractions = np.array([26,146,129,281,90,19],dtype=float)
fractions *= beta/fractions.sum()
decay = np.array([.01273,.03175,.116,.3118,1.399,3.876])
power0 = 2750.


def minimum(capacity):
    def derivative(t, state):
        power, precursors, theta = state[0], state[1:7], state[7]
        dp = (-1.38e-5*theta-beta)*power/generation + decay@precursors
        dc = fractions*power/generation - decay*precursors
        dt = (.94*(power-power0)+loss-conductance*theta)/capacity
        return np.r_[dp,dc,dt]

    initial = np.r_[power0, fractions*power0/(decay*generation), 0.]
    solution = solve_ivp(derivative, (0., 1800.), initial, method='Radau',
                         rtol=1e-10, atol=1e-11, dense_output=True)
    assert solution.success
    p = solution.sol(np.arange(1801))[0]
    first = np.flatnonzero((p[1:-1]<p[:-2]) & (p[1:-1]<=p[2:]))[0]+1
    res = minimize_scalar(lambda t:solution.sol(t)[0], bounds=(first-1,first+1), method='bounded')
    return dict(capacity_J_K=capacity, t_s=res.x, minimum_W=res.fun)


fuel, both = [float(r['C_J_K']) for r in reduced]
checks = [minimum(c) for c in (fuel, both, 15000., 19300.)]
for check, target in zip(checks[:2],reduced):
    assert abs(check['t_s']-float(target['first_min_s']))<.001
    assert abs(check['minimum_W']-float(target['min_W']))<.001
report['lumped'] = checks
print(json.dumps(report, indent=2, allow_nan=False))

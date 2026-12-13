"""Reproduce the two B1 error counts and the selected history checks.
Run python sample_checks.py data NEW_OUTPUT_DIRECTORY from S1.
"""
import csv
import gzip
import json
from pathlib import Path
from statistics import mean
import sys

data, out = map(Path, sys.argv[1:])
out.mkdir()


def read(name):
    with (data/name).open() as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with (out/name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


# Positive gain means a smaller absolute error at the SAME spacing and time.
groups = []
low = read('comparison.csv')
for k, source, table in [(20, 'hs1', low), (40.09, 'k40_hs1', read('k40/comparison.csv'))]:
    for case in ('full', 'half', 'mixed'):
        rows = [r for r in table if r['source']==source and r['dataset']==case]
        assert len(rows)==len(set((r['separation_deg'],r['t_s']) for r in rows))==48
        result = dict(k_W_mK=k, dataset=case, n=len(rows))
        for obs, field in [('R','error_K'), ('M','peak_error_K')]:
            base = [abs(float(r['simple_'+field])) for r in rows]
            est = [abs(float(r['corrected_'+field])) for r in rows]
            gain = [a-b for a,b in zip(base,est)]
            i = gain.index(max(gain))
            metrics = dict(improved=sum(x>0 for x in gain), tied=gain.count(0),
                           worsened=sum(x<0 for x in gain),
                           MAE_reduction_K=mean(gain), worst_error_reduction_K=max(base)-max(est),
                           largest_paired_gain_K=gain[i], gain_deg=rows[i]['separation_deg'],
                           gain_s=rows[i]['t_s'])
            result.update({obs+'_'+key:v for key,v in metrics.items()})
        groups.append(result)
save('counts.csv',groups)

# Histories run from 0 to 1800 s. The next operation is excluded from sampling.
def history(label):
    rows = read('k40/history/'+label+'.csv')
    assert [float(r['t_s']) for r in rows] == [i/2 for i in range(3601)]
    return {float(r['t_s']):{k:float(v) for k,v in r.items()} for r in rows}


control, single, adj, opp = [history(n) for n in ('hd1','hs1','adj1','opp1')]
times = [round(3600*(float(r['nominal_time_h'])-12)) for r in read('benchmark_timeseries.csv')
         if 12<=float(r['nominal_time_h'])<12.5 and r['fission_power_kW']]
assert times == list(range(0,1800,90))
ts = [t for t in times if 900<=t<=1620]
sites = {int(r['t_s']):r for r in read('k40/history/sensor_changes.csv') if r['use']=='1'}
assert ts == sorted(set(sites)-{0})
changes = []
for row in read('k40/groups.csv'):
    def contrast(t):
        return (mean(float(sites[t][c]) for c in row['blue'].split())
                - mean(float(sites[t][c]) for c in row['green'].split()))
    v = mean(map(contrast,ts))
    assert abs(v-float(row['change_K'])) < 1e-8
    assert abs(contrast(0)-float(row['base_K'])) < 1e-8
    changes.append(v)
assert len(changes)==40
k40 = dict(control_power_drift_W=max(abs(x['P_W']-control[0]['P_W']) for x in control.values()),
           max_dP_W=max(abs(adj[t]['P_W']-opp[t]['P_W']) for t in adj),
           max_dmean_K=max(abs(adj[t]['dmean_K']-opp[t]['dmean_K']) for t in adj),
           end_R_gap_K=adj[1800]['ring_change_span_K']-opp[1800]['ring_change_span_K'],
           mid_first_K=mean(single[t]['contrast_K'] for t in ts),
           mean_first_power_change_W=mean(single[t]['P_W']-single[0]['P_W'] for t in ts),
           matched_first_min_s=min(times,key=lambda t:single[t]['P_W']),
           group_first_K=[min(changes),max(changes)])
summary = json.loads((data/'k40/history/summary.json').read_text())
for field,value in k40.items():
    if field=='group_first_K':
        assert max(abs(x-y) for x,y in zip(value,summary[field])) < 1e-8
    else:
        assert abs(value-summary[field]) < 1e-11, (field,value,summary[field])
k40['sensor_assignments'] = len(changes)
k40['window_s'] = ts
(out/'history.json').write_text(json.dumps(k40,indent=2)+'\n')

# Substitution into a steady identity at finite time is a diagnostic only.
def sample(label):
    with gzip.open(data/(label+'.csv.gz'),'rt') as f:
        return {float(x['t_s']):x for x in csv.DictReader(f) if float(x['t_s']) in (0,1200,1800)}


one = sample('hs1')
diags = []
for label,case,angle in [('adj1_pair','full',45),('opp1_pair','full',180),('mix21','mixed',90)]:
    pair = sample(label)
    for t in (1200,1800):
        row = next(x for x in low if x['source']=='hs1' and x['dataset']==case and
                   int(x['separation_deg'])==angle and float(x['t_s'])==t)
        w = float(row['weight_1'])+float(row['weight_2'])
        dp = float(pair[t]['P_W'])-float(pair[0]['P_W'])
        form = w*(float(one[t]['P_W'])-float(one[0]['P_W']))
        v = float(pair[t]['dmean_K'])
        diags.append(dict(case=label,angle_deg=angle,t_s=t,w_sum=w,
            direct_dP_W=dp,weighted_dP_W=form,difference_W=form-dp,
            pair_volume_mean_K=v,volume_residual_K=w*float(one[t]['dmean_K'])-v,
            ring_mean_error_K=row['corrected_mean_bias_K']))
save('finite_time.csv',diags)
print('Six error groups, four histories, 40 sensor assignments and six finite-time checks.')

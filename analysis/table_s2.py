"""Join the final range estimates to the direct transients and resource records."""
from pathlib import Path
import csv
import sys

data=Path(sys.argv[1])
def read(folder,name):
    with (folder/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

rows=[]
runs={r['label']:r for r in read(data,'case_matrix')}
for d,k in ((data,20.),(data/'k40',40.09)):
    scores=read(d,'comparison')
    compare={(r['dataset'],r['source'],r['separation_deg']):r for r in scores if r['t_s']=='1800'}
    if k==20.:
        physical={r['label']:r for name in ['additional','mixed','spacing'] for r in read(d,name)}
    else:
        physical={r['label']:r for r in read(d,'cases')}
        cost={r['label']:r for r in read(d,'cost')}
    pairs={r['label']:r for r in read(d,'paired_ring') if r['t_s']=='1800'}
    for label,r in pairs.items():
        p=physical[label]
        e=compare.pop((r['dataset'],r['source'],r['separation']))
        out=dict(label=label,model='B'+label[-1],grid='refined' if r['dataset']=='refined' else 'base',
                 k_fuel_W_mK=k,exchange_s=runs[label]['step'] if k==20 else '0.5',
                 separation_deg=r['separation'],reduction_first=r['a'],reduction_second=r['b'])
        if k==20.:
            rho,peak={'half':('rho_min_pcm','mean_max_K'),'mixed':('min_rho_pcm','max_mean_K')}.get(r['dataset'],('min_pcm','max_mean_K'))
            out.update(P_min_W=p['min_W'],t_min_s=p['tmin_s'],rho_min_pcm=p[rho],mean_rise_peak_K=p[peak])
            c=runs[label]
            times={key:c[source] for key,source in zip(['elapsed_s','user_s','system_s','peak_RSS_KiB'],['wall_s','user_s','system_s','rss_KiB'])}
        else:
            out.update({key:p[key] for key in ('P_min_W','t_min_s','rho_min_pcm','mean_rise_peak_K')})
            times={key:v for key,v in cost[label].items() if key!='label'}
        out.update(R_1800_K=e['actual_range_K'],rotated_R_K=e['simple_range_K'],amplitude_R_K=e['amplitude_range_K'],
                   corrected_R_K=e['corrected_range_K'],signed_error_K=e['corrected_error_K'],**times)
        for key in ('actual_peak_K','simple_peak_K','amplitude_peak_K','corrected_peak_K',
                    'corrected_peak_error_K','corrected_mean_bias_K','corrected_max_abs_K'):
            out[key.replace('_K','_1800_K')]=e[key]
        samples=[x for x in scores if (x['dataset'],x['source'],x['separation_deg'])==
                 (r['dataset'],r['source'],r['separation'])]
        assert len(samples)==len({x['t_s'] for x in samples})==12
        for metric,col in [('R','error_K'),('M','peak_error_K')]:
            gains=[abs(float(x['simple_'+col]))-abs(float(x['corrected_'+col])) for x in samples]
            out[metric+'_improved']=sum(x>0 for x in gains)
            out[metric+'_tied']=gains.count(0)
            out[metric+'_worsened']=sum(x<0 for x in gains)
        rows.append(out)
    assert not compare
assert len(rows)==40
with Path(sys.argv[2]).open('x',newline='') as f:
    table=csv.DictWriter(f,list(rows[0]))
    table.writeheader()
    table.writerows(rows)

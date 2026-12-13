"""Summarise matched B1 pairs, the geometric ordering and archived resource use.
python matched.py data new_folder
"""
from pathlib import Path
import csv,sys
import numpy as np

base,out=map(Path,sys.argv[1:])
out.mkdir()
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
def save(name,records):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)
def col(table,name):return np.array([float(r[name]) for r in table])
def resource(k,tag,items):
    return dict(k_W_mK=k,task=tag,n=len(items),elapsed_s=round(col(items,'elapsed_s').sum(),3),
                user_s=round(col(items,'user_s').sum(),3),system_s=round(col(items,'system_s').sum(),3),
                peak_RSS_KiB=int(col(items,'peak_RSS_KiB').max()))
energy=rows(base/'energy_terms.csv')
assert len(energy)==288
for r in energy:
    net,hot,cold,fuel,wall=[float(r[k+'_J']) for k in ['net','hot','cold','fuel','wall']]
    for tag,value in [('fuel',net-hot-fuel),('wall',hot-cold-wall),('total',net-cold-fuel-wall)]:
        assert abs(value-float(r[tag+'_residual_J']))<1.e-7
units=('simple','amplitude','corrected')
summary=[];costs=[];ranks=[]
for path,k,source in [(base,20.,'hs1'),(base/'k40',40.09,'k40_hs1')]:
    table=[r for r in rows(path/'comparison.csv') if r['source']==source]
    pts={(r['dataset'],r['separation_deg'],r['t_s']):r for r in table}
    assert len(pts)==len(table)==144
    terms=[r for r in energy if float(r['k_W_mK'])==k]
    assert len(terms)==144
    for r in terms:
        q=pts[r['dataset'],r['separation_deg'],r['t_s']]
        assert abs(float(q['actual_range_K'])-float(r['R_K']))<1e-9
    for tag in ('full','half','mixed','all'):
        sel=[r for r in table if tag=='all' or r['dataset']==tag]
        rot=abs(col(sel,'simple_error_K'))
        for method in units:
            err=abs(col(sel,method+'_error_K'))
            peaks=abs(col(sel,method+'_peak_error_K'))
            bias=col(sel,method+'_mean_bias_K')
            nodal=col(sel,method+'_max_abs_K')
            assert np.all(peaks<=nodal+1.e-10)
            worse=err>rot
            delta=err-rot
            item=dict(k_W_mK=k,dataset=tag,method=method,n=len(sel),
                      range_mae_K=err.mean(),range_max_K=err.max(),peak_mae_K=peaks.mean(),peak_max_K=peaks.max(),
                      bias_abs_max_K=max(abs(bias)),nodal_max_K=nodal.max(),
                      better_than_sum=sum(err<rot),equal_to_sum=sum(err==rot),worse_than_sum=sum(worse),
                      worse_by_180s=sum(worse & (col(sel,'t_s')<=180)),max_increase_K=max(0.,max(delta)),
                      max_u_over_X=max(max(abs(float(r[j])) for j in ['influence_at_first_K','influence_at_second_K'])/float(r['reference_drive_K']) for r in sel),
                      max_condition=max(col(sel,'condition_number')))
            for key,seq in [('range',err),('peak',peaks),('bias',abs(bias)),('nodal',nodal),('increase',delta)]:
                r=sel[seq.argmax()]
                item[key+'_max_at_s']=r['t_s'] if key!='increase' or max(delta)>0 else ''
                item[key+'_max_deg']=r['separation_deg'] if key!='increase' or max(delta)>0 else ''
            summary.append(item)
    rank=rows(path/'ranking.csv')
    orders=[[int(a) for a in r['actual_order_deg'].split()] for r in rank]
    ranks.append(dict(k_W_mK=k,groups=len(rank),always_45=sum(a[0]==45 for a in orders),
                      increasing_spacing=sum(a==sorted(a) for a in orders),
                      **{u+'_complete':int(sum(col(rank,u+'_order_correct'))) for u in units}))
    if k==20.:
        def convert(r):
            return dict(elapsed_s=r['wall_s'],user_s=r['user_s'],system_s=r['system_s'],peak_RSS_KiB=r['rss_KiB'])
        cost={r['label']:convert(r) for r in rows(base/'case_matrix.csv')}
        initial=convert(next(r for r in rows(base/'auxiliary.csv') if r['operation']=='common_fuel'))
        control=cost['hd1']
    else:
        cost={r['label']:r for r in rows(path/'cost.csv')}
        initial=cost['k40_common']
        control=cost['k40_hd1']
    labels=sorted(set(r['label'] for r in terms))
    assert len(labels)==12
    pairs=[cost[i] for i in labels]
    for tag,items in [('common',[initial]),('control',[control]),('P3',[cost[source]]),
                      ('pairs',pairs),('all',[initial,control,cost[source]]+pairs)]:
        costs.append(resource(k,tag,items))
    if k==40.09:
        costs.append(resource(k,'new_pairs',[cost[i] for i in labels if i not in ('k40_adj1','k40_opp1')]))
save('matched',summary)
save('costs',costs)
save('order',ranks)
print('Matched pairs, saved energy terms, ordering and costs verified.')

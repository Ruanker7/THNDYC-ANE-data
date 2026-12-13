"""Predict ranges and maximum sampled rises from features.csv and single_ring.csv.
Usage: python estimate.py INPUT NEW_OUTPUT [--predict-only]
If paired_ring.csv is present, score the saved predictions unless --predict-only is set.
"""
import argparse
from pathlib import Path
from collections import defaultdict
import csv,time
import numpy as np
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('data',type=Path)
parser.add_argument('out',type=Path)
parser.add_argument('--predict-only',action='store_true',help='Skip all reads of paired fields.')
args=parser.parse_args()
p,out=args.data,args.out
out.mkdir()
def load(n):
    with (p/(n+'.csv')).open() as f:return list(csv.DictReader(f))
def save(name,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def score(r):return float(np.ptp(r))
def w(x,s,a,b):
    H0,H1,Hm=(float(x[c]) for c in ['H0','H1','Hhalf'])
    if not (0 < H1 < Hm < H0):
        raise ValueError("The supplied full and half reductions require 0 < H1 < Hhalf < H0.")
    fractions={1.:1., .5:(H0-Hm)/(H0-H1)}
    ref=float(x['Q0_3_W'])/H0
    def rise(i):
        return float(x['Q_%d_W'%i])/(H1 if i==3 else H0)-float(x['Q0_%d_W'%i])/H0
    self=rise(3)
    left=rise((2-s)%8+1)
    right=rise(3+s)
    d=np.array([fractions[a],fractions[b]])
    mat=(ref+self)*np.eye(2)-d[:,None]*np.array([[self,left],[right,self]])
    weights=np.linalg.solve(mat,d*ref)
    amplitude=d*ref/(ref+(1.-d)*self)
    return weights,amplitude,ref,self,left,right,np.linalg.cond(mat)
clock=time.perf_counter()
rings=defaultdict(list)
for r in load('single_ring'):
    rings[r['source'],r['t_s']].append(float(r['delta_K']))
pred={}
predictions=[]
for x in load('features'):
    key=x['source'],x['t_s']
    v=np.array(rings[key])
    assert v.size==56
    cases=[('full',1.,1.),('half',.5,.5),('mixed',1.,.5)] if x['domain'] in ('fuel','k40') else [('refined',1.,1.)]
    for code,a,b in cases:
        for n in ([1,4] if code=='refined' else [1,2,3,4]):
            (x1,x2),(s1,s2),z,c,l,r,cond=w(x,n,a,b)
            u=np.roll(v,-7*n)
            simple,amplitude,corrected=a*v+b*u,s1*v+s2*u,x1*v+x2*u
            pred[key+(code,45*n)]=(simple,amplitude,corrected,x1,x2,z,c,l,r,cond)
            predictions.append(dict(dataset=code,source=key[0],t_s=key[1],separation_deg=45*n,
                reduction_first=a,reduction_second=b,amplitude_weight_1=s1,amplitude_weight_2=s2,
                weight_1=x1,weight_2=x2,simple_range_K=score(simple),
                amplitude_range_K=score(amplitude),corrected_range_K=score(corrected),
                simple_peak_K=max(simple),amplitude_peak_K=max(amplitude),corrected_peak_K=max(corrected)))
save('predictions',predictions)
print('Saved',len(predictions),'predictions from single-disturbance inputs.',flush=True)
if args.predict_only or not (p/'paired_ring.csv').is_file():
    raise SystemExit(0)

# No paired solution is read until all predictions have been written.
meas=defaultdict(list)
for r in load('paired_ring'):
    meas[r['source'],r['t_s'],r['dataset'],int(r['separation'])].append(float(r['delta_K']))
assert set(pred)==set(meas)
output=[]
for key,(simple,amplitude,corrected,a,b,t,c,l,r,cond) in pred.items():
    y=np.array(meas[key]);base,sec,tag,sep=key
    assert y.size==56
    def centred_err(arr):
        return max(abs((arr-arr.mean())-(y-y.mean())))
    sample=dict(dataset=tag,source=base,t_s=sec,separation_deg=sep,reference_drive_K=t,self_K=c,
           influence_at_first_K=l,influence_at_second_K=r,weight_1=a,weight_2=b,condition_number=cond,
           actual_range_K=score(y),simple_range_K=score(simple),amplitude_range_K=score(amplitude),corrected_range_K=score(corrected),
           simple_error_K=score(simple)-score(y),amplitude_error_K=score(amplitude)-score(y),corrected_error_K=score(corrected)-score(y),
           simple_shape_error_K=centred_err(simple),amplitude_shape_error_K=centred_err(amplitude),corrected_shape_error_K=centred_err(corrected),
           actual_peak_K=max(y))
    for name,arr in [('simple',simple),('amplitude',amplitude),('corrected',corrected)]:
        sample[name+'_peak_K']=max(arr)
        sample[name+'_peak_error_K']=max(arr)-max(y)
        sample[name+'_mean_bias_K']=(arr-y).mean()
        sample[name+'_max_abs_K']=max(abs(arr-y))
    output.append(sample)
save('comparison',output)
summary=[]
for tag in ('full','half','mixed','refined'):
    for m in ('B0','B1','both'):
        q=[r for r in output if r['dataset']==tag and (m=='both' or r['source'][-1]==m[-1])]
        if not q:continue
        d=dict(dataset=tag,model=m,n=len(q))
        for t in ['simple','amplitude','corrected']:
            a=np.array([abs(r[t+'_error_K']) for r in q])
            i=a.argmax()
            d[t+'_mean_abs_K']=a.mean()
            d[t+'_max_abs_K']=a[i]
            d[t+'_max_at_s']=q[i]['t_s']
            d[t+'_max_angle']=q[i]['separation_deg']
            d[t+'_shape_max_K']=max(r[t+'_shape_error_K'] for r in q)
            peaks=np.array([abs(r[t+'_peak_error_K']) for r in q])
            d[t+'_peak_mae_K']=peaks.mean()
            d[t+'_peak_max_error_K']=peaks.max()
            d[t+'_peak_max_at_s']=q[peaks.argmax()]['t_s']
            d[t+'_peak_max_angle']=q[peaks.argmax()]['separation_deg']
            d[t+'_max_mean_bias_K']=max(abs(r[t+'_mean_bias_K']) for r in q)
            d[t+'_max_nodal_error_K']=max(r[t+'_max_abs_K'] for r in q)
        d['max_mean_bias_K']=max(abs(r['corrected_mean_bias_K']) for r in q)
        d['max_cond']=max(r['condition_number'] for r in q)
        d['improved']=sum(abs(r['corrected_error_K'])<abs(r['simple_error_K']) for r in q)
        d['tied']=sum(abs(r['corrected_error_K'])==abs(r['simple_error_K']) for r in q)
        d['worse']=len(q)-d['improved']-d['tied']
        summary.append(d)
        if m=='both':print(tag,len(q),*(round(d[k],6) for k in ('simple_max_abs_K','corrected_max_abs_K','simple_mean_abs_K','corrected_mean_abs_K','max_mean_bias_K','max_cond','improved')))
save('performance',summary)

groups=defaultdict(list)
for row in output:
    groups[row['dataset'],row['source'],row['t_s']].append(row)
ranking=[]
for (dataset,source,t_s),batch in groups.items():
    def order(k):
        return [row['separation_deg'] for row in sorted(batch,key=lambda row:row[k+'_range_K'],reverse=True)]
    true=order('actual')
    h=dict(dataset=dataset,source=source,t_s=t_s,actual_order_deg=' '.join(map(str,true)))
    for key in ('simple','amplitude','corrected'):
        test=order(key)
        h[key+'_winner_correct']=int(test[0]==true[0])
        h[key+'_order_correct']=int(test==true)
    ranking.append(h)
save('ranking',ranking)
print('Elapsed including scoring and CSV output',time.perf_counter()-clock)

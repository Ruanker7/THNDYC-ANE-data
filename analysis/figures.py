"""Draw the article figures from the numerical supplement. Usage: python figures.py DATA_DIR PLOT_DIR"""
from pathlib import Path
import sys,csv,json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
mpl.rcParams.update({'font.size':9.5,'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
    'axes.linewidth':.72,'axes.spines.top':False,'axes.spines.right':False,'axes.axisbelow':True,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.labelsize':8.5,'ytick.labelsize':8.5,
    'legend.fontsize':8.3,'legend.frameon':False,'lines.linewidth':1.65,'pdf.fonttype':42,'ps.fonttype':42,
    'axes.edgecolor':'#364453','text.color':'#16283b','xtick.color':'#273c4c','ytick.color':'#273c4c'})
d=Path(sys.argv[1]);p=Path(sys.argv[2]);p.mkdir()
blue='#174d81';rust='#bd4b22';green='#007961';gray='#536577';plum='#7f4889'
def done(f,name):
    f.savefig(p/(name+'.pdf'),bbox_inches='tight',pad_inches=.035,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
def data(n):return np.genfromtxt(d/(n+'.csv.gz'),delimiter=',',names=True)
def rows(n):
    with (d/(n+'.csv')).open() as f:return list(csv.DictReader(f))
def xy(a,title,x,y):
    a.set_title(title,loc='left',fontsize=9.8,fontweight=600,pad=6)
    a.set_xlabel(x);a.set_ylabel(y)
    a.grid(axis='y',color='#dce2e8',lw=.6)
def line(ax,d,col,c,label,l='-',n=5):
    ax.plot(d['t_s'][::n],d[col][::n],color=c,ls=l,label=label)
def base(a,ang,r):return np.array([np.cos(np.deg2rad(ang)),np.sin(np.deg2rad(ang))])*r
f,(a,b)=plt.subplots(1,2,figsize=(7.05,3.4),gridspec_kw={'width_ratios':[1,1.32]},layout='constrained')
a.set_aspect('equal',anchor='N');a.set(xlim=(-81,81),ylim=(-76,76));a.axis('off')
a.set_title('(a)  Fuel midplane',loc='left',fontsize=10,fontweight='bold')
a.add_patch(Circle((0,0),55,facecolor='#ebeff3',edgecolor=gray))
a.add_patch(Circle((0,0),20,facecolor='white',edgecolor=gray,lw=.8))
for n in range(8):
    ang=90-n*45
    colour=rust if n==2 else blue
    a.add_patch(Circle(base(a,ang,52),7.94,facecolor=colour,edgecolor='white',lw=.8,zorder=3))
    if n==2:a.plot(*base(a,ang,52),marker='x',ms=7.5,mew=1.5,color='white',zorder=4)
    a.text(*base(a,ang,69),'P'+str(n+1),va='center',ha='center',color=colour,fontsize=9)
    xy0=base(a,ang-22.5,55)
    a.plot(*xy0,marker='D',ms=4.,color=green)
    a.plot(*np.array([base(a,ang-22.5,21),xy0]).T,color=green,lw=.45,ls=':',alpha=.6)
a.text(-.5,0,'Bore',ha='center',va='center',fontsize=9)
a.text(25,4,'0°',fontsize=9,color=rust)
a.text(-34,4,'180°',fontsize=9,color=blue,ha='center')
a.plot([-44,-21],[0,0],color=gray,lw=.7);a.plot([21,44],[0,0],color=gray,lw=.7)
b.axis('off');b.set(xlim=(-.25,4.75),ylim=(-.06,4.6))
b.set_title('(b)  One pipe and the feedback path',loc='left',fontsize=10,fontweight='bold')
b.add_patch(Rectangle((0,3.45),4.5,.50,facecolor='#dce8f2',edgecolor=blue,lw=.9))
b.add_patch(Rectangle((0,3.52),4.5,.36,facecolor='white',edgecolor=blue,lw=.5))
b.text(2.25,3.70,'Algebraic vapour transport',fontsize=9,va='center',ha='center')
for x in np.arange(1,3.5,.25):b.add_patch(Rectangle((x,3.95),.25,.25,facecolor='#f7dacc',edgecolor=rust,lw=.5))
b.text(2.25,4.36,'10 fuel contacts',ha='center',fontsize=9,color=rust)
b.text(.5,4.10,'Insulated',ha='center',fontsize=9)
for x in np.arange(3.5,4.5,.25):b.add_patch(Rectangle((x,3.20),.25,.25,facecolor='#bfe2dd',edgecolor=green,lw=.5))
b.text(4,3.03,'Sink',ha='center',fontsize=9,color=green)
b.plot([0,4.5],[2.78,2.78],color=gray,lw=.7)
for x,label in [(0,'0'),(1,'100'),(3.5,'350'),(4.5,'450')]:
    b.plot([x,x],[2.70,2.86],color=gray,lw=.7)
    b.text(x,2.60,label,ha='center',va='top',fontsize=9)
b.text(2.25,2.31,'Distance from insulated end (mm)',ha='center',va='center',fontsize=9)
for x,y,s,c in [(.75,1.57,'Fission power\n'+r'$P_{\mathrm{f}}$',blue),(3.63,1.57,'Fuel temperature\nmean rise '+r'$\overline{\theta}$',rust),(.75,.47,'Six precursor\ngroups $C_j$',blue),(3.63,.47,r'Reactivity'+'\n'+r'$\rho=\alpha\overline{\theta}$',rust)]:
    b.text(x,y,s,color=c,ha='center',va='center',fontsize=9)
for start,end in [((1.38,1.57),(2.83,1.57)),((3.63,1.25),(3.63,.78)),
                  ((3.02,.67),(1.35,1.32)),((.57,1.25),(.57,.80)),((.93,.80),(.93,1.25))]:
    b.annotate('',xy=end,xytext=start,arrowprops=dict(arrowstyle='->',color=gray,lw=.95))
b.text(2.10,1.69,'Net heat',ha='center',fontsize=9,color=gray)
done(f,'geometry')
v=[data('hs0'),data('hs1')]
f,ax=plt.subplots(2,2,figsize=(7.05,4.8),layout='constrained')
a,b,c,e=ax.ravel()
xt='Time (s)'
xy(a,'(a)  Fission power',xt,'Power (W)')
xy(b,'(b)  Fuel feedback',xt,'Mean rise (K)')
xy(c,'(c)  First minute',xt,'Heat rate (W)')
xy(e,'(d)  Diametral contrast',xt,r'$G$ (K)')
for i,(x,col,l) in enumerate(zip(v,[blue,rust],['--','-'])):
    label=['B0   no wall storage','B1   wall storage'][i]
    line(a,x,'P_W',col,label,l);line(b,x,'dmean_K',col,label,l);line(e,x,'contrast_K',col,label,l)
    j=np.argmin(x['P_W'])
    a.plot(x['t_s'][j],x['P_W'][j],marker='o',ms=4,c=col)
    tt=x['t_s'][:121]
    c.plot(tt,sum(x['P%d_in_W'%k][:121] for k in range(1,9)),c=col,ls=l,label='B'+str(i)+' from fuel')
xx=v[1]
c.plot(tt,sum(xx['P%d_out_W'%k][:121] for k in range(1,9)),c=green,ls=':',lw=1.9,label='B1 to sink')
b2=b.secondary_yaxis('right',functions=(lambda u:-1.38*u,lambda u:-u/1.38))
b2.set_ylabel('Reactivity (pcm)',fontsize=9.5)
for q in (a,b,c,e,b2):q.tick_params(labelsize=9)
b.text(.97,.97,r'$\rho$ decreases $\uparrow$',transform=b.transAxes,ha='right',va='top',fontsize=8.5,color=gray)
for q in [a,b,e]:q.set(xlim=(0,1800),xticks=[0,450,900,1350,1800])
a.set_ylim(2440,2760);a.legend(loc='lower right',fontsize=8.5)
c.set_xlim(0,60);c.legend(loc='upper right',fontsize=8.5)
e.set_xlim(0,600);e.set_xticks([0,150,300,450,600])
f.suptitle(r'Fuel conductivity $k_{\mathrm{f}}=20\ \mathrm{W/(m\,K)}$',fontsize=8.5)
done(f,'timing')
f,(a,b)=plt.subplots(1,2,figsize=(7.0,2.65),layout='constrained')
xy(a,'(a)  Similar power histories',xt,'Fission power (W)')
xy(b,'(b)  Different spatial responses',xt,r'$G$ (K)')
u=data('hu1');e=data('equal1')
line(a,v[1],'P_W',rust,'One pipe')
line(a,u,'P_W',blue,'Uniform film','--')
a.plot(e['t_s'][::140],e['P_W'][::140],ls='none',marker='o',ms=3.7,mec=green,mfc='white',label='Heat replay')
line(b,v[1],'contrast_K',rust,'One pipe')
line(b,u,'contrast_K',blue,'Uniform film','--')
b.plot(e['t_s'][::140],e['contrast_K'][::140],ls='none',marker='o',ms=3.6,mec=green,mfc='white',label='Heat replay')
for q in (a,b):q.set(xlim=(0,1800),xticks=[0,450,900,1350,1800])
b.legend(loc='center right',fontsize=8)
f.suptitle(r'Fuel conductivity $k_{\mathrm{f}}=20\ \mathrm{W/(m\,K)}$',fontsize=8.5)
done(f,'signals')

f,(a,b)=plt.subplots(1,2,figsize=(7,2.65),layout='constrained')
xy(a,'(a)  Paired cooling reductions',xt,'Fission power (W)')
xy(b,'(b)  Outer fuel-temperature changes',xt,r'Range $R$ (K)')
for nm,angle,c,l in [('adj1',45,rust,'-'),('rt1',90,plum,'--'),('obt1',135,green,'-.'),('opp1',180,blue,':')]:
    x=data(nm+'_pair')
    for q,k in ((a,'P_W'),(b,'ring_change_span_K')):
        q.plot(x['t_s'][::5],x[k][::5],c=c,ls=l,label=str(angle)+'°',lw=1.75)
        q.set(xlim=(0,1800),xticks=[0,450,900,1350,1800])
a.set_ylim(2020,2780)
a.legend(ncol=4,loc='lower center',borderaxespad=.1,columnspacing=.82,handlelength=1.4,handletextpad=.3,fontsize=8)
f.suptitle(r'Fuel conductivity $k_{\mathrm{f}}=20\ \mathrm{W/(m\,K)}$',fontsize=8.5)
done(f,'separation')
f=plt.figure(figsize=(7,6.18),layout='constrained')
grid=f.add_gridspec(4,2,height_ratios=[.10,1,1,.68])
ax=np.array([[f.add_subplot(grid[i+1,j]) for j in range(2)] for i in range(2)])
prof=rows('profiles')
for a,lab,theta,letter in zip(ax.ravel(),['adj1','rt1','obt1','opp1'],[45,90,135,180],'abcd'):
    vv=[r for r in prof if r['label']==lab and float(r['t_s'])==1800]
    v=np.array([[float(r[k]) for k in ['theta_deg','calculated_K','superposed_K']] for r in vv])
    v[:,1:]-=v[:,1:].mean(0)
    v[:,0]=(v[:,0]+180)%360-180
    v=v[np.argsort(v[:,0])]
    xy(a,'('+letter+')  '+str(theta)+'° separation','Azimuth (deg)' if letter in 'cd' else '','Centred rise (K)' if letter in 'ac' else '')
    a.set_xticks([-180,-90,0,90,180]);a.set(xlim=(-180,180),ylim=(-27,46))
    if letter in 'ab':a.tick_params(labelbottom=False)
    if letter in 'bd':a.tick_params(labelleft=False)
    for phi in [0,-theta]:a.axvline(phi,color='#c9a882',lw=.85,ls='--')
    # Seven sites per fuel sector. Stop the line at each pipe groove.
    for i,sector in enumerate(v.reshape(8,7,3)):
        a.plot(sector[:,0],sector[:,1],color=blue,lw=1.15,label='Pair solve' if i==0 else None)
    a.plot(v[:,0],v[:,2],marker='o',mec=rust,mfc='white',mew=.75,ms=3.,ls='none',label='Rotated sum')
    if letter=='d':
        a.annotate('Opposed pipe',xy=(0,.82),xytext=(.10,.82),xycoords='axes fraction',
                   ha='left',va='center',fontsize=7.5,color='#9a6e42',
                   arrowprops=dict(arrowstyle='->',color='#9a6e42',lw=.8,shrinkA=0,shrinkB=0))
key=f.add_subplot(grid[0,:])
key.axis('off')
key.legend(*ax[0,0].get_legend_handles_labels(),loc='center',ncol=2,handlelength=2,columnspacing=2.6)
res=f.add_subplot(grid[3,:])
xy(res,'(e)  Maximum centred profile error','Pipe separation (deg)','Max. error (K)')
saved=[r for r in rows('comparison') if r['dataset']=='full' and r['source']=='hs1' and float(r['t_s'])==1800]
saved.sort(key=lambda r:int(r['separation_deg']))
angles=np.array([int(r['separation_deg']) for r in saved])
res.bar(angles-5,[float(r['simple_shape_error_K']) for r in saved],width=10,color=gray,label='Rotated sum')
res.bar(angles+5,[float(r['corrected_shape_error_K']) for r in saved],width=10,facecolor='white',edgecolor=green,hatch='///',label='Both terms')
res.set(xlim=(22.5,202.5),ylim=(0,.42),xticks=angles)
res.legend(loc='upper right',ncol=2,fontsize=8.5)
f.suptitle(r'Fuel conductivity $k_{\mathrm{f}}=20\ \mathrm{W/(m\,K)}$',fontsize=8.5)
done(f,'profiles')
f,axes=plt.subplots(1,3,figsize=(7.05,2.4),layout='constrained')
for ax,title,tag,lim in zip(axes,['(a)  Both full','(b)  Both half','(c)  Full and half'],['full','half','mixed'],[.66,.5,.33]):
    xy(ax,title,xt,'Max. error in range (K)' if tag=='full' else '')
    r=[x for x in rows('comparison') if x['dataset']==tag]
    t=np.unique([int(x['t_s']) for x in r])
    methods=[('simple_error_K','Rotated sum','s','--',gray)]
    if tag!='full':methods.append(('amplitude_error_K','Amplitude only','^',':',rust))
    methods.append(('corrected_error_K','Both terms','o','-',green))
    for c,lab,m,style,col in methods:
        y=[max(abs(float(x[c])) for x in r if int(x['t_s'])==j) for j in t]
        ax.plot(t,y,color=col,marker=m,ls=style,mfc='white',ms=3.7,lw=1.3,label=lab)
    ax.set(xlim=(-48,1850),ylim=(-.02*lim,lim),xticks=[0,600,1200,1800])

handles,labels=axes[1].get_legend_handles_labels()
axes[0].legend(handles,labels,loc='center right',fontsize=7.9,handlelength=1.6)
f.suptitle(r'Fuel conductivity $k_{\mathrm{f}}=20\ \mathrm{W/(m\,K)}$',fontsize=8.5)
done(f,'rotation')
f=plt.figure(figsize=(7,4.68),layout='constrained')
grid=f.add_gridspec(3,1,height_ratios=[.21,1,1])
key=f.add_subplot(grid[0])
key.axis('off')
a=f.add_subplot(grid[1])
b=f.add_subplot(grid[2],sharex=a)
a.tick_params(labelbottom=False)
seq=data('hsq1')
high=json.loads((d/'checks/history.json').read_text())
plot=[r for r in rows('windows') if r['model']=='B1']
for ax,title,label,var,ref,dk,bound in [(a,'(a)  Fission power','Change (W)','P_W',2750,'dP_plot_W','plot_dP_bound_W'),(b,'(b)  Diametral temperature contrast','Change (K)','contrast_K',0,'dG_plot_K','plot_dG_bound_K')]:
    xy(ax,title,'Test time (h)' if ax==b else '',label)
    ax.plot([11.65,12],[0,0],color=blue,lw=1.6)
    ax.plot(12+seq['t_s'][::10]/3600,seq[var][::10]-ref,color=blue,label='B1, 20 W/(m K)',lw=1.6)
    for t in [12,12.5,13,13.5]:ax.axvline(t,c=gray,ls=':',lw=.75)
    for j,r in enumerate(plot):
        x=(float(r['start_h'])+float(r['stop_h']))/2
        ax.errorbar(x,float(r[dk]),xerr=.1,yerr=float(r[bound]),fmt='o',color=rust,ms=4.5,elinewidth=1.3,capsize=3,label='Published plot, window mean' if not j else None)
    hvalue=high['mean_first_power_change_W' if ax==a else 'mid_first_K']
    ax.plot(12.35,hvalue,marker='D',ms=5.8,mec='white',mew=.8,mfc=green,ls='none',
            label='B1, 40.09 W/(m K), first window',zorder=6)
    ax.set(xlim=(11.65,14.01),xticks=[11.75,12,12.25,12.5,12.75,13,13.25,13.5,13.75,14])
pre=1000*float(rows('stage_benchmark')[0]['fission_power_mean_kW'])
for i,hour in enumerate([12,13]):
    vals=[(float(r['nominal_time_h']),1000*float(r['fission_power_kW'])-pre)
          for r in rows('benchmark_timeseries') if r['fission_power_kW'] and hour<=float(r['nominal_time_h'])<hour+.5]
    a.scatter(*zip(*vals),marker='s',s=12,edgecolors=plum,facecolors='white',lw=.9,label='Published plot, 90 s' if i==0 else None)
a.set_ylim(-400,388)
b.set_ylim(-4,35)
items,txt=a.get_legend_handles_labels()
key.legend(items,txt,loc='center',ncol=2,fontsize=8.5,columnspacing=2.5)
done(f,'windows')

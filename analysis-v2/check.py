"""Recompute the main comparisons from the supplied measured positions.

Run with Python 3, NumPy, pandas, SciPy, Matplotlib. The outputs in this
directory are the second figure and the printed diagnostic summary.
No network access or external paths are used. This is post-reduction code.
"""
from pathlib import Path
from itertools import permutations
import numpy as np
from numpy.linalg import norm, lstsq
import pandas as pd
from scipy.optimize import linprog
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
def read(name, **kwargs):
    return pd.read_csv(root / 'data' / (name + '.csv'), **kwargs)

def xy(d, base):
    return d[[base + '_e', base + '_n']].to_numpy(dtype=float)

def fit(x, y):
    return lstsq(x, y, rcond=1e-12)[0]

def rms(y):
    return np.sqrt((y*y).sum()/len(y))

def eq(a,b,tol=1e-7):
    np.testing.assert_allclose(a,b,rtol=0,atol=tol)

def scaled_direction():
    mu = read('gaia')[['pmra','pmdec']].iloc[0].to_numpy()
    return mu / norm(mu)

star = 6.46
u_mu = scaled_direction()
neo = read('w2_astrometry')
Y = neo[['east_mas','north_mas']].to_numpy()
X = np.column_stack((np.ones(len(neo)),neo.scan,neo.q))
QG = neo[['qG_east_mas','qG_north_mas']].to_numpy()
assert neo.frames.sum()==102 and len(neo)==21
for beta, goal in enumerate([59.7848,269.3945]):
    residual = Y+beta*QG-X@fit(X[:8], (Y+beta*QG)[:8])
    eq(rms(residual[8:]),goal,0.00005)
    print('Forward beta, RMS',beta,rms(residual[8:]))

archive = read('archive')
assert archive.selected.sum()==39 and len(archive)==40
mep = read('mep_photometry_only',dtype={'cc_flags':str,'moon_masked':str})
mep = mep[(mep.nb==1) & (mep.na==0) & (mep.qi_fact>0) &
          (mep.saa_sep>5) & (mep.cc_flags.str[1]=='0') &
          (mep.moon_masked.str[1]=='0') & (mep.w2sigmpro_ep>0) &
          (mep.w2sigmpro_ep<0.1) & np.isfinite(mep.w2mpro_ep)]
obs = read('target_frames').query("method=='affine' and ok").copy()
obs['frame_id'] = obs.frame.str.replace('_','',regex=False).str[:-2]
forecast = read('forecasts').query("rule=='primary'")
d = obs.merge(mep[['frame_id','w2mpro_ep']],on='frame_id',validate='1:1')
d = d.merge(forecast,on=['frame_id','visit','scan'],suffixes=('_obs',''),validate='1:1')
assert len(d)==38 and d.scan_id.nunique()==33
eq(171787*10**(-.4*d.w2mpro_ep),d.w2_mJy)
eq(1-star/d.w2_mJy,d.q)
outside = (d.q<neo.q.min()) | (d.q>neo.q.max())
eq(outside.groupby(d.visit).sum(),[0,3,12])
design = np.column_stack((np.ones(len(d)),d.scan,d.q))
for beta, key in enumerate(('moving','stationary')):
    pred = design@fit(X,Y+beta*QG)-beta*d.q.to_numpy()[:,None]*xy(d,'gaia')
    eq(pred,xy(d,key))
delta_G = d[['gaia_e_obs','gaia_n_obs']].to_numpy()-xy(d,'gaia')
print('Largest difference in predicted Gaia position (mas)',norm(delta_G,axis=1).max())
assert norm(delta_G,axis=1).max()<.5
def summarize(table):
    q = table.groupby('visit').mean(numeric_only=True)
    return [rms(xy(q,'res')-xy(q,k)) for k in ('moving','stationary')]

hist = d.groupby('visit').mean(numeric_only=True)
eq(summarize(d),[18.64664946,342.64804287])
sep = norm(xy(hist,'moving')-xy(hist,'stationary'),axis=1)
e0, e1 = (norm(xy(hist,'res')-xy(hist,k),axis=1) for k in ('moving','stationary'))
ctrl = read('historical_controls')
all_ctrl = ctrl.groupby(['visit','star'])[['res_e','res_n']].mean().reset_index()
ctrl = ctrl[ctrl.frame.isin(d.frame)].groupby(['visit','star'])[['res_e','res_n']].mean().reset_index()
eq(np.median(norm(xy(all_ctrl[all_ctrl.visit==2],'res'),axis=1)),39.7393,.0001)
field = pd.Series(norm(xy(ctrl,'res'),axis=1)).groupby(ctrl.visit.to_numpy()).median()
eq(field.to_numpy(),[40.2161,37.0774,60.6946],.0001)
assert len(ctrl)==84 and (sep>2*field.to_numpy()).all()
for j in range(3):
    print('Historic date, N, flux, q, errors, separation, field median', j+1,
          (d.visit==j+1).sum(), *np.round([hist.w2_mJy.iloc[j],hist.q.iloc[j],
          e0[j],e1[j],sep[j],field.iloc[j]],4))
tie=((e1**2-e0**2).sum()/(2*sep.sum()))
eq(tie,170.9088761)
scan = d.groupby(['visit','scan_id']).mean(numeric_only=True).reset_index()
eq(summarize(scan),[23.85050213,337.26931948])
for identifier in scan.scan_id.unique():
    a,b=summarize(scan[scan.scan_id!=identifier])
    assert a<b
print('Backcast RMS, tie, omissions',summarize(d),tie,len(scan))
mo = read('moffat_frames').query('used').rename(columns={'id':'frame'})
joint = d[d.frame.isin(mo.frame)]
assert len(joint)==31 and len(mo)==32
eq(summarize(joint),[25.22297168,347.9029412])
other = joint.drop(columns=['res_e','res_n']).merge(
    mo[['frame','res_e','res_n']],on='frame',validate='1:1')
eq(summarize(other),[52.27037415,369.06359923])
print('Same frames, primary and Moffat RMS',summarize(joint),summarize(other))

all_frames = read('frames').query("method=='affine' and ok").copy()
assert len(all_frames)==140 and all_frames.scan_id.nunique()==134
assert all_frames.color.notna().sum()==139
all_frames['u'] = 1/all_frames.psf_mjy
for axis in ['e','n']:
    all_frames['gu_'+axis]=all_frames['gaia_'+axis]*all_frames.u
vis = all_frames.groupby('v').mean(numeric_only=True).reset_index()
saved = read('visits')
for col in ['u','color','scan','res_e','res_n','gaia_e','gaia_n','gu_e','gu_n','dt']:
    eq(vis[col],saved[col])
print('Range of visit means, min excess exposure',
      vis.psf_mjy.min(),vis.psf_mjy.max(),all_frames.psf_mjy.min()-star)
x = np.column_stack((np.ones(len(vis)),vis.scan,vis.u))
z = [-xy(vis,'gaia')+star*xy(vis,'gu'),-xy(vis,'gu')]
def residualize(a,m=x):
    return a-m@fit(m,a)
signal = np.column_stack([residualize(s).ravel() for s in z])
y = residualize(xy(vis,'res')).ravel()
joint_fit = fit(signal,y)
corr = np.dot(*signal.T)/np.prod(norm(signal,axis=0))
eq(joint_fit,[.1122916753,-.8131959350])
eq(corr,.9819545256)
print('Joint fit and residual template cosine',joint_fit,corr)
eq(norm(y)/np.sqrt(len(vis)),32.51436912)
for i, goal in enumerate([.01201973058,.0649083055]):
    p = signal[:,i]@y/(signal[:,i]@signal[:,i])
    eq(p,goal)
    print('Stationary law, estimate, RMS',('beta','C')[i],p,
          norm(y-p*signal[:,i])/np.sqrt(len(vis)))
eq(norm(residualize(z[0],np.column_stack([x,vis.dt]))),75.44,.01)
for beta, goal in [(0,36.98636873),(.05,37.51971029),(.25,60.82218189)]:
    folded=[]
    for year in vis.year.unique():
        t=vis.year.to_numpy()==year
        a=xy(vis,'res')-beta*z[0]
        folded.extend(a[t]-x[t]@fit(x[~t],a[~t]))
    eq(rms(np.array(folded)),goal)
    print('Leave year out, beta, RMS',beta,rms(np.array(folded)))
controls = read('control_scores').query("mode=='base' and law=='beta'")
assert len(controls)==16 and sum(controls.zero_required_B_lower>100)==8
print('Control median bracketing budgets (mas)',controls.zero_required_B_lower.median(),
      controls.zero_required_B_upper.median())

# Cross-check selected maxima with an independently oriented polygon grid.
# For each B, inscribed and circumscribed regular polygons bracket the circle.
bounds = read('radial_upper').query("S==6.46 and D_mas_yr==0 and U_mas_yr==0")
def bracket(mode,law,B,D=0,k=192):
    M=x.copy()
    if mode=='calib':
        old=(vis.v<=3).astype(float)
        M=np.column_stack([M,vis.color,vis.scan*vis.color,old,vis.scan*old])
    if mode=='hard':
        M=np.column_stack([M,vis.color,vis.scan*vis.color,np.eye(len(vis))[:,:3],
                           saved[['det_x','det_y','ssx','scx','ssy','scy']]])
    if D>0:
        M=np.column_stack([M,vis.dt])
    theta=(np.arange(k)+.4)*(2*np.pi/k)
    dirs=np.column_stack([np.cos(theta),np.sin(theta)])
    index=0 if law=='beta' else 1
    design=np.column_stack([np.kron(M,dirs),(z[index]@dirs.T).ravel()])
    data=(xy(vis,'res')@dirs.T).ravel()
    radius=np.full(len(data),B)
    if 0<D<np.inf:
        velocity=np.zeros((len(dirs),design.shape[1]))
        velocity[:,-3:-1]=dirs
        design=np.vstack([design,velocity])
        data=np.r_[data,np.zeros(len(dirs))]
        radius=np.r_[radius,np.full(len(dirs),D)]
    objective=np.zeros(design.shape[1])
    objective[-1]=-1
    cap=[1,all_frames.psf_mjy.min()-star][index]
    out=[]
    for scale in [np.cos(np.pi/k),1]:
        res=linprog(objective,A_ub=design,b_ub=data+radius*scale,
           bounds=[(None,None)]*(design.shape[1]-1)+[(0,cap)],method='highs')
        assert res.success
        out.append(-res.fun)
    all_bounds=read('radial_upper').query("S==6.46 and U_mas_yr==0")
    old=all_bounds[(all_bounds['mode']==mode)&(all_bounds.law==law)&
                   (all_bounds.B_mas==B)&(all_bounds.D_mas_yr==D)].iloc[0]
    assert out[1]+1e-7>=old.lower and out[0]-1e-7<=old.upper
    print('Overlapping brackets',mode,law,B,'mas with drift budget',D,*np.round(out,7))
for model in ['base','calib']:
    for law in ['beta','C']:
        for B in [60,75,100]:
            bracket(model,law,B)
for law in ['beta','C']:
    bracket('hard',law,100)
    bracket('base',law,100,D=3)
    bracket('base',law,60,D=np.inf)
levels=read('seasons')
def changes(a):
    return 100*np.log(a[1::2]/a[::2])
def ranks(a):
    return np.argsort(np.argsort(a))
def distance(a,b):
    return int(np.sum((ranks(a)-ranks(b))**2))
g,w2=(changes(levels[c].to_numpy()) for c in ['g_relative','W2_mJy'])
rho=1-distance(g,w2)/35
tail=sum(abs(35-distance(g,w))>=abs(35-distance(g,w2)) for w in permutations(w2))
assert tail==98 and (g*w2<0).sum()==5
print('Within-year rho, two-sided tail count',rho,tail)

# Exhaustive permutation adjustment. Both WISE bands use the same order.
orders=np.array(list(permutations(range(6))))
bands=[w2,changes(levels.W1_mJy.to_numpy())]
pool=[]
for row in read('optical_changes').itertuples(index=False,name=None):
    vals=np.array(row[3:],dtype=float)
    mask=np.isfinite(vals)
    n=mask.sum()
    if n<4:
        continue
    for series in bands:
        aligned=series[orders][:,mask]
        order_ranks=np.argsort(np.argsort(aligned,axis=1),axis=1)
        distance2=((order_ranks-ranks(vals[mask]))**2).sum(axis=1)
        rho_num=np.abs(n*(n*n-1)-6*distance2)
        pool.append((rho_num[:,None]>=rho_num).sum(axis=0))
best=np.min(pool,axis=0)
assert len(pool)==46 and best[0]==74
assert (best<=74).sum()==490 and (best<=98).sum()==568
print('Eligible windows, minimum, adjusted best and primary tails',
      len(pool),best[0],(best<=74).sum(),(best<=98).sum())

# Two-panel vector figure. Points in panel b use the original polygon brackets.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.6,
                     'pdf.fonttype':42,'axes.linewidth':.65,
                     'axes.spines.top':False,'axes.spines.right':False})
navy,teal,rust,grey='#172F40','#00788A','#BD4F23','#798D9B'
fig,(left,right)=plt.subplots(1,2,figsize=(7.10,2.77))
fig.subplots_adjust(left=.097,right=.982,bottom=.18,top=.749,wspace=.31)
for ax in [left,right]:
    ax.grid(axis='y',color='#D7E1E5',lw=.6,zorder=0)
    ax.set_axisbelow(True)
    ax.spines['bottom'].set_color(grey)
    ax.spines['left'].set_color(grey)
    ax.tick_params(length=2.7,width=.65,color=grey,pad=3,labelsize=8)
    ax.xaxis.label.set_color(navy)
    ax.yaxis.label.set_color(navy)
for ax, title in [(left,'a   Earlier W2 centroids'),(right,'b   Partial stationary excess')]:
    ax.text(0,1.31,title,ha='left',va='center',color=navy,
            fontsize=10,weight='bold',transform=ax.transAxes)
left.axvline(0,color=grey,ls='--',lw=.75)
ypos=np.array([2,1,0])
for j in range(3):
    c=xy(ctrl[ctrl.visit==j+1],'res')@u_mu
    left.scatter(np.sort(c),ypos[j]-.21+.045*(np.arange(len(c))%3-1),
          s=8,c=grey,alpha=.7,linewidths=0,label='Field stars' if j==0 else None)
for col,marker,color,delta,label in [
    ('res','o',navy,0,'Measured'),('moving','D',teal,.18,'Co-moving'),
    ('stationary','^',rust,.18,'Stationary')]:
    left.plot(xy(hist,col)@u_mu,ypos+delta,marker=marker,ms=5,ls='none',
              color=color,label=label)
left.set_yticks(ypos,labels=['Jan 2010','Aug 2010','Jan 2011'])
left.set(xlim=(-115,525),ylim=(-.43,2.45),xlabel='Along-track offset (mas)')
left.set_xticks(np.arange(-100,501,100))
h,l=left.get_legend_handles_labels()
left.legend([h[j] for j in [1,0,2,3]],[l[j] for j in [1,0,2,3]],frameon=False,
            ncol=2,loc='lower center',bbox_to_anchor=(.50,1.005),
            borderaxespad=0,handlelength=1,handletextpad=.4,columnspacing=1.65,
            labelspacing=.24,fontsize=8)
for m,label,marker,color,style in [
    ('base','Baseline','o',teal,'-'),('calib','Color and era','s',navy,'--'),
    ('hard','Detector terms','^',rust,'-.')]:
    sub=bounds[(bounds['mode']==m)&(bounds.law=='beta')].sort_values('B_mas')
    right.plot(sub.B_mas,50*(sub.lower+sub.upper),marker=marker,
               color=color,ms=4.2,lw=1.3,ls=style,label=label)
right.set(xlim=(46,154),ylim=(0,106),xlabel='Allowed error per visit, $B$ (mas)',
          ylabel=r'Maximum $\beta$ (%)')
right.set_xticks([50,75,100,125,150])
right.set_yticks(np.arange(0,101,20))
right.legend(frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.50,1.005),
             borderaxespad=0,handlelength=1.65,labelspacing=.24,fontsize=8,
             columnspacing=1.0,handletextpad=.45)
fig.savefig(root/'historical.pdf',metadata={'CreationDate':None,'Creator':'Matplotlib'})
print('All checks passed')

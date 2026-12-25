"""Typeset the Letter figures from frozen, already tabulated TURB-Lagr results.
No raw trajectories, solver or statistical estimation are involved.
Usage: python figures.py [directory-of-tables]
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

root = Path(__file__).resolve().parent
tables = (Path(sys.argv[1]) if len(sys.argv) > 1 else
          root / ('tables' if (root/'tables').is_dir() else 'turb-lagr'))
def read(file):
    return np.genfromtxt(tables/(file+'.csv'), names=True, delimiter=',')
outdir = root / 'figures'
outdir.mkdir(exist_ok=True)
def save(fig, file):
    fig.savefig(outdir/(file+'.pdf'), metadata={'CreationDate':None, 'ModDate':None})
    plt.close(fig)
navy, teal, rust, gray = '#19364c', '#006a88', '#b24319', '#486779'
mpl.rcParams.update({'font.family':'DejaVu Sans', 'font.size':8,
    'axes.edgecolor':gray,'axes.linewidth':.55,'text.color':navy,
    'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
    'xtick.labelsize':7.3,'ytick.labelsize':7.3,'xtick.major.width':.55,
    'ytick.major.width':.55,'xtick.major.size':2,'ytick.major.size':2,
    'xtick.major.pad':2,'ytick.major.pad':2,'axes.labelpad':2.0,
    'axes.unicode_minus':True,'mathtext.fontset':'dejavusans',
    'axes.titlesize':8.1,'axes.titleweight':'bold','axes.titlepad':5,
    'pdf.fonttype':42,'legend.frameon':False,'legend.fontsize':7.1,
    'legend.handletextpad':.35,'legend.borderpad':0,'legend.labelspacing':.3,
    'legend.handlelength':1.45,'savefig.facecolor':'white'})
cmap = LinearSegmentedColormap.from_list('transfer',
    ['#163469','#19659b','#64abbc','#b6dce4','#fcfbf6','#ffd69d','#e28946','#bd4f2d','#87212d'], N=257)
maps = read('two_offsets')
fig = plt.figure(figsize=(7.04,1.97))
for k, (field,title) in enumerate([('X_A_full','(a) Positions'),('U_B_full','(b) Velocities'),
                       ('U_B_even','(c) Reversal even'),('U_B_odd','(d) Reversal odd')]):
    ax=fig.add_axes([(.39+k*1.555)/7.04,.405/1.97,1.325/7.04,1.325/1.97])
    a=np.full((17,17),np.nan)
    a[8+(maps['j']/16).astype(int),8+(maps['i']/16).astype(int)]=maps[field]
    assert np.all(np.isfinite(a))
    image=ax.pcolormesh(np.arange(-8.5,9),np.arange(-8.5,9),a,
                        cmap=cmap,vmin=-4,vmax=4,edgecolors='face',lw=.08)
    ax.set_xticks([-8,-4,0,4,8])
    ax.set_yticks([-8,-4,0,4,8])
    ax.set_title(title,loc='left')
    ax.set_xlabel(r'$a/\delta$')
    if k==0: ax.set_ylabel(r'$b/\delta$')
    else: ax.tick_params(labelleft=False)
    if k in (0,1):
        for c,ms in [('white',5.4),(navy,4.4)]:
            ax.plot([-4,4],[-4,4],ls='none',marker='o',mfc='none',
                    mec=c,mew=.8,ms=ms)
bar=fig.colorbar(image,cax=fig.add_axes([6.60/7.04,.405/1.97,.090/7.04,1.325/1.97]),
                 ticks=[-4,-2,0,2,4])
bar.ax.set_title(r'$\mathcal{P}_{z,\delta}$')
save(fig,'reversal')

def base(ax,title):
    for side in ['right','top']: ax.spines[side].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.45,color='#dce3e7')
    ax.set_title(title,loc='left')
    ax.axhline(0,lw=.65,color='#879eab')
def compare(ax,x,y,xobs,color,marker,ls='-',label=None):
    ax.plot(x,y,ls=ls,color=color,lw=1.25,label=label)
    ax.plot(x,xobs,ls='none',marker=marker,ms=3.2,mfc='white',mec=color,mew=.82)
fig=plt.figure(figsize=(7.04,2.05))
ax,bx,cx=[fig.add_axes([left/7.04,.39/2.05,1.875/7.04,1.38/2.05])
          for left in (.345,2.70,5.055)]
base(ax,'(a) Equal offsets')
diag=maps[maps['i']==maps['j']]
for f,c,m,s,l in [('full',navy,'o','-','Full'),('even',teal,'s','--','Even'),('odd',rust,'^','-','Odd')]:
    compare(ax,diag['i']/16,diag['U_B_'+f],diag['X_A_'+f],c,m,s,l)
ax.set(ylim=(-3.6,4.57),yticks=[-3,-2,-1,0,1,2,3,4],xlim=(-8.6,8.6),
       xticks=[-8,-4,0,4,8],xlabel=r'Offset $a/\delta=b/\delta$')
ax.legend(loc='upper right',labelcolor='linecolor')
base(bx,'(b) Three dispersion lags')
curves=read('curves')
s=curves[(curves['eta']==32)&(curves['main']==1)]
compare(bx,s['T'],s['U_B'],s['X_A'],rust,'o')
bx.set(xlim=(0,1.2),ylim=(-.1,1.65),yticks=[0,.5,1,1.5],xticks=[0,.3,.6,.9,1.2],xlabel=r'Central lag $T$')
bx.legend([Line2D([0],[0],color=rust,lw=1.25),Line2D([0],[0],marker='o',mfc='white',
           mec=rust,ls='none',ms=3.2)],['Velocities','Positions'],loc='upper right')
base(cx,'(c) Placement of $g$')
con=read('contrast')
for f,c,m,s,l in [('outer',rust,'o','-','Outer'),('inside',teal,'s','--','Middle')]:
    compare(cx,con['h'],con['velocities_B_'+f],con['positions_A_'+f],c,m,s,l)
cx.set(xlim=(0,1.2),ylim=(-.11,1.52),yticks=[0,.5,1,1.5],xticks=[0,.3,.6,.9,1.2],xlabel=r'Span $h$')
cx.legend(loc='upper right',labelcolor='linecolor')
save(fig,'timing')


# Supplemental figures. The first panel below illustrates only the geometry
# of the sampling grid. All numerical panels display columns as archived.
from matplotlib.patches import Polygon
fig=plt.figure(figsize=(6.5,2.23))
ax=fig.add_axes([.063,.20,.235,.685])
q=np.arange(-8,9); ix,iy=np.meshgrid(q,q)
ax.set_title('(a) Complete spans',loc='left')
ax.scatter(ix,iy,s=2.5,color='#bdcbd0',lw=0)
for m,c in [(8,teal),(4,rust)]:
    corners=[(0,-m),(-m,-m),(-m,0),(0,m),(m,m),(m,0)]
    ax.add_patch(Polygon(corners,closed=True,facecolor=c+'19',edgecolor=c,lw=.85))
    inside=np.maximum(np.maximum(abs(ix),abs(iy)),abs(ix-iy))==m
    ax.scatter(ix[inside],iy[inside],s=6,c=c,lw=0)
ax.set(xlabel=r'$i=a/\delta$',ylabel=r'$j=b/\delta$',aspect='equal',xticks=[-8,-4,0,4,8],yticks=[-8,-4,0,4,8],
       xlim=(-8.6,8.6),ylim=(-8.6,8.6))
ax=fig.add_axes([.402,.20,.555,.685])
base(ax,'(b) Widening the time window at fixed resolution')
r=read('range_control')
for col,c,s,m,l in [('even_share',teal,'-','o','Even share of full map'),
                     ('fixed_R2',rust,'--','s',r'$R^2$ for odd part from dispersion')]:
    ax.plot(r['max_span'],100*r[col],color=c,ls=s,marker=m,ms=3.8,mew=.95,mfc='white',lw=1.2,label=l)
ax.set_ylim(0,103);ax.set_yticks([0,25,50,75,100],labels=['0','25','50','75','100%'])
ax.set_xlim(.04,1.20);ax.set_xticks([.072,.288,.576,.864,1.152])
ax.set_xlabel('Largest included span')
ax.legend(loc='lower right')
save(fig,'window')
fig=plt.figure(figsize=(6.55,1.91))
for k,eta in enumerate((8,16,32)):
    ax=fig.add_axes([.062+.328*k,.20,.258,.666])
    base(ax,'('+chr(97+k)+r')  $\ell='+str(eta)+r'\eta$')
    s=curves[(curves['eta']==eta)&(curves['main']==1)]
    ax.fill_between(s['T'],s['U_B']-s['JK_U_B'],s['U_B']+s['JK_U_B'],color=teal,alpha=.21,lw=0)
    ax.plot(s['T'],s['U_B'],color=teal,lw=1.25,label='Velocities')
    ax.errorbar(s['T'],s['X_A'],s['JK_X_A'],fmt='o',ms=3.4,mfc='white',mec=rust,color=rust,lw=.78,capsize=1.5,mew=.8,label='Positions')
    ax.set(ylim=(-.1,1.65),yticks=[0,.5,1,1.5],xlim=(0,1.2),
           xticks=[0,.3,.6,.9,1.2],xlabel=r'Central lag $T$')
    if k==0: ax.legend(loc='upper right')
save(fig,'widths')

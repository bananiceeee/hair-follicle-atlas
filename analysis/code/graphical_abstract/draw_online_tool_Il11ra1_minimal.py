from pathlib import Path
import gzip, struct, os
os.environ['MPLCONFIGDIR']='D:/Desktop/water/AROH_thesis_archive/.runtime/matplotlib_velocity'
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
from matplotlib.colors import LinearSegmentedColormap
base=Path('D:/Desktop/water/AROH_thesis_archive/hair-follicle-atlas/docs/data/skin')
out=Path('D:/Desktop/water/00.小论文/figures_AI/图形摘要素材')
n,chunk,scale=map(int,(base/'format.tsv').read_text().strip().split())
genes=(base/'genes.txt').read_text().splitlines(); idx=genes.index('Il11ra1')
block=idx//chunk; width=min(chunk,len(genes)-block*chunk); local=idx%chunk
raw=gzip.decompress((base/f'{block:04d}.bin').read_bytes())
counts=np.frombuffer(raw,dtype='<u4',count=width)
offset=width*4+int(counts[:local].sum())*4; count=int(counts[local])
ci=np.frombuffer(raw,dtype='<u2',count=count,offset=offset)
v=np.frombuffer(raw,dtype='<u2',count=count,offset=offset+count*2).astype(float)/scale
expr=np.zeros(n); expr[ci]=v
raw=(base/'cells.bin').read_bytes(); x=np.frombuffer(raw,dtype='<f4',count=n); y=np.frombuffer(raw,dtype='<f4',count=n,offset=n*4); types=np.frombuffer(raw,dtype='u1',count=n,offset=n*8)
labels=[]; colors=[]
for row in (base/'cell-types.tsv').read_text().splitlines()[1:]:
    name,col=row.split('\t'); labels.append(name.replace('ORS/HFSC_like','ORS/HFSC-like')); colors.append(col)
rates=[100*np.mean(expr[types==i]>0) for i in range(len(labels))]
plt.rcParams.update({'font.family':'Arial','svg.fonttype':'none','pdf.fonttype':42})
fig=plt.figure(figsize=(4.8,3.6),facecolor='none')
ui=fig.add_axes([0,0,1,1]); ui.set_xlim(0,480); ui.set_ylim(0,360); ui.axis('off')
ink='#231B18'
# A simple query-to-results diagram, without a decorative browser frame.
ui.add_patch(FancyBboxPatch((105,304),270,42,boxstyle='round,pad=0,rounding_size=4',facecolor='white',edgecolor=ink,linewidth=1.5))
ui.add_patch(Circle((127,326),6,fill=False,edgecolor=ink,linewidth=1.4)); ui.plot([131,137],[322,316],color=ink,lw=1.4)
ui.text(151,325,'Il11ra1',ha='left',va='center',fontsize=16,fontstyle='italic',color='black')
ui.plot([332,332],[305,345],color=ink,lw=1.2)
ui.annotate('',xy=(362,325),xytext=(342,325),arrowprops=dict(arrowstyle='-|>',color=ink,lw=1.6,mutation_scale=13))
ui.plot([240,240],[304,289],color=ink,lw=1.2)
ui.plot([99,359],[289,289],color=ink,lw=1.2)
for xx in [99,359]:
    ui.annotate('',xy=(xx,271),xytext=(xx,289),arrowprops=dict(arrowstyle='-|>',color=ink,lw=1.2,mutation_scale=10))
ui.text(99,253,'UMAP',ha='center',fontsize=10.5,weight='bold',color='black')
ui.text(345,253,'Detected cells (%)',ha='center',fontsize=10.5,weight='bold',color='black')
ax=fig.add_axes([.005,.055,.43,.61]); ax.set_aspect('equal'); ax.axis('off')
cmap=LinearSegmentedColormap.from_list('web',['#E2E5E5','#4575B4','#E8B24D','#BF2E26'])
cap=np.quantile(expr[expr>0],.99)
zero=expr==0; ax.scatter(x[zero],y[zero],s=1.45,c='#E2E5E5',linewidths=0)
pos=np.flatnonzero(~zero); pos=pos[np.argsort(expr[pos])]
ax.scatter(x[pos],y[pos],s=1.65,c=expr[pos],cmap=cmap,vmin=0,vmax=cap,linewidths=0)
ax.margins(.06)
# Sparse graphical-abstract annotation; the map and all twelve bars retain real data.
for i,(name,col,pct) in enumerate(zip(labels,colors,rates)):
    yy=229-i*18.8
    ui.text(218,yy,name,va='center',fontsize=7.5,color='black')
    ui.add_patch(plt.Rectangle((325,yy-3.4),106,6.8,facecolor='#EEEEEE',edgecolor='none'))
    ui.add_patch(plt.Rectangle((325,yy-3.4),106*pct/100,6.8,facecolor=col,edgecolor='none'))
    ui.text(476,yy,f'{np.floor(pct*10+0.5)/10:.1f}',ha='right',va='center',fontsize=7.5,color='black')
cax=fig.add_axes([.08,.034,.23,.017]); cax.imshow(np.linspace(0,1,256)[None,:],aspect='auto',cmap=cmap); cax.axis('off')
ui.text(35,5,'Low',fontsize=6.5,ha='center'); ui.text(151,5,'High',fontsize=6.5,ha='center')
for ext in ['svg','pdf','png']:
    fig.savefig(out/f'Online_tool_Il11ra1_minimal.{ext}',dpi=450,transparent=True,pad_inches=0)
print('Saved minimal SVG, PDF and PNG')

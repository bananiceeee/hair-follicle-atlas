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
fig=plt.figure(figsize=(6.8,4.5),facecolor='none')
ui=fig.add_axes([0,0,1,1]); ui.set_xlim(0,680); ui.set_ylim(0,450); ui.axis('off')
ink='#204A49'; teal='#087D80'
ui.add_patch(FancyBboxPatch((9,9),662,432,boxstyle='round,pad=0,rounding_size=24',facecolor='white',edgecolor=ink,linewidth=2.1))
ui.add_patch(FancyBboxPatch((11,369),658,70,boxstyle='round,pad=0,rounding_size=22',facecolor='#EAF5F3',edgecolor='none'))
ui.add_patch(plt.Rectangle((11,369),658,30,color='#EAF5F3',ec='none'))
for i,c in enumerate(['#D98074','#E5BD67','#72B09E']): ui.add_patch(Circle((31+i*14,409),4,color=c))
ui.add_patch(FancyBboxPatch((100,384),546,43,boxstyle='round,pad=0,rounding_size=15',facecolor='white',edgecolor='#C1DAD6',linewidth=.9))
ui.add_patch(Circle((122,407),6.5,fill=False,edgecolor=teal,linewidth=1.6)); ui.plot([127,133],[402,396],color=teal,lw=1.6)
ui.text(147,405,'Il11ra1',ha='left',va='center',fontsize=17,fontstyle='italic',color=ink)
ui.add_patch(FancyBboxPatch((558,391),77,29,boxstyle='round,pad=0,rounding_size=10',facecolor=teal,edgecolor='none'))
ui.text(596,405,'Search',ha='center',va='center',fontsize=10,color='white',weight='bold')
ui.text(155,343,'Expression',ha='center',fontsize=12,weight='bold',color=ink)
ui.text(468,343,'Detected cells (%)',ha='center',fontsize=12,weight='bold',color=ink)
ui.plot([303,303],[44,327],color='#E0EAE7',lw=1)
ax=fig.add_axes([.035,.18,.395,.54]); ax.set_aspect('equal'); ax.axis('off')
cmap=LinearSegmentedColormap.from_list('web',['#E2E5E5','#4575B4','#E8B24D','#BF2E26'])
cap=np.quantile(expr[expr>0],.99)
zero=expr==0; ax.scatter(x[zero],y[zero],s=1.25,c='#E2E5E5',linewidths=0)
pos=np.flatnonzero(~zero); pos=pos[np.argsort(expr[pos])]
ax.scatter(x[pos],y[pos],s=1.5,c=expr[pos],cmap=cmap,vmin=0,vmax=cap,linewidths=0)
ax.margins(.06)
# Compact axis glyph remains separate from the real scatter.
ui.annotate('',xy=(64,79),xytext=(34,79),arrowprops=dict(arrowstyle='->',color=ink,lw=1))
ui.annotate('',xy=(34,109),xytext=(34,79),arrowprops=dict(arrowstyle='->',color=ink,lw=1))
ui.text(40,65,'UMAP',fontsize=7,color=ink)
cax=fig.add_axes([.155,.105,.20,.016]); gradient=np.linspace(0,1,256)[None,:]; cax.imshow(gradient,aspect='auto',cmap=cmap,extent=(0,cap,0,1)); cax.axis('off')
ui.text(105,36,'0',fontsize=7,color=ink); ui.text(241,36,f'{cap:.1f}',fontsize=7,color=ink,ha='right')
ui.text(170,20,'Expression',fontsize=7,color=ink,ha='center')
# Detection bars: exact percentages recomputed from the same web expression data.
for i,(name,col,pct) in enumerate(zip(labels,colors,rates)):
    yy=314-i*23
    ui.text(318,yy,name,va='center',fontsize=8.3,color=ink)
    ui.add_patch(FancyBboxPatch((426,yy-4),177,8,boxstyle='round,pad=0,rounding_size=3',facecolor='#ECF1F0',edgecolor='none'))
    ui.add_patch(FancyBboxPatch((426,yy-4),177*pct/100,8,boxstyle='round,pad=0,rounding_size=2',facecolor=col,edgecolor='none'))
    ui.text(651,yy,f'{np.floor(pct*10+0.5)/10:.1f}%',ha='right',va='center',fontsize=8.3,color=ink)
for ext in ['svg','pdf','png']:
    fig.savefig(out/f'Online_tool_Il11ra1_compact.{ext}',dpi=450,transparent=True,pad_inches=0)
print('gene',idx,'cells',n,'detected',int((expr>0).sum()))
print(dict(zip(labels,[round(r,1) for r in rates])))
print(out)


"""Refresh frozen RNA velocity with the current manual annotation, then replot.

No velocity fitting, PCA, neighbors, UMAP, terminal states or latent-time fitting.
Refuse changed cell membership: that would require a separate analysis decision.
"""
from __future__ import annotations
import argparse
import copy
import hashlib
import importlib.metadata as version
import json
import os
from pathlib import Path
import shutil
import sys

ROOT=Path('D:/Desktop/water/AROH_thesis_archive')
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.runtime/matplotlib_velocity'))
os.environ.setdefault('NUMBA_CACHE_DIR',str(ROOT/'.runtime/numba_velocity'))
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PathCollection, QuadMesh
import scanpy as sc
import scvelo as scv

RESULT=ROOT/'results/mouse_T2/velocity'
INPUT=RESULT/'h5ad/T2_HF_core_velocity_complete.h5ad'
OUTPUT=RESULT/'h5ad/T2_HF_core_velocity_current_annotation.h5ad'
MANUAL=ROOT/'inputs/manual_annotations/T2_HF_secondary.csv'
CELL_MAP=ROOT/'results/annotation_review_2026-11-08/02_mouse_secondary_metadata_snapshot.csv'
PRIMARY=ROOT/'inputs/manual_annotations/T2_whole_skin_paper_final.csv'
UMAP=Path('D:/Desktop/water/01.data/internal/t2_sc_data_ref_mm39/results/06_scvelo_HF_export/T2_HF_scvelo_hf_umap.tsv')
FIG=ROOT/'figures/Fig5/supplement/02_velocity_pending'
TABLES=RESULT/'tables_current_annotation'
SOURCE=ROOT/'figures/Fig5/source_data/velocity'
HISTORY=ROOT/'history/2026-11-08_velocity_onplot_labels'
ORDER=['ORS B1','ORS B2','ORS SB/HFSC','uHF','uCP','mCP','S100a8+CP','IRS/CX']
PALETTE_FILE=ROOT/'inputs/manual_annotations/T2_HF_celltype_colors.csv'
if not PALETTE_FILE.exists():raise RuntimeError('Export the shared HF palette with code/00_shared/export_HF_celltype_palette.R first')
palette_table=pd.read_csv(PALETTE_FILE)
if palette_table.cell_type.duplicated().any():raise RuntimeError('Duplicate shared palette labels')
PALETTE=dict(zip(palette_table.cell_type,palette_table.color))
if set(ORDER)-set(PALETTE):raise RuntimeError('Shared HF palette misses active velocity labels')
for d in [FIG,TABLES,SOURCE,HISTORY]:d.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'Arial','font.size':7,'axes.titlesize':8,'axes.titleweight':'bold','axes.labelsize':7,
                     'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,
                     'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
scv.settings.verbosity=2

def digest(x):
    h=hashlib.sha256()
    if sparse.issparse(x):
        y=x.tocsr();h.update(str(y.shape).encode())
        for v in (y.data,y.indices,y.indptr):h.update(np.ascontiguousarray(v).view(np.uint8))
    else:
        y=np.asarray(x);h.update(str((y.shape,y.dtype)).encode());h.update(np.ascontiguousarray(y).view(np.uint8))
    return h.hexdigest()

def fingerprints(a):
    out={'X':digest(a.X),'cells':digest(a.obs_names.to_numpy(dtype='S')),
         'genes':digest(a.var_names.to_numpy(dtype='S'))}
    for slot in ['layers','obsm','obsp']:
        for k,v in getattr(a,slot).items():out[slot+'/'+k]=digest(v)
    for k,v in a.uns.items():
        if sparse.issparse(v):out['uns/'+k]=digest(v)
    for k in ['root_cells','end_points','latent_time','dynamical_velocity_length',
              'dynamical_velocity_confidence','stochastic_velocity_confidence']:
        if k in a.obs:out['obs/'+k]=digest(a.obs[k].to_numpy())
    for k in a.var.columns:
        if k.startswith('fit_') and pd.api.types.is_numeric_dtype(a.var[k]):out['var/'+k]=digest(a.var[k].to_numpy())
    return out

def resolved_manual():
    t=pd.read_csv(MANUAL,dtype={'hf_subcluster':str}).fillna('')
    assert not t.hf_subcluster.duplicated().any()
    label=pd.Series('',index=t.index,dtype=object)
    for col in ['hf_subtype_label','hf_subtype_final','hf_lineage_final']:
        label=label.where(label.ne(''),t[col].astype(str).str.strip())
    if label.eq('').any():raise RuntimeError('Current manual annotation has unresolved labels')
    t['paper_cell_type']=label
    return t

def update_metadata(a):
    t=resolved_manual()
    m=pd.read_csv(CELL_MAP,dtype={'hf_subcluster':str,'hf_source_cluster':str})
    m['key']=m.sample_id.astype(str)+':'+m.cell_id.astype(str)
    if m.key.duplicated().any():raise RuntimeError('Duplicate sample/barcode in Seurat cell map')
    if not a.obs_names.is_unique:raise RuntimeError('Duplicate velocity cell IDs')
    m=m.set_index('key')
    labels=t.set_index('hf_subcluster').paper_cell_type
    m['paper_cell_type']=m.hf_subcluster.map(labels)
    if m.paper_cell_type.isna().any():raise RuntimeError('Manual table misses subclusters')
    core=m[~m.paper_cell_type.isin(['unknow','SG'])]
    if set(a.obs_names)!=set(core.index):
        raise RuntimeError('Latest annotation changes core cell membership; do not reuse the frozen fit')
    current=m.loc[a.obs_names].copy()
    for col in ['sample_id','condition']:
        if not np.array_equal(a.obs[col].astype(str),current[col].astype(str)):
            raise RuntimeError('Velocity/Seurat metadata mismatch: '+col)
    extra=set(current.paper_cell_type)-set(ORDER)
    if extra:raise RuntimeError('Update explicit plot order/palette for new cell types: '+str(extra))
    old=a.obs.velocity_annotation.astype(str).copy()
    a.obs['velocity_annotation_legacy']=old.to_numpy()
    for col in ['velocity_annotation','hf_subtype_label','hf_lineage_final']:
        a.obs[col]=pd.Categorical(current.paper_cell_type.to_numpy(),categories=ORDER,ordered=True)
    for col in ['hf_subcluster','hf_source_cluster']:
        a.obs[col]=current[col].astype(str).to_numpy()
    primary=pd.read_csv(PRIMARY,dtype={'cluster':str}).set_index('cluster')
    a.obs['hf_source_label']=current.hf_source_cluster.map(primary.hf_reference_like_final).to_numpy()
    if a.obs.hf_source_label.isna().any():raise RuntimeError('Unmatched primary source labels')
    for col in ['hf_reference_like_final','celltype_major_final','celltype_sub_final',
                'celltype_fine_final','final_celltype_label']:
        if col in primary.columns:
            if col in a.obs:a.obs[col+'_legacy']=a.obs[col].astype(str).to_numpy()
            a.obs[col]=current.hf_source_cluster.map(primary[col]).to_numpy()
    a.uns['velocity_annotation_colors']=[PALETTE[k] for k in ORDER]
    a.uns['hf_subtype_label_colors']=[PALETTE[k] for k in ORDER]
    if 'included_velocity_annotations' in a.uns:
        a.uns['included_velocity_annotations_legacy']=a.uns['included_velocity_annotations'].copy()
    a.uns['included_velocity_annotations']=ORDER
    # Frozen analysis parameters remain a record of the original fit. The new
    # label set is recorded separately rather than pretending it was refitted.
    mapping=current[['cell_id','sample_id','hf_subcluster','paper_cell_type','hf_source_cluster']].copy()
    mapping.insert(0,'velocity_cell_id',a.obs_names)
    mapping['previous_velocity_annotation']=old.to_numpy()
    mapping['current_primary_label']=a.obs.hf_source_label.to_numpy()
    mapping.to_csv(TABLES/'cell_annotation_mapping.csv',index=False)
    cross=mapping.groupby(['previous_velocity_annotation','paper_cell_type'],observed=True).size().reset_index(name='n_cells')
    cross.to_csv(SOURCE/'03_old_velocity_to_current_annotation.csv',index=False)
    # Verify existing embedding against the locally saved Seurat export.
    u=pd.read_csv(UMAP,sep='\t').set_index('seurat_cell_id')
    if not u.index.is_unique:raise RuntimeError('Duplicate barcode in saved UMAP export')
    expected=u.loc[current.cell_id,['HFUMAP_1','HFUMAP_2']].to_numpy()
    if not np.allclose(expected,a.obsm['X_umap'],atol=1e-6,rtol=1e-6):
        raise RuntimeError('Frozen velocity UMAP does not match the saved Seurat coordinates')
    return mapping

def archive_before(path):
    if path.exists():
        dest=HISTORY/'before'/path.relative_to(ROOT)
        dest.parent.mkdir(parents=True,exist_ok=True)
        if not dest.exists():shutil.copy2(path,dest)

def save(stem,width=150,height=120):
    fig=plt.gcf();fig.set_size_inches(width/25.4,height/25.4)
    if len(fig.axes)==1 and fig.axes[0].get_legend() is not None:
        fig.subplots_adjust(left=.025,right=.76,bottom=.025,top=.93)
    # Scatter layers only are rasterized; axes, text, arrows and guides stay vector.
    for ax in fig.axes:
        for collection in ax.collections:
            if isinstance(collection,(PathCollection,QuadMesh)):collection.set_rasterized(True)
        for text in list(ax.texts):
            text.set_fontsize(7)
            if text.get_path_effects():
                # A stroked Matplotlib Text is otherwise exported as outlines.
                # Keep the white halo below, and an ordinary editable Text above.
                halo=copy.copy(text)
                ax.add_artist(halo)
                text.set_path_effects([])
                text.set_zorder(halo.get_zorder()+.1)
        ax.title.set_fontsize(8)
        ax.title.set_fontweight('bold')
        ax.tick_params(labelsize=6)
        if ax.get_legend() is not None:
            ax.get_legend().set_title('Cell type' if 'celltype' in stem or 'annotation' in stem else '')
            for text in ax.get_legend().get_texts():text.set_fontsize(6)
    for ext in ['pdf','png']:
        dest=FIG/(stem+'.'+ext);archive_before(dest)
        fig.savefig(dest,dpi=600,facecolor='white')
        if stem == 'T2_HF_dynamical_stream_celltype':
            main_dest=ROOT/'figures/Fig5/main'/dest.name
            main_dest.parent.mkdir(parents=True,exist_ok=True)
            archive_before(main_dest)
            shutil.copy2(dest,main_dest)
    plt.close(fig)
    print('EXPORTED',stem,flush=True)

def umap_corner_axes(ax):
    # Match the R publication helper: short arrows in the empty lower-left corner.
    x,y=.035,.055;dx,dy=.12,.12
    for end in [(x+dx,y),(x,y+dy)]:
        ax.annotate('',xy=end,xytext=(x,y),xycoords='axes fraction',
                    arrowprops=dict(arrowstyle='->',color='black',lw=.7),zorder=6)
    ax.text(x+dx/2,y-.018,'UMAP_1',transform=ax.transAxes,ha='center',va='top',fontsize=6)
    ax.text(x-.018,y+dy/2,'UMAP_2',transform=ax.transAxes,ha='right',va='center',rotation=90,fontsize=6)

def scatter(a,color,stem,title,cmap=None):
    fig,ax=plt.subplots(figsize=(175/25.4,120/25.4))
    kw=dict(adata=a,basis='umap',color=color,frameon=False,show=False,ax=ax,
            size=8,alpha=1,title=title,legend_loc='right margin')
    if color=='velocity_annotation':
        kw.update(legend_loc='on data',legend_fontsize=7,legend_fontweight='bold',legend_fontoutline=1.2)
    if color in ['root_cells','end_points','latent_time'] or color.endswith('_confidence'):
        kw.update(vmin=0,vmax=1)
    if color=='root_cells' and a.obs.root_cells.eq(0).all():kw['title']='Root-cell score (none detected)'
    if cmap:kw['color_map']=cmap
    sc.pl.embedding(**kw)
    umap_corner_axes(ax)
    if color=='velocity_annotation':fig.subplots_adjust(left=.03,right=.97,bottom=.04,top=.93)
    save(stem)

def stream(a,vkey,color,stem,title,cmap=None):
    if vkey+'_umap' not in a.obsm:raise RuntimeError('Missing frozen velocity embedding: '+vkey)
    fig,ax=plt.subplots(figsize=(175/25.4,120/25.4))
    kw=dict(adata=a,basis='umap',vkey=vkey,color=color,density=1.2,smooth=.8,
            min_mass=1,frameon=False,show=False,ax=ax,size=8,title=title,
            alpha=1,legend_loc='right margin',linewidth=.7,arrow_size=.8)
    if color=='velocity_annotation':
        kw.update(legend_loc='on data',legend_fontsize=7,legend_fontweight='bold',legend_fontoutline=1.2)
    if cmap:kw['cmap']=cmap
    scv.pl.velocity_embedding_stream(V=a.obsm[vkey+'_umap'], **kw)
    umap_corner_axes(ax)
    if color=='velocity_annotation':fig.subplots_adjust(left=.03,right=.97,bottom=.04,top=.93)
    save(stem)

def arrows(a,vkey,stem,title):
    fig,ax=plt.subplots(figsize=(175/25.4,120/25.4))
    scv.pl.velocity_embedding(a,basis='umap',vkey=vkey,color='velocity_annotation',
       arrow_size=1.5,arrow_length=3,frameon=False,show=False,ax=ax,
       size=8,alpha=1,title=title,legend_loc='on data',legend_fontsize=7,
       legend_fontweight='bold',legend_fontoutline=1.2)
    umap_corner_axes(ax)
    fig.subplots_adjust(left=.03,right=.97,bottom=.04,top=.93)
    save(stem)

def summaries(a):
    for name in ['stochastic_velocity','dynamical_velocity']:
        cols=['velocity_annotation','hf_subcluster','sample_id','condition',
              name+'_length',name+'_confidence','root_cells','end_points']
        if name.startswith('dynamical'):cols.append('latent_time')
        frame=a.obs[[c for c in cols if c in a.obs]].copy()
        frame.insert(0,'cell_id',a.obs_names)
        # Shared root/end columns in the final object are dynamical, not stochastic.
        if name.startswith('stochastic'):
            old=pd.read_csv(RESULT/'tables/T2_HF_stochastic_cell_metrics.tsv',sep='\t').set_index('cell_id')
            frame['root_cells']=old.loc[a.obs_names,'root_cells'].to_numpy()
            frame['end_points']=old.loc[a.obs_names,'end_points'].to_numpy()
        frame.to_csv(TABLES/(name+'_cell_metrics.csv'),index=False)
        numeric=[c for c in cols if c.endswith(('_length','_confidence')) or c in ['latent_time','root_cells','end_points']]
        group=frame.groupby('velocity_annotation',observed=True)[numeric].agg(['count','mean','median'])
        group.columns=['_'.join(x) for x in group.columns]
        group.to_csv(TABLES/(name+'_by_celltype.csv'))
    d=a.obs.groupby('velocity_annotation',observed=True).agg(
      n_cells=('sample_id','size'),confidence_median=('dynamical_velocity_confidence','median'),
      latent_time_median=('latent_time','median')).reset_index()
    archive_before(SOURCE/'01_current_celltype_velocity_summary.csv')
    d.to_csv(SOURCE/'01_current_celltype_velocity_summary.csv',index=False)

def plots(a):
    scatter(a,'velocity_annotation','T2_HF_core_raw_umap_velocity_annotation','HF cell types')
    scatter(a,'sample_id','T2_HF_core_raw_umap_sample_id','Samples')
    scatter(a,'condition','T2_HF_core_raw_umap_condition','Conditions')
    for mode in ['stochastic','dynamical']:
        v=mode+'_velocity'
        stream(a,v,'velocity_annotation','T2_HF_'+mode+'_stream_celltype',mode.capitalize()+' RNA velocity')
        arrows(a,v,'T2_HF_'+mode+'_arrows_celltype',mode.capitalize()+' RNA velocity')
        stem='T2_HF_stochastic_velocity_confidence' if mode=='stochastic' else 'T2_HF_dynamical_dynamical_velocity_confidence'
        scatter(a,v+'_confidence',stem,mode.capitalize()+' velocity confidence','viridis')
    for key,title in [('root_cells','Root-cell score'),('end_points','End-point score'),('latent_time','Latent time')]:
        scatter(a,key,'T2_HF_dynamical_'+key,title,'coolwarm' if key=='latent_time' else 'viridis')
    stream(a,'dynamical_velocity','latent_time','T2_HF_dynamical_stream_latent_time','Dynamical RNA velocity | latent time','coolwarm')
    requested=pd.read_csv(RESULT/'tables/T2_HF_requested_scatter_gene_match.tsv',sep='\t')
    genes=[x for x in requested.matched.dropna().astype(str) if x in a.var_names]
    scv.pl.scatter(a,basis='umap',color=genes,ncols=3,size=8,frameon=False,show=False)
    save('T2_HF_stochastic_selected_gene_expression',175,55*int(np.ceil(len(genes)/3)))
    heat=pd.read_csv(RESULT/'tables/T2_HF_top_fit_likelihood_genes_for_heatmap.tsv',sep='\t')
    heat.to_csv(TABLES/'heatmap_genes_frozen_top300.csv',index=False)
    scv.pl.heatmap(a,var_names=heat.gene.tolist(),sortby='latent_time',
                  col_color='velocity_annotation',n_convolve=100,show=False,
                  colorbar=True,figsize=(175/25.4,215/25.4))
    save('T2_HF_latent_time_top300_gene_heatmap',175,215)
    plot_phase_portraits(a)


def plot_phase_portraits(a):
    phase=pd.read_csv(RESULT/'tables/T2_HF_phase_portrait_gene_match.tsv',sep='\t')
    phase_genes=phase.loc[phase.used_for_phase_portrait.astype(str).str.lower()=='true','matched_gene'].tolist()
    # Both have already fitted kinetics in the frozen object; no new fitting.
    for gene in ['Krt16','Barx2']:
        if gene in a.var_names and pd.notna(a.var.loc[gene,'fit_likelihood']):phase_genes.append(gene)
    for gene in dict.fromkeys(phase_genes):
        width, height = 175, 77
        scv.pl.velocity(a, var_names=[gene], vkey='dynamical_velocity',
                        color='velocity_annotation', show=False)
        fig = plt.gcf()
        fig.set_size_inches(width / 25.4, height / 25.4)
        axes = [ax for ax in fig.axes
                if getattr(ax, 'get_subplotspec', lambda: None)() is not None]
        if len(axes) != 3:
            raise RuntimeError(f'Expected three phase-portrait panels for {gene}')
        phase_ax, velocity_ax, expression_ax = axes
        phase_ax.get_subplotspec().get_gridspec().update(
            left=.10, right=.94, bottom=.16, top=.86, wspace=.38)
        phase_ax.set_box_aspect(.95)
        phase_ax.set_xlabel('Spliced')
        phase_ax.set_ylabel('Unspliced')
        for ax, title in [(velocity_ax, 'Dynamical velocity'), (expression_ax, 'Expression')]:
            ax.set_aspect('equal', adjustable='box')
            ax.set_title(title, pad=5)
        save('T2_HF_phase_portrait_' + gene, width, height)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inspect-only',action='store_true')
    parser.add_argument('--finish-layout',action='store_true',help='Refresh only scalar score plots and the rasterized heatmap')
    parser.add_argument('--metadata-only',action='store_true',help='Refresh metadata and summaries without redrawing')
    parser.add_argument('--phase-only', action='store_true',
                        help='Redraw only phase portraits from the current saved fit')
    parser.add_argument('--paper-figures', action='store_true',
                        help='Redraw phase portraits and the labeled main stream from the current saved fit')
    args=parser.parse_args()
    if args.phase_only or args.paper_figures:
        if not OUTPUT.is_file():
            raise FileNotFoundError(OUTPUT)
        a = ad.read_h5ad(OUTPUT)
        a.uns['velocity_annotation_colors'] = [
            PALETTE[label] for label in a.obs['velocity_annotation'].cat.categories]
        if args.paper_figures:
            stream(a, 'dynamical_velocity', 'velocity_annotation',
                   'T2_HF_dynamical_stream_celltype', 'Dynamical RNA velocity')
        plot_phase_portraits(a)
        return
    print('READING',INPUT,flush=True)
    a=ad.read_h5ad(INPUT)
    print('SHAPE',a.shape,'OBS',list(a.obs.columns),'OBSM',list(a.obsm.keys()),flush=True)
    if args.inspect_only:return
    before=fingerprints(a)
    mapping=update_metadata(a)
    assert fingerprints(a)==before,'Numerical arrays changed while updating annotation'
    summaries(a)
    if args.metadata_only:
        pass
    elif args.finish_layout:
        for key,title in [('root_cells','Root-cell score'),('end_points','End-point score'),('latent_time','Latent time'),
                          ('dynamical_velocity_confidence','Dynamical velocity confidence'),
                          ('stochastic_velocity_confidence','Stochastic velocity confidence')]:
            if key=='dynamical_velocity_confidence':stem='T2_HF_dynamical_dynamical_velocity_confidence'
            elif key=='stochastic_velocity_confidence':stem='T2_HF_stochastic_velocity_confidence'
            else:stem='T2_HF_dynamical_'+key
            scatter(a,key,stem,title,'coolwarm' if key=='latent_time' else 'viridis')
        heat=pd.read_csv(RESULT/'tables/T2_HF_top_fit_likelihood_genes_for_heatmap.tsv',sep='\t')
        scv.pl.heatmap(a,var_names=heat.gene.tolist(),sortby='latent_time',col_color='velocity_annotation',
                      n_convolve=100,show=False,colorbar=True,figsize=(175/25.4,215/25.4))
        save('T2_HF_latent_time_top300_gene_heatmap',175,215)
    else:
        plots(a)
    after=fingerprints(a)
    changed={k:(v,after.get(k)) for k,v in before.items() if after.get(k)!=v}
    if changed:raise RuntimeError('Plotting changed frozen numerical arrays: '+str(changed))
    for name in ['X_umap','stochastic_velocity_umap','dynamical_velocity_umap']:
        if name not in a.obsm:raise RuntimeError('Missing saved embedding '+name)
    archive_before(OUTPUT)
    a.uns['paper_annotation_refresh']={'manual_csv':str(MANUAL),'manual_sha256':hashlib.sha256(MANUAL.read_bytes()).hexdigest(),
       'velocity_recomputed':False,'annotation_only':True,'excluded_labels':['unknow','SG']}
    a.write_h5ad(OUTPUT,compression='gzip')
    audit={'status':'complete','n_cells':a.n_obs,'n_genes':a.n_vars,
       'celltypes':a.obs.velocity_annotation.value_counts().to_dict(),
       'input':str(INPUT),'output':str(OUTPUT),'manual_csv':str(MANUAL),
       'metadata_mapping':str(CELL_MAP),'coordinates_checked_against':str(UMAP),
       'numerical_fingerprints_before':before,'numerical_fingerprints_after':after,
       'frozen_numeric_arrays_unchanged':not changed,'refit_performed':False,
       'palette_file':str(PALETTE_FILE),'celltype_palette':{k:PALETTE[k] for k in ORDER},
       'celltype_labels':'on data',
       'root_scores_still_all_zero':bool(a.obs.root_cells.eq(0).all()),
       'versions':{p:version.version(p) for p in ['anndata','numpy','pandas','scipy','matplotlib','scvelo','scanpy']}}
    (TABLES/'run_summary.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf8')
    print('COMPLETE',json.dumps(audit['celltypes']),flush=True)

if __name__=='__main__':main()

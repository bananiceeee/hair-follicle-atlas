"""Summarize frozen metrics with current labels. No model fitting or pseudotime recomputation."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

A=Path('D:/Desktop/water/AROH_thesis_archive')
R=A/'results/mouse_T2/velocity'; T=R/'tables'
O=A/'figures/Fig5/source_data/velocity';O.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(T/'T2_HF_dynamical_cell_metrics.tsv',sep='\t')
s=pd.read_csv(T/'T2_HF_stochastic_cell_metrics.tsv',sep='\t')
g=pd.read_csv(T/'T2_HF_dynamical_gene_fit_parameters.tsv',sep='\t')
m=pd.read_csv(A/'results/annotation_review_2026-11-08/02_mouse_secondary_metadata_snapshot.csv')
m=m.rename(columns={'cell_id':'seurat_cell_id'})
d['seurat_cell_id']=d.cell_id.str.replace(r'^[^:]+:','',regex=True)
z=d.merge(m[['seurat_cell_id','sample_id','hf_subcluster','hf_subtype_label']],
          on=['seurat_cell_id','sample_id'],how='left',validate='one_to_one')
assert len(z)==5645 and not z.hf_subtype_label.isna().any()
expected=m[~m.hf_subtype_label.isin(['unknow','SG'])]
assert set(zip(z.seurat_cell_id,z.sample_id))==set(zip(expected.seurat_cell_id,expected.sample_id))
z.to_csv(R/'review_cell_metrics_current_annotation.csv',index=False)
by_type=z.groupby('hf_subtype_label').agg(
    n_cells=('cell_id','size'),confidence_median=('dynamical_velocity_confidence','median'),
    latent_time_median=('latent_time','median'),latent_time_q25=('latent_time',lambda x:x.quantile(.25)),
    latent_time_q75=('latent_time',lambda x:x.quantile(.75)),
    end_point_median=('end_points','median')).reset_index()
by_type.to_csv(O/'01_current_celltype_velocity_summary.csv',index=False)
by_sample=z.groupby(['hf_subtype_label','sample_id','condition','replicate']).agg(
    n_cells=('cell_id','size'),confidence_median=('dynamical_velocity_confidence','median'),
    latent_time_median=('latent_time','median'),end_point_median=('end_points','median')).reset_index()
by_sample.to_csv(O/'02_current_celltype_sample_velocity_summary.csv',index=False)
cross=z.groupby(['velocity_annotation','hf_subcluster','hf_subtype_label']).size().reset_index(name='n_cells')
cross.to_csv(O/'03_old_velocity_to_current_annotation.csv',index=False)
q=['Lef1','Barx2','Krt16','Gata3','Sfrp1','S100a8','Il11ra1','Sostdc1','Krt6a','Krt79']
candidate=pd.DataFrame({'requested_gene':q})
candidate['key']=candidate.requested_gene.str.upper();gg=g.copy();gg['key']=gg.gene.str.upper()
candidate=candidate.merge(gg,on='key',how='left').drop(columns='key')
candidate.to_csv(O/'04_candidate_gene_dynamical_fit.csv',index=False)
models=d.merge(s,on='cell_id',suffixes=('_dyn','_sto'),validate='one_to_one')
stats=dict(n_cells=5645,n_current_celltypes=int(z.hf_subtype_label.nunique()),n_samples=int(z.sample_id.nunique()),
    metadata_unmatched=0,all_expected_core_cells_matched=True,
    original_HF_cells=6026,excluded_unknown=266,excluded_SG=115,
    root_scores_all_zero=bool(d.root_cells.eq(0).all()),
    dynamical_confidence_median=float(d.dynamical_velocity_confidence.median()),
    n_selected_genes=len(g),n_nonmissing_fit_likelihood=int(g.fit_likelihood.notna().sum()),
    n_fit_likelihood_ge_0p1=int(g.fit_likelihood.ge(.1).sum()),
    fit_likelihood_median=float(g.fit_likelihood.median()),
    endpoint_spearman=float(models.end_points_dyn.rank(method='average').corr(
        models.end_points_sto.rank(method='average'),method='pearson')),
    endpoint_gt_0p9_dynamical=d[d.end_points>=.9].velocity_annotation.value_counts().to_dict(),
    endpoint_gt_0p9_stochastic=s[s.end_points>=.9].velocity_annotation.value_counts().to_dict(),
    limitations=['No fitted model, velocity graph, embedding, or latent time was recomputed.',
                 'No single-cell P values or L/H speed comparisons are reported.',
                 'Model comparison uses saved endpoint scores, not a direct vector-angle comparison.',
                 'Original h5ad was copied intact, not loaded for matrix-level validation.'])
(O/'05_review_summary.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2),encoding='utf8')
print(by_type.round(3).to_string(index=False))
print(json.dumps(stats,ensure_ascii=False,indent=2))

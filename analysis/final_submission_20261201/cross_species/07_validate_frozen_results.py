from pathlib import Path
from csv import DictReader,DictWriter
from collections import Counter
from openpyxl import load_workbook
import hashlib,json,math
a=Path('D:/Desktop/water/AROH_thesis_archive')
p=a/'cross_species_orthology_2026-12-01'
def read(path):
 with path.open(encoding='utf8',newline='') as f:return list(DictReader(f))
def tab(name):return read(p/'tables'/f'{name}.csv')
fp=json.loads((p/'logs/input_fingerprints.json').read_text(encoding='utf-8'))
for name,expected in fp.items():
 with Path(name).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected['sha256'],name
wb=load_workbook(a/'tables/Supplementary_Table_3_Mouse_single_cell.xlsx',read_only=True,data_only=True)
def sheet(name):
 it=iter(wb[name].values); h=next(it);return [dict(zip(h,r)) for r in it if r[0] is not None]
assert sheet('Augur')[0]['cell_type']=='ORS B2'
de=read(a/'results/mouse_T2/analysis/05b_pseudobulk_DESeq2_HF_subtypes/05b_pseudobulk_HF_all_DESeq2_results_M_vs_X.csv')
frozen={(x['celltype'],x['gene']):x for x in de if x['padj'] not in ('','NA') and float(x['padj'])<.05 and abs(float(x['log2FoldChange']))>=.5}
paired={(x['cell_type'],x['gene']):x for x in sheet('Paired_DEG')}
assert set(paired)==set(frozen)
for k,v in paired.items():assert math.isclose(v['log2FC_H_vs_L'],float(frozen[k]['log2FoldChange']),rel_tol=1e-7,abs_tol=1e-7)
subtype=Counter()
for x in sheet('Secondary_annotation'):subtype[x['cell_type']]+=x['n_cells']
summary=tab('mouse_subtype_module_summary')
for n in ['50','100']:
 seen={x['cell_type']:int(x['n_cells']) for x in summary if x['top_n']==n and x['prefix']=='ATP6V1B1_All'}
 assert seen==subtype,(seen,subtype)
g=tab('GSEA_fgseaMultilevel_all'); audit=tab('GSEA_rank_universe_audit')
for size in ['50','100']:
 tested=sorted((x for x in g if x['top_n']==size and x['status']=='tested'),key=lambda x:float(x['p_value']))
 m=len(tested); running=1
 for k,x in reversed(list(enumerate(tested,1))):
  running=min(running,float(x['p_value'])*m/k)
  assert math.isclose(running,float(x['FDR_global']),abs_tol=1e-12)
 for x in g:
  if x['top_n']==size and x['status']=='below_minSize_15':
   assert int(x['effective_members'])<15 and not x['p_value'] and not x['NES']
 for x in tested:
  assert all(v['one_to_one_ranked']==x['ranked_genes'] for v in audit if v['cell_type']==x['cell_type'])
for x in g:
 if x['FDR_global'] and float(x['FDR_global'])<.05:
  l=x['leading_edge'].split(';'); s=[n for n in l if (x['cell_type'],n) in frozen]
  print('SIGNIFICANT',x['top_n'],x['gene_set'],x['cell_type'],'ES',x['ES'],'P',x['p_value'],'leading',len(l),'knownDEG',s)
print('Universe sizes:',len(tab('ensembl115_one_to_one_gene_space')),Counter(x['orthology_confidence'] for x in tab('ensembl115_one_to_one_gene_space')))
print('Verified: source checksums, workbook DEGs and counts, FDR families, and non-testable records.')


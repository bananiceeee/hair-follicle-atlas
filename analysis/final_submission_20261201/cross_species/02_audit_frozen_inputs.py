from pathlib import Path
from collections import Counter
from csv import DictReader,DictWriter
from openpyxl import load_workbook
import hashlib, re, json
root=Path('D:/Desktop/water')
p=root/'AROH_thesis_archive'
o=p/'cross_species_orthology_2026-12-01'
def read(file,delim=','):
    with file.open(encoding='utf-8-sig',newline='') as f:return list(DictReader(f,delimiter=delim))
def write(file,rows):
    with file.open('w',encoding='utf-8',newline='') as f:
        w=DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
sets=p/'inputs/projection/gene_sets'
wb=p/'tables/Supplementary_Table_1_Public_programs.xlsx'
s=load_workbook(wb,read_only=True,data_only=True)['Gene_members']
rows=iter(s.values)
head=next(rows)
members=[dict(zip(head,row)) for row in rows if row[0] is not None]
histdir=root/'02.progress/02.projection_to_scRNA_AddModuleScore_clean/05.mouse_T2_HF_related_supplement/results'
historical=read(histdir/'mouse_T2_HF_related_gene_mapping_full.csv')
goatdir=root/'02.progress/02.projection_to_scRNA_AddModuleScore_clean/01.goat_skin/results'
goat=read(goatdir/'goat_skin_gene_mapping_full.csv')
old=root/'02.progress/02.projection_to_scRNA_AddModuleScore_260630'
old_manifest=read(old/'00.manifest/selected_program_manifest.csv')
inventory=[]; membership=[]
for f in sorted(sets.glob('*.tsv')):
    program=f.stem
    top=int(re.search(r'_top(\d+)',program)[1])
    official=read(f,'\t')
    expected=[x['gene'] for x in sorted(official,key=lambda x:int(x['rank']))]
    w=sorted([x for x in members if x['gene_set_id']==program and x['top_n']==top],key=lambda x:x['rank'])
    assert len(w)==top and expected==[x['input_gene'] for x in w],program
    inventory.append((f,digest(f)))
    q=sorted([x for x in historical if x['program_id']==program],key=lambda x:int(x['query_rank']))
    gg=sorted([x for x in goat if x['program_id']==program],key=lambda x:int(x['query_rank']))
    assert [x['query_gene'] for x in gg]==expected,program
    matches=Counter(x['match_type'] for x in q)
    membership.append({'program_id':program,'top_n':top,'matches_final_table':True,
       'matches_frozen_goat_scoring':True,'history_clean_same_ranked_members':expected==[x['query_gene'] for x in q],
       'history_clean_exact':matches['exact'],'history_clean_case_insensitive':matches['case_insensitive'],
       'history_clean_absent':matches['missing'],'history_260630_manifest_has_program':any(x['program_id']==program for x in old_manifest),
       'gene_set_file':str(f),'sha256':digest(f)})
write(o/'tables/frozen_set_history_audit.csv',membership)
old_match=Counter(x['match_type'] for x in historical)
print('Frozen blocks:',len(membership),'member rows:',len(members),'historical clean same:',sum(x['history_clean_same_ranked_members'] for x in membership))
print('Historical clean symbol match types:',dict(old_match))
print('260630 output subdirectories:',[x.name for x in old.iterdir() if x.is_dir()])
rr=p/'results/mouse_T2/analysis/05b_pseudobulk_DESeq2_HF_subtypes/05b_pseudobulk_HF_all_DESeq2_results_M_vs_X.csv'
rr0=root/'01.data/internal/t2_sc_data_ref_mm39/results/05b_pseudobulk_DESeq2_HF_subtypes/05b_pseudobulk_HF_all_DESeq2_results_M_vs_X.csv'
rows=read(rr)
print('DE rows:',dict(Counter(x['celltype'] for x in rows)), 'same copies:',digest(rr0)==digest(rr))
registry=(o/'inputs/registry.xml').read_text(encoding='utf-8')
assert 'ensembl_mart_115' in registry
bio=read(o/'inputs/ensembl115_goat_mouse_biomart.tsv','\t')
print('BioMart:',len(bio),dict(Counter(x['Mouse homology type'] for x in bio)))
meta={str(f):{'sha256':digest(f),'bytes':f.stat().st_size} for f in [wb,rr,rr0,
 p/'tables/Supplementary_Table_2_Goat_projection.xlsx',p/'tables/Supplementary_Table_3_Mouse_single_cell.xlsx',
 p/'main_中文.docx',root/'01.data/internal/t2_sc_data_ref_mm39/rds/04c_T2_HF_related_annotated.rds',
 histdir.parent/'rds/mouse_T2_HF_related_with_AddModuleScore.rds',o/'inputs/ensembl115_goat_mouse_biomart.tsv',o/'inputs/registry.xml']}
(o/'logs/input_fingerprints.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding='utf-8')

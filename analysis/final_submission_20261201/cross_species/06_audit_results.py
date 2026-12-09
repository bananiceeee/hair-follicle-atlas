from pathlib import Path
from csv import DictReader
from collections import Counter,defaultdict
from PIL import Image,ImageDraw
import pypdfium2 as pdf
import statistics as s
import numpy as np
p=Path('D:/Desktop/water/AROH_thesis_archive/cross_species_orthology_2026-12-01')
def read(n):
 with (p/'tables'/f'{n}.csv').open(encoding='utf8',newline='') as f:return list(DictReader(f))
print('Mapping exclusions top50',Counter(x['reason'] for x in read('gene_set_member_orthology') if x['top_n']=='50'))
g=read('GSEA_fgseaMultilevel_all')
for n in ('50','100'):
 print('non tests',n,Counter(x['gene_set'] for x in g if x['top_n']==n and x['status']!='tested'))
 for x in g:
  if x['top_n']==n and x['cell_type'] in ('ORS B1','ORS B2') and (x['prefix']=='ATP6V1B1_All' or n=='50'):
   print(x['cell_type'],x['prefix'],x['effective_members'],x['NES'],x['p_value'],x['FDR_global'])
d=read('GSEA_top50_top100_stability'); j=[x for x in d if x['same_direction'] in ['TRUE','FALSE']]
print('shared valid',len(j),'same direction',sum(x['same_direction']=='TRUE' for x in j),'Pearson',s.correlation([float(x['NES_top50']) for x in j],[float(x['NES_top100']) for x in j]), 'BH common',sum(x['both_FDR_lt_0_05']=='TRUE' for x in j))
score=read('mouse_subtype_module_summary')
for n in ('50','100'):
 print('ATP6V1B1 mouse pooled ranking', n,[(x['cell_type'],round(float(x['mean']),4),x['n_cells']) for x in sorted([x for x in score if x['prefix']=='ATP6V1B1_All' and x['top_n']==n],key=lambda x:-float(x['mean']))])
sam=read('mouse_sample_subtype_module_summary')
hits=[x for x in sam if x['top_n']=='50' and x['prefix']=='ATP6V1B1_All']
print('low coverage',[(x['cell_type'],x['sample'],x['n_cells']) for x in hits if x['coverage']!='at_least_10_cells'])
for name in ('ORS B1','ORS B2'):
 for n in ('50','100'):
  rows={x['sample']:x for x in sam if x['top_n']==n and x['prefix']=='ATP6V1B1_All' and x['cell_type']==name}
  print('ATP6V1B1 sample means',name,n,[(i,round(float(rows[f'L{i}']['mean']),4),round(float(rows[f'H{i}']['mean']),4),round(float(rows[f'H{i}']['mean'])-float(rows[f'L{i}']['mean']),4)) for i in (1,2,3)])
m=read('gene_set_member_orthology')
print('candidates in mouse mapping',[{k:x[k] for k in ('top_n','gene_set','mouse_symbol','status')} for x in m if x['mouse_symbol'] in ('Il11ra1','Nr4a1') and x['status']=='one_to_one'])
print('historical clean by matching status among adopted sets', {k:sum(int(x[k]) for x in read('frozen_set_history_audit')) for k in ('history_clean_exact','history_clean_case_insensitive','history_clean_absent')})
files=sorted((p/'figures').glob('*.pdf'))
assert len(files)==10
thumb=Image.new('RGB',(1200,330*((len(files)+2)//3)),'#eeeeee')
for i,f in enumerate(files):
 doc=pdf.PdfDocument(f);assert len(doc)==1
 page=doc[0];text=page.get_textpage().get_text_range()
 if 'distributions' in f.name:assert text.count('genes)')==7,(f.name,text)
 im=page.render(scale=1).to_pil().convert('RGB');im.thumbnail((386,294))
 x=i%3*400;y=i//3*330
 ImageDraw.Draw(thumb).text((x+7,y+5),f.stem,fill='black');thumb.paste(im,(x+7,y+25))
 if f.stem in ('GSEA_top50_NES_heatmap','GSEA_top50_selected_enrichment_curves','mouse_top50_mean_score_heatmap'):
  page.render(scale=1.3).to_pil().save(p/'logs'/f'{f.stem}_review.png')
thumb.save(p/'logs/figure_review.png')

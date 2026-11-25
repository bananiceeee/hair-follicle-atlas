"""Summarize existing audit tables; no analysis objects or annotations are changed."""
from pathlib import Path
import csv, collections, json, shutil

ROOT=Path('D:/Desktop/water')
ARC=ROOT/'AROH_thesis_archive'
OUT=ARC/'results/annotation_review_2026-11-08'
def read(path):
    return list(csv.DictReader(Path(path).open(encoding='utf-8-sig', newline='')))
def write(path,rows):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

pan=read(OUT/'01_all_panel_definitions.csv')
avail=read(OUT/'05_marker_availability_all_datasets.csv')
lookup={(r['dataset'],r['marker_query']):r for r in avail}
summary=[]
catalog=['# 三次注释完整panel与正文panel逐项清单','',
         '2026-11-08。以下是实际脚本定义，不是按文献重新编造的列表。空panel（例如小鼠初次Mixed）没有专属marker。',
         '正式注释应依据原cluster的完整panel、de novo markers及上下文；正文精选panel用于展示与复核，不能替代完整证据。',
         '未匹配到基因不等于检出率为零。小鼠按大小写/标点规范化匹配；山羊主图脚本使用对象内精确symbol匹配。','']
for ds,role in dict.fromkeys((r['dataset'],r['role']) for r in pan):
    rows=[dict(r) for r in pan if r['dataset']==ds and r['role']==role]
    groups=collections.defaultdict(list)
    for r in rows:
        a=lookup.get((ds,r['marker_query'].upper()),{})
        r['matched_gene']=a.get('matched_gene','')
        r['present']=a.get('present','FALSE')
        groups[r['marker_group']].append(r)
    write(OUT/'panels'/f'{ds}_{role}.csv',rows)
    queries={r['marker_query'].upper() for r in rows}
    matched={r['matched_gene'] for r in rows if r['present']=='TRUE'}
    summary.append(dict(dataset=ds,role=role,n_groups=len(groups),n_entries=len(rows),
                        n_unique_queries=len(queries),n_matched_unique_genes=len(matched)))
    catalog += [f'## {ds} / {role}','',f"脚本：`{rows[0]['source_script']}`；变量：`{rows[0]['panel_variable']}`。",'',
                f'{len(groups)}组；{len(rows)}个条目；{len(queries)}个不重复查询；当前对象匹配{len(matched)}个不重复基因。','',
                '| Panel组 | 脚本中的marker（未匹配者标†） |','|---|---|']
    for group,rs in groups.items():
        catalog.append('| '+group+' | '+', '.join(r['marker_query']+('†' if r['present']!='TRUE' else '') for r in rs)+' |')
    catalog+=['']
write(OUT/'06_panel_summary.csv',summary)
(OUT/'完整panel与主图marker逐项清单.md').write_text('\n'.join(catalog),encoding='utf8')

sources={
 'goat':ROOT/'01.data/public/SingleCell_Skin/results/annotation_custom/03b_GSE182474_custom_annotation_template.csv',
 'mouse_primary':ROOT/'01.data/internal/t2_sc_data_ref_mm39/results/03_T2_annotation_template.csv',
 'mouse_secondary':ROOT/'01.data/internal/t2_sc_data_ref_mm39/results/04b_HF_secondary_annotation/04b_HF_annotation_template.csv'}
source_summary=[]
for ds,p in sources.items():
    target=OUT/'annotation_tables_original'/p.name; target.parent.mkdir(exist_ok=True)
    shutil.copy2(p,target)
    rows=read(p)
    source_summary.append(dict(dataset=ds,original_table=str(p),audit_snapshot=str(target),
      rows=len(rows),last_modified=p.stat().st_mtime))
write(OUT/'07_annotation_table_sources.csv',source_summary)

# These are recommendations for review, never silently applied to metadata.
goat={
 '0':('IRS','保留','KRT25/KRT27/TCHH支持IRS；KRT71不在当前symbol表，不能把缺失当阴性。'),
 '1':('Suprabasal IFE','保留','表皮分化marker组合支持。'),
 '2':('Basal IFE','保留','KRT5/KRT14/COL17A1/TP63组合。'),
 '3':('KRT19+ ORS-like','加限定','SOX9/KRT19及SFRP1等支持；保留导管/上部毛囊歧义，不直接叫CP。'),
 '4':('KRT79+ upper-HF-like','建议复核后更名','KRT79、BARX2、CST6支持上部/导管样上皮；单凭KRT79不能定CP。'),
 '5':('Basal IFE','保留','COL17A1高的基底状态。'),
 '6':('Cycling keratinocytes','建议降低解剖特异性','TOP2A/MKI67/BIRC5支持增殖；不足以单独证明matrix来源。'),
 '7':('CX','保留','KRT35/KRT36/HOXC13及hair-shaft markers支持。'),
 '8':('Cornifying KRT79+ keratinocytes','建议先单独展示核查','LOR/CDSN/CNFN/KLK5强，不宜与c4不加区分地合称ORS；上部毛囊vsIFE来源尚待核对。'),
 '9':('Endothelial','保留','PECAM1/PLVAP/CDH5等支持。'),
 '10':('T-cell-like','保留限定','IL7R/CD3D等支持，但不额外细分T细胞类型。'),
 '11':('Dermal fibroblasts','建议降低解剖特异性','COL1A1/DCN/LUM/PDGFRA强；收缩marker在少数细胞中，严格DS身份未被证明。'),
 '12':('Mast cells','保留','CPA3/FCER1A/MS4A2等支持。')}
primary={
 '0':('Basal IFE','保留hf_reference口径','旧fine列ORS-like与当前Basal标签不一致。'),
 '1':('Suprabasal IFE','修复旧metadata层级','旧Mesenchymal/DS-like不符Krt1/Krt10及de novo markers。'),
 '2':('Suprabasal IFE','修复旧metadata层级','旧Pericytes不符当前表达。'),
 '3':('Suprabasal IFE','保留','含分化/角化状态；保留全皮粗粒度。'),
 '4':('Cycling basal IFE','修复旧metadata层级','Top2a/Cenpf及basal marker支持；旧DS-like错误。'),
 '5':('uHF/CP-like','建议扩大粗分类','二次注释分出uHF和uCP；不直接整体改uHF。'),
 '6':('Immune','保留粗分类','Ptprc/免疫marker支持。'),
 '7':('ORS-like','保留限定','二次注释以ORS B1为主。'),
 '8':('ORS-like','保留限定','二次注释以ORS B2为主，具体参考对应仍需限定。'),
 '9':('Terminal IFE','保留','Flg及终末分化marker支持。'),
 '10':('uHF/CP-like','建议扩大粗分类','二次注释以mCP为主，不支持整体改uHF。'),
 '11':('Immune','保留粗分类','C1q/髓系marker支持。'),
 '12':('S100a8+ activated keratinocytes','建议由Mixed单列','Krt6a/Krt6b/S100a8/S100a9强；CP身份需额外证据。'),
 '13':('Fibroblasts','修复旧metadata层级','Col1a1/Dcn/Pdgfra及de novo fibroblast markers；旧Melanocytes不符。'),
 '14':('Unresolved','保留未定','不能仅凭旧Mixed标签直接叫CP；二次注释也未解决。'),
 '15':('IRS/CX','保留','内层角蛋白组合支持。'),
 '16':('HFSC-like ORS','保留限定','Sox9/Lhx2/Cd34/Lgr5等组合支持。'),
 '17':('Immune','保留粗分类','T/淋巴相关marker支持。'),
 '18':('Immune','修复旧metadata层级','Ptprc高且cycling；旧fine列TAC不能使用。')}
secondary={
 '0':('ORS-like 1 (current ORS B1)','参考对应需限定','Il11ra1+；Gnmt/Scrg1/Edn2并不构成该群清晰特异组合，不能声称精确复现文献B1。'),
 '1':('Krt79+ uHF-like','暂保留上部毛囊限定','Krt79/Sostdc1；与s5同大类但终末分化程度不同。'),
 '2':('Cst6+ uCP-like','有文献对应支持但需限定','Krt79/Cst6/Apoe组合；宜看实际Apoe表达和参考图。'),
 '3':('ORS-like 2 (current ORS B2)','参考对应需限定','Edn2/Tagln/Gnmt检出弱；支持独立ORS-like群不等于已证实文献B2身份。'),
 '4':('Wfdc18+ mCP-like','参考对应需限定','Krt6a/Wfdc18；Wfdc18检出15%，跨样本及替代身份需保留。'),
 '5':('Cornifying Krt79+ uHF-like','状态可记录','Krt79及Flg/Cnfn高于s1；不强制拆分现有uHF组，仅作状态注释。'),
 '6':('S100a8+ activated keratinocytes','建议不单凭状态marker定CP','Krt6a/Krt6b/S100a8/S100a9；需要CP身份marker支持。'),
 '7':('HFSC-like ORS','建议避免混称ORS SB/HFSC','Cd34/Lgr5/Lhx2/Sox9支持干细胞样ORS；Pthlh较弱，不能仅凭Barx2称ORS SB。'),
 '8':('IRS/CX','保留','IRS和CX marker共存；不因主图想简化而强拆。'),
 '9':('Unresolved','仅修正拼写','unknow不是证据性标签；不自动归入CP。'),
 '10':('SG-like','保留/可用SG','Elovl3/Mc5r/Pparg/Plin2组合支持。')}
recommend=[]
for ds,mapping,cluster,label in [('goat',goat,'seurat_clusters','cell_type'),
    ('mouse_primary',primary,'seurat_clusters','hf_reference_like_final'),
    ('mouse_secondary',secondary,'hf_subcluster','hf_subtype_label')]:
    cells=read(OUT/f'02_{ds}_metadata_snapshot.csv')
    count=collections.Counter(r[cluster] for r in cells)
    labels={r[cluster]:r[label] for r in cells}
    for cl,(new,status,note) in mapping.items():
        recommend.append(dict(dataset=ds,cluster=cl,n_cells=count[cl],current_label=labels[cl],
          recommended_label_for_review=new,status=status,reason=note,applied_to_RDS='FALSE'))
for row in recommend:
    row['recommended_label_for_review']=row['current_label']
    row['status']='按作者决定保留现有名称；仅修正明确metadata/匹配错误及漏画'
write(OUT/'08_annotation_decisions_current_names.csv',recommend)

# Proposed diagnostic figures are cluster-based, deliberately independent of
# proposed cell names. These panels do not overwrite the adopted main panels.
diagnostic={
 'goat':{
  'Basal / ORS':['KRT5','KRT14','TP63','COL17A1','SOX9','KRT19'],
  'Upper HF / CP':['KRT79','BARX2','CST6','SOSTDC1','GATA6','KRT6A'],
  'Cornification':['LOR','CDSN','CNFN','KLK5','KLK14'],
  'Cycling / inner HF':['TOP2A','MKI67','BIRC5','GATA3','KRT25','TCHH','KRT35','KRT36','HOXC13'],
  'Dermal / vascular':['COL1A1','DCN','PDGFRA','ACTA2','TAGLN','RGS5','PECAM1','PLVAP'],
  'Immune':['PTPRC','CD3D','IL7R','CPA3','FCER1A']},
 'mouse_primary':{
  'IFE / basal':['KRT1','KRT10','KRTDAP','KRT5','KRT14','COL17A1','FLG','CNFN'],
  'ORS / HFSC':['SOX9','LHX2','IL11RA1','CD34','LGR5'],
  'Upper HF / CP':['KRT79','SOSTDC1','GATA6','CST6','KRT6A','WFDC18','BARX2'],
  'Activation / cycling':['S100A8','S100A9','KRT6B','TOP2A','CENPF'],
  'Inner HF':['GATA3','KRT25','KRT71','TCHH','KRT35','KRT36'],
  'Dermal / immune':['COL1A1','DCN','PDGFRA','PTPRC','TYROBP','LST1']},
 'mouse_secondary':{
  'ORS / basal':['KRT5','KRT14','IL11RA1','SFRP1','GNMT','SCRG1','EDN2','TAGLN'],
  'HFSC / ORS SB':['SOX9','CD34','LHX2','LGR5','BARX2','PTHLH'],
  'CP / upper HF':['KRT6A','WFDC18','APOE','CST6','KRT79','SOSTDC1','GATA6'],
  'Activation / cornification':['S100A8','S100A9','KRT6B','FLG','CNFN'],
  'IRS / CX':['GATA3','KRT71','TCHH','KRT35','KRT36'],
  'SG':['ELOVL3','MC5R','PPARG','PLIN2']}}
diagnostic_rows=[]
for ds,groups in diagnostic.items():
    for gi,(group,genes) in enumerate(groups.items(),1):
        for mi,gene in enumerate(genes,1):
            match=lookup.get((ds,gene),{})
            diagnostic_rows.append(dict(dataset=ds,marker_group=group,group_order=gi,
              marker_order=mi,marker_query=gene,matched_gene=match.get('matched_gene',''),present=match.get('present','FALSE')))
write(OUT/'09_diagnostic_panel_for_review.csv',diagnostic_rows)
print(json.dumps(summary,ensure_ascii=False))

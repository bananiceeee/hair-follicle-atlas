"""Assemble two supplemental figure drafts, keeping source PDF vectors."""
from pathlib import Path
from io import BytesIO
import copy, json, subprocess, shutil
from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ARC=Path('D:/Desktop/water/AROH_thesis_archive')
MM=72/25.4
pdfmetrics.registerFont(TTFont('Arial-Bold','C:/Windows/Fonts/arialbd.ttf'))
specs=[
 ('FigS1','FigS1_goat_skin_QC_annotation_support',217,[
   ('A',ARC/'figures/Fig1/supplement/03_QC/03_QC_before_after_violin.pdf',8,82),
   ('B',ARC/'figures/Fig1/supplement/08_annotation_markers/03_marker_dotplot_main_by_cluster.pdf',102,100)]),
 ('FigS2','FigS2_gene_set_mapping_sensitivity',205,[
   ('A',ARC/'figures/Fig2/supplement/03_mapping_stability/A_gene_matching.pdf',8,75),
   ('B',ARC/'figures/Fig2/supplement/03_mapping_stability/B_top50_top100_mean_scores.pdf',95,105)])]
for figure,stem,height,panels in specs:
    dest=ARC/'figures'/figure/'main'; dest.mkdir(parents=True,exist_ok=True)
    sources=dest.parent/'source_data'; sources.mkdir(exist_ok=True)
    b=BytesIO(); c=canvas.Canvas(b,pagesize=(175*MM,height*MM))
    c.setFont('Arial-Bold',10)
    for letter,_,top,_ in panels: c.drawString(1.5*MM,(height-top+2)*MM,letter)
    c.showPage(); c.save()
    page=PdfReader(BytesIO(b.getvalue())).pages[0]
    manifest=[]
    for letter,path,top,panel_h in panels:
        src=copy.deepcopy(PdfReader(path).pages[0])
        scale=min(175*MM/float(src.mediabox.width),panel_h*MM/float(src.mediabox.height))
        x=(175*MM-float(src.mediabox.width)*scale)/2
        y=(height-top-panel_h)*MM+(panel_h*MM-float(src.mediabox.height)*scale)/2
        page.merge_transformed_page(src,Transformation().scale(scale).translate(x,y))
        manifest.append(dict(panel=letter,source_pdf=str(path),scale=scale))
    p=dest/(stem+'.pdf'); writer=PdfWriter(); writer.add_page(page)
    writer.add_metadata({'/Title':figure+' - supplemental figure draft; current annotation names retained'})
    writer.write(p)
    subprocess.run(['pdftoppm','-r','600','-singlefile','-png',str(p),str(p.with_suffix(''))],check=True,capture_output=True)
    preview_dir=ARC/'history/2026-11-08_annotation_review/previews'
    preview_dir.mkdir(parents=True,exist_ok=True)
    subprocess.run(['pdftoppm','-scale-to','1500','-singlefile','-png',str(p),str(preview_dir/(stem+'_preview'))],check=True,capture_output=True)
    (sources/'panel_sources.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
for name in ['11_S2_gene_matching_data.csv','12_S2_top50_top100_mean_scores.csv']:
    shutil.copy2(ARC/'figures/Fig2/source_data'/name,ARC/'figures/FigS2/source_data'/name)
shutil.copy2(ARC/'figures/Fig1/source_data/03_marker_dotplot_main_by_cluster_data.csv',
             ARC/'figures/FigS1/source_data/goat_main_markers_by_cluster_data.csv')
print('FigS1 and FigS2 PDF + 600 dpi PNG exported.')

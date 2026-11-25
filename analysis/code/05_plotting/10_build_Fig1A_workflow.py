"""Compose the Fig1A workflow from adopted assets. No analysis is run.

Run with the bundled Python (reportlab, pypdf, Pillow).
PDF retains vector text, connectors, network, and the original mini plots.
Dense score points reuse the existing 600 dpi raster layer, without recoloring.
SVG is an Illustrator-editable companion; its two mini plots are embedded PNGs.
"""
from pathlib import Path
from io import BytesIO
import base64
import copy
import json
import math
import shutil
import subprocess
from xml.sax.saxutils import escape

from PIL import Image
from pypdf import PdfReader, PdfWriter, Transformation, PageObject
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import ImageReader

ROOT = Path("D:/Desktop/water")
ARC = ROOT / "AROH_thesis_archive"
MAIN = ARC / "figures/Fig1/main"
EDIT = ARC / "history/2026-11-08_final_annotation_layout/Fig1A_vector_exports"
ASSETS = MAIN / "flow_assets"
WORK = ARC / "history/2026-11-07_Fig1A_layout"
SOURCE = Path("D:/Desktop/fig1Atest.pdf")
MM = 72 / 25.4
W, H = 175 * MM, 90 * MM
INK = "#202B38"
GRAY = "#607080"

for d in (MAIN, EDIT, WORK):
    d.mkdir(parents=True, exist_ok=True)
if not (WORK / SOURCE.name).exists():
    shutil.copy2(SOURCE, WORK / SOURCE.name)

for family, filename in [("Arial", "arial.ttf"), ("Arial-Bold", "arialbd.ttf"),
                         ("Arial-Italic", "ariali.ttf")]:
    pdfmetrics.registerFont(TTFont(family, "C:/Windows/Fonts/" + filename))

buf = BytesIO()
c = canvas.Canvas(buf, pagesize=(W, H))
c.setTitle("Figure 1A - Public bulk gene sets and goat skin single-cell localization")
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="175mm" height="90mm" viewBox="0 0 {W} {H}">',
       f'<rect width="{W}" height="{H}" fill="white"/>']

def text(x, y, value, size=7, bold=False, color=INK, italic=False, anchor="middle", rotate=0):
    """x,y in mm, y from top. Font sizes in final-layout points."""
    x, y = x * MM, y * MM
    font = "Arial-Bold" if bold else "Arial-Italic" if italic else "Arial"
    c.saveState()
    c.setFillColor(color)
    c.setFont(font, size)
    c.translate(x, H - y)
    c.rotate(-rotate)
    {"middle": c.drawCentredString, "start": c.drawString,
     "end": c.drawRightString}[anchor](0, 0, value)
    c.restoreState()
    svg.append(f'<text x="{x:.3f}" y="{y:.3f}" font-family="Arial" font-size="{size}" '
               f'font-weight="{"bold" if bold else "normal"}" '
               f'font-style="{"italic" if italic else "normal"}" '
               f'text-anchor="{anchor}" fill="{color}" '
               f'transform="rotate({rotate} {x:.3f} {y:.3f})">{escape(value)}</text>')

def line(points, color=GRAY, width=0.65, dashed=False, arrow=False):
    pts = [(x * MM, y * MM) for x, y in points]
    c.saveState()
    c.setStrokeColor(color)
    c.setFillColor(color)
    c.setLineWidth(width)
    if dashed:
        c.setDash(2.2, 1.6)
    p = c.beginPath()
    p.moveTo(pts[0][0], H - pts[0][1])
    for x, y in pts[1:]:
        p.lineTo(x, H - y)
    c.drawPath(p)
    c.restoreState()
    svg.append('<polyline points="' + ' '.join(f'{x:.3f},{y:.3f}' for x,y in pts) +
               f'" fill="none" stroke="{color}" stroke-width="{width}"' +
               (' stroke-dasharray="2.2 1.6"' if dashed else '') + '/>')
    if arrow:
        x0, y0 = points[-2]; x1, y1 = points[-1]
        theta = math.atan2(y1-y0, x1-x0)
        tip = [(x1,y1)]
        for a in (-0.45, 0.45):
            tip.append((x1-2*math.cos(theta+a), y1-2*math.sin(theta+a)))
        polygon(tip, color)

def polygon(pts, color):
    c.setFillColor(color)
    p = c.beginPath()
    p.moveTo(pts[0][0]*MM, H-pts[0][1]*MM)
    for x,y in pts[1:]: p.lineTo(x*MM,H-y*MM)
    p.close()
    c.drawPath(p, stroke=0, fill=1)
    svg.append('<polygon points="'+' '.join(f'{x*MM:.3f},{y*MM:.3f}' for x,y in pts)+f'" fill="{color}"/>')

def rect(x,y,w,h,color,radius=0):
    c.setFillColor(color)
    c.roundRect(x*MM,H-(y+h)*MM,w*MM,h*MM,radius*MM,stroke=0,fill=1)
    svg.append(f'<rect x="{x*MM:.3f}" y="{y*MM:.3f}" width="{w*MM:.3f}" '
               f'height="{h*MM:.3f}" rx="{radius*MM:.3f}" fill="{color}"/>')

def circle(x,y,r,color):
    c.setFillColor(color)
    c.circle(x*MM,H-y*MM,r*MM,stroke=0,fill=1)
    svg.append(f'<circle cx="{x*MM:.3f}" cy="{y*MM:.3f}" r="{r*MM:.3f}" fill="{color}"/>')

def svg_image(image, x,y,w,h):
    b=BytesIO(); image.save(b,format="PNG")
    data=base64.b64encode(b.getvalue()).decode()
    svg.append(f'<image x="{x*MM:.3f}" y="{y*MM:.3f}" width="{w*MM:.3f}" '
               f'height="{h*MM:.3f}" xlink:href="data:image/png;base64,{data}"/>')

def raster_image(image,x,y,w,h):
    c.drawImage(ImageReader(image),x*MM,H-(y+h)*MM,w*MM,h*MM,mask="auto")
    svg_image(image,x,y,w,h)

overlays=[]
def vector_asset(path, crop_top_box, x,y,w,h, name):
    """Clip and place a source PDF without rasterizing the final PDF."""
    src=copy.deepcopy(PdfReader(path).pages[0])
    l,t,r,b=crop_top_box
    sh=float(src.mediabox.height)
    src.trimbox=RectangleObject((l,sh-b,r,sh-t))
    cropped=PageObject.create_blank_page(width=r-l,height=b-t)
    cropped.merge_transformed_page(src,Transformation().translate(-l,-(sh-b)))
    temp=WORK/(name+"_crop.pdf")
    wr=PdfWriter(); wr.add_page(cropped); wr.write(temp)
    # Exact physical aspect: scale uniformly, never distort UMAP coordinates.
    scale=min(w*MM/(r-l),h*MM/(b-t))
    pw,ph=(r-l)*scale,(b-t)*scale
    ox=x*MM+(w*MM-pw)/2
    oy=H-(y+h)*MM+(h*MM-ph)/2
    overlays.append((cropped,scale,ox,oy))
    raster=WORK/(name+"_svg")
    subprocess.run(["pdftoppm","-r","600","-singlefile","-png",str(temp),str(raster)],check=True,capture_output=True)
    im=Image.open(str(raster)+".png").convert("RGB")
    svg_image(im,ox/MM,(H-oy-ph)/MM,pw/MM,ph/MM)

# Compact layout: two bulk mini plots side by side, metagenes below.
text(2,7,"A",10,True,anchor="start")
text(33,9,"Bulk-derived gene sets",7,True)
text(33,13,"Public goat hair-density",6)
text(33,16,"bulk RNA-seq",6)
text(94,9,"Reannotated goat skin atlas",7,True)
text(94,13,"Public scRNA-seq",6)
text(94,16,"GSE182474",6)
text(153,9,"Cell-type localization",7,True)
text(153,13,"Gene-set score distribution",6)

text(18,24,"DEG-derived sets",7,True)
vector_asset(ASSETS/"Fig1A_DEG_mini.pdf",(28,28,160,108),7,27,24,14.55,"DEG")
text(19,46,"log2 fold change",6)
text(3,35,"-log10(P)",6,rotate=-90)

text(50,24,"WGCNA-derived sets",7,True)
line([(36,42),(64,42)],width=0.5)
line([(50,27),(50,42)],color="#AFB9C2",width=0.45)
rect(40.2,30,9.8,2.8,"#BD4799",0.65)
rect(50,36,9.24,2.8,"#167A52",0.65)
text(40.2,28.8,"magenta",6,color="#BD4799",anchor="start")
text(39.4,32.2,"-0.70",6,color="#BD4799",anchor="end")
text(51,34.7,"darkgreen",6,color="#167A52",anchor="start")
text(60,38.2,"+0.66",6,color="#167A52",anchor="start")
for x,v in [(36,"-1"),(50,"0"),(64,"1")]: text(x,45,v,6)
text(50,48.5,"Module-CHD",6)
text(50,51.5,"correlation (r)",6)

text(33,59,"Seed-centered metagenes",7,True)
cx,cy=33,70
for deg in [0,51,103,154,206,257,309]:
    a=math.radians(deg)
    x,y=cx+10*math.cos(a),cy+7.6*math.sin(a)
    line([(cx,cy),(x,y)],color="#91A1AD",width=0.6,dashed=True)
    circle(x,y,1.65,"#79AA98")
rect(cx-6.6,cy-1.9,13.2,3.8,"#167A52",0.65)
text(cx,cy+0.75,"Seed gene",6,True,color="#FFFFFF")
text(33,83,"ATP6V1B1 / GJA1 / GPRC5D",6,italic=True)

# The plus sign makes the two inputs explicit without a long routing line.
line([(67,48),(71,48)],color=INK,width=0.85)
line([(69,46),(69,50)],color=INK,width=0.85)
vector_asset(ASSETS/"Fig1A_GSE182474_UMAP_mini.pdf",(42,25,138,118),75,25,38,47,"atlas")
line([(114,48),(132,48)],color=INK,width=0.85,arrow=True)
text(123,40.5,"Gene-set",7,bold=True)
text(123,44,"scoring",7,bold=True)

# Representative adopted ATP6V1B1 All/top50 score: preserve the exact already
# rasterized layer including alpha. Never replace this with GATA3 or binary red.
score_pdf=MAIN.parent.parent/"Fig2/main/UMAP_ATP6V1B1_All_top50.pdf"
sp=PdfReader(score_pdf).pages[0]
score_image=next(img.image for img in sp.images if img.image.width>100).convert("RGBA")
alpha=score_image.getchannel("A")
box=alpha.getbbox()
score_image=score_image.crop(box)
ratio=score_image.width/score_image.height
ih=45; iw=ih*ratio
raster_image(score_image,153-iw/2,26,iw,ih)
text(153,76,"ATP6V1B1 metagene",6,italic=True)

# Compact score scale, extracted from the same existing score panel.
bar=next(img.image for img in sp.images if img.image.width<=10).convert("RGB")
raster_image(bar.rotate(270,expand=True),142,81,22,1.8)
text(153,80,"Module score",6)
text(142,86,"Low",6,anchor="start")
text(164,86,"High",6,anchor="end")

c.showPage(); c.save()
base=PdfReader(BytesIO(buf.getvalue())).pages[0]
for page,scale,x,y in overlays:
    base.merge_transformed_page(page,Transformation().scale(scale).translate(x,y))
out=MAIN/"Fig1A_public_data_workflow.pdf"
writer=PdfWriter(); writer.add_page(base)
writer.add_metadata({"/Title":"Fig1A - Public gene sets and goat skin localization",
                     "/Subject":"175 x 90 mm; original UMAP coordinates and adopted ATP6V1B1 score layer"})
writer.write(out)
svg.append("</svg>")
(EDIT/"Fig1A_public_data_workflow.svg").write_text("\n".join(svg),encoding="utf-8")
subprocess.run(["pdftoppm","-r","600","-singlefile","-png",str(out),str(out.with_suffix(""))],check=True,capture_output=True)
subprocess.run(["pdftoppm","-scale-to","1800","-singlefile","-png",str(out),str(WORK/"preview")],check=True,capture_output=True)
provenance={
    "user_layout":str(SOURCE),"pdf":str(out),"png":str(out.with_suffix('.png')),
    "svg":str(EDIT/"Fig1A_public_data_workflow.svg"),
    "width_mm":175,"height_mm":90,"body_font_pt":7,"small_font_pt":6,
    "atlas_asset":str(ASSETS/"Fig1A_GSE182474_UMAP_mini.pdf"),
    "deg_asset":str(ASSETS/"Fig1A_DEG_mini.pdf"),
    "score_asset":str(score_pdf),"score_context":"All","score_topN":50,
    "seed_genes":["ATP6V1B1","GJA1","GPRC5D"],
    "note":"Composition only. No analysis rerun; no UMAP point coordinates, score values, or colors changed. Low/High denotes the original plotted color range, not a significance cutoff."
}
(MAIN.parent/"source_data/Fig1A_workflow_sources.json").write_text(json.dumps(provenance,ensure_ascii=False,indent=2),encoding="utf-8")
print(out)

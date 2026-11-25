"""Collect frozen scVelo outputs and inspect saved tables; never rerun scVelo."""
from pathlib import Path, PurePosixPath
import csv, hashlib, json, shutil, tarfile
from datetime import datetime

ROOT = Path('D:/Desktop/water')
ARC = ROOT/'AROH_thesis_archive'
SRC = ROOT/'00.record/02.velo'
OUT = ARC/'results/mouse_T2/velocity'
FIG = ARC/'figures/Fig5/supplement/02_velocity_pending'
CODE = ARC/'code/04_internal_mouse_T2/velocity'
HISTORY = ARC/'history/2026-11-08_velocity_review'
for d in [OUT, FIG, CODE, HISTORY]: d.mkdir(parents=True, exist_ok=True)
records=[]

def transfer(stream, target, origin):
    target=target.resolve()
    assert target.is_relative_to(ARC.resolve())
    target.parent.mkdir(parents=True, exist_ok=True)
    data=stream.read()
    if target.exists():
        if hashlib.sha256(target.read_bytes()).digest()==hashlib.sha256(data).digest():
            records.append(dict(source=origin,destination=str(target),action='existing_identical'))
            return
        old=HISTORY/'before'/target.relative_to(ARC)
        old.parent.mkdir(parents=True,exist_ok=True)
        if not old.exists(): shutil.copy2(target,old)
    target.write_bytes(data)
    records.append(dict(source=origin,destination=str(target),action='copied'))

with tarfile.open(SRC/'script.tar.gz','r:gz') as archive:
    for m in archive:
        if m.isfile():
            name=PurePosixPath(m.name).name
            transfer(archive.extractfile(m),CODE/name,'script.tar.gz::'+m.name)

with tarfile.open(SRC/'05.HF_velocity_analysis.tar.gz','r|gz') as archive:
    for m in archive:
        if not m.isfile(): continue
        p=PurePosixPath(m.name)
        if '..' in p.parts: raise ValueError(m.name)
        relative=PurePosixPath(*p.parts[1:])
        if relative.parts[0]=='figures': target=FIG/relative.name
        elif relative.parts[0] in ['tables','logs']: target=OUT/str(relative)
        elif relative.name=='T2_HF_core_velocity_complete.h5ad': target=OUT/'h5ad'/relative.name
        else: continue # Redundant checkpoints stay in the original archive.
        transfer(archive.extractfile(m),target,'05.HF_velocity_analysis.tar.gz::'+m.name)

(OUT/'collection_manifest.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf8')
print('Collected',len(records),'files. No R, scVelo fitting or embedding computation was run.')

# Inspect small frozen TSVs first; h5ad matrices are not loaded here.
import pandas as pd
tables={}
for p in (OUT/'tables').glob('*.tsv'):
    df=pd.read_csv(p,sep='\t')
    tables[p.name]=dict(shape=list(df.shape),columns=list(df.columns),head=df.head(2).to_dict(orient='records'))
(OUT/'table_inventory.json').write_text(json.dumps(tables,ensure_ascii=False,indent=2,default=str),encoding='utf8')
print(json.dumps(tables,ensure_ascii=False,indent=2,default=str))

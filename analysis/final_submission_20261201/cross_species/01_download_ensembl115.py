from pathlib import Path
from urllib.request import urlopen,Request
from urllib.parse import urlencode
import concurrent.futures as cf
root=Path('D:/Desktop/water/AROH_thesis_archive/cross_species_orthology_2026-12-01/inputs')
base='https://sep2025.archive.ensembl.org/biomart/martservice'
attrs=['ensembl_gene_id','external_gene_name','mmusculus_homolog_ensembl_gene','mmusculus_homolog_associated_gene_name','mmusculus_homolog_orthology_type','mmusculus_homolog_orthology_confidence']
def fetch(name,url):
    try:
        with urlopen(Request(url,headers={'User-Agent':'AROH-orthology-analysis/1.0'}),timeout=45) as f:
            raw=f.read()
            if raw.lstrip().startswith(b'<') and name!='registry.xml': raise ValueError('HTML instead of data')
            (root/name).write_bytes(raw)
            print(name,len(raw),raw[:105] if name!='registry.xml' else '',flush=True)
    except Exception as e: print(name,repr(e),flush=True)
xml='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="chircus_gene_ensembl" interface="default">'+''.join('<Attribute name="'+a+'" />' for a in attrs)+'</Dataset></Query>'
(root/'ensembl115_biomart_query.xml').write_text(xml,encoding='utf-8')
jobs=[('registry.xml',base+'?type=registry'),('ensembl115_goat_mouse_biomart.tsv',base+'?'+urlencode({'query':xml})),('ftp_homology_index.html','https://ftp.ensembl.org/pub/release-115/tsv/ensembl-compara/homologies/')]
with cf.ThreadPoolExecutor() as ex: list(ex.map(lambda job:fetch(*job),jobs))

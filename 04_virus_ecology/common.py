import csv
import fcntl
import hashlib
import json
import os
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]
ECO = OUT.parent
MINING = ECO.parent / '01_virus_sequences_mining'
SURVEY = ECO / 'sra_mgx_survey_20261123'
ACQ = ECO / 'mgx_acquisition'
REF = OUT / 'reference'
VIRAL = MINING / '03_filtered_vOTU.fasta'
META = ECO.parent / '02_virus_taxonomy/03_filtered_vOTU_metadata.csv'
TARGET = {'Geothermarchaeales','Conexivisphaerales','Caldarchaeales'}
ENVROOT = Path.home() / 'anaconda3/envs'
THREADS = 6
MINIMAP2 = ENVROOT / 'minimap/bin/minimap2'
SAMTOOLS = ENVROOT / 'vimicope/bin/samtools'
MOSDEPTH = ENVROOT / 'minimap/bin/mosdepth'
INDEX = REF / 'combined.sr.mmi'
FLAG_MASK = 3844
def now():
    return datetime.now().astimezone().isoformat()
def rows(p,sep='\t'):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter=sep)
def read(p):
    return json.loads(p.read_text())
def save(p,obj):
    t=p.with_name(p.name+f'.{os.getpid()}.tmp')
    t.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')
    t.replace(p)
def table(p, fields, records):
    t=p.with_name(p.name+f'.{os.getpid()}.tmp')
    with t.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields)
        w.writerows(records)
    t.replace(p)
def md5(p):
    h=hashlib.md5()
    with p.open('rb') as f:
        for buf in iter(lambda:f.read(8<<20),b''):
            h.update(buf)
    return h.hexdigest()
@contextmanager
def lock(p):
    with p.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield

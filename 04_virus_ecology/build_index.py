import gzip
import io
import shlex
import subprocess
from common import *

def records(stream):
    name=None
    seq=[]
    for line in stream:
        if line.startswith(b'>'):
            if name is not None:
                yield name,b''.join(seq)
            name=line[1:].split()[0].decode()
            seq=[]
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        yield name,b''.join(seq)

def make_fasta():
    hosts=sorted(rows(MINING/'host_genomes.tsv'),key=lambda r:r['genome_id'])
    catalog=[]
    fasta=REF/'combined.fa'
    total=0
    nt=0
    digest=hashlib.md5()
    with (REF/'combined.partial.fa').open('wb',buffering=4<<20) as out, gzip.open(REF/'host_contigs.partial.tsv.gz','wt',compresslevel=1) as names:
        names.write('genome_id\toriginal_contig\treference_id\tlength\n')
        def emit(name,seq):
            block=b'>'+name.encode()+b'\n'+seq+b'\n'
            out.write(block)
            digest.update(block)
        for i,g in enumerate(hosts,1):
            gid=g['genome_id']
            count=0
            bases=0
            with gzip.open(MINING/g['local_path'],'rb') as source:
                for j,(c,seq) in enumerate(records(source),1):
                    rid=f'H{i}_{j}'
                    emit(rid,seq)
                    names.write(f'{gid}\t{c}\t{rid}\t{len(seq)}\n')
                    count+=1
                    bases+=len(seq)
            if (count,bases)!=(int(g['sequence_count']),int(g['sequence_bases'])):
                raise ValueError('Input count/length mismatch for '+gid)
            total+=count
            nt+=bases
            catalog.append((gid,g['taxon_order'],g['taxonomy'],g['numeric_quality_tier'],count,bases,g['sha256']))
            if i%500==0:
                save(REF/'index_state.json',dict(stage='combined_fasta',genomes_processed=i,genomes=len(hosts),at=now()))
        viruses=0
        with VIRAL.open('rb') as f:
            for name,seq in records(f):
                emit('V_'+name,seq)
                nt+=len(seq)
                viruses+=1
    (REF/'combined.partial.fa').replace(fasta)
    (REF/'host_contigs.partial.tsv.gz').replace(REF/'host_contigs.tsv.gz')
    table(REF/'genomes.tsv',['genome_id','host_order','taxonomy','quality','contigs','bases','source_sha256'],catalog)
    save(REF/'combined.json',dict(fasta_md5=digest.hexdigest(),genomes=len(hosts),host_contigs=total,votu_contigs=viruses,total_bases=nt,created=now()))

def main():
    with lock(REF/'index.lock'):
        if (REF/'index_manifest.json').exists():
            return
        if not (REF/'combined.json').exists():
            make_fasta()
        import struct
        manifest=read(REF/'combined.json')
        fasta=REF/'combined.fa'
        if md5(fasta)!=manifest['fasta_md5']:
            raise RuntimeError('Reference FASTA digest changed')
        # Size above the whole reference ensures one competition across all host and viral contigs.
        cap=(manifest['total_bases']//1_000_000_000+2)*1_000_000_000
        partial=REF/'combined.partial.mmi'
        cmd=[str(MINIMAP2),'-x','sr','-t',str(THREADS),'-I',str(cap),'-d',str(partial),str(fasta)]
        save(REF/'index_state.json',dict(stage='building_index',at=now(),command=cmd))
        with (REF/'minimap2_index.log').open('a') as log:
            print(now(),shlex.join(cmd),flush=True,file=log)
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        with partial.open('rb') as handle:
            magic,w,k,b,nseq,flags=struct.unpack('<4s5I',handle.read(24))
        if magic!=b'MMI\x02' or nseq!=manifest['host_contigs']+manifest['votu_contigs']:
            raise RuntimeError(f'Expected the entire reference in the first index part, found {nseq} sequences')
        signature=md5(partial)
        partial.replace(INDEX)
        version=subprocess.check_output([str(MINIMAP2),'--version'],text=True).strip()
        save(REF/'index_manifest.json',dict(**manifest,mapper='minimap2',mapper_version=version,index_md5=signature,
             index_path=str(INDEX),index_bytes=INDEX.stat().st_size,index_parts=1,index_sequences=nseq,
             preset='sr',k=k,w=w,command=cmd,finished=now()))
        save(REF/'index_state.json',dict(stage='ready',at=now()))
if __name__=='__main__':
    try:
        main()
    except Exception as ex:
        if not isinstance(ex,BlockingIOError):
            save(REF/'index_state.json',dict(stage='error',error=str(ex),at=now()))
        raise

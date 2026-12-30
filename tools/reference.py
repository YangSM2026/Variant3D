"""Build an offline, human-only coordinate and variant panel from public records."""
from pathlib import Path
from urllib.request import urlopen
from collections import defaultdict
import argparse,hashlib,gzip,re,csv,shutil,json,itertools
from panel import PANEL,alpha,AA

MANE='https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/MANE.GRCh38.v1.4.'
CLIN='https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz'
UCSC='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/'
SOURCES={'mane.gff.gz':MANE+'refseq_genomic.gff.gz','mane.txt.gz':MANE+'summary.txt.gz','clinvar.vcf.gz':CLIN}
for gene,(un,pdb,np,offsets) in PANEL.items():
    SOURCES[np+'.fa']='https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?id='+np+'&db=protein&report=fasta&retmode=text'
    SOURCES[pdb+'.pdb']='https://files.rcsb.org/download/'+pdb+'.pdb'
    af=f'AF-{un}-F1-model_v6.pdb'
    SOURCES[af]='https://alphafold.ebi.ac.uk/files/'+af
GENCODE=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),
    'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def translate(s):return ''.join(GENCODE[s[i:i+3]] for i in range(0,len(s),3))
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def ensure(raw,key):
    file=raw/key
    if not file.exists():
        tmp=raw/(key+'.part')
        print('Fetching',key,flush=True)
        with urlopen(SOURCES[key],timeout=150) as r,tmp.open('wb') as f:shutil.copyfileobj(r,f)
        tmp.replace(file)
    return file

def model(raw,name,seq,offsets,af=False):
    path=raw/(name+'.pdb')
    helix,sheet=set(),set()
    resolution=None
    for l in path.read_text().splitlines():
        if l.startswith('REMARK   2 RESOLUTION.'):resolution=float(l.split()[3])
        if l.startswith('HELIX '):helix.update((l[19],i) for i in range(int(l[21:25]),int(l[33:37])+1))
        if l.startswith('SHEET '):sheet.update((l[21],i) for i in range(int(l[22:26]),int(l[33:37])+1))
    rows={};omit=[]
    for ch,n,ins,aa,l in alpha(path):
        if ch not in offsets:continue
        pos=n+offsets[ch]
        if ins or not 0<pos<=len(seq) or seq[pos-1]!=aa:
            omit.append([ch,n,aa]);continue
        # Coordinates in angstroms. Retain only exact residue matches.
        xyz=[float(l[k:k+8]) for k in (30,38,46)]
        ss='H' if (ch,n) in helix else 'S' if (ch,n) in sheet else 'L'
        assert pos not in rows
        rows[pos]=[pos,*xyz,round(float(l[60:66]),2) if af else None,ch,str(n)+ins,ss]
    if af:assert len(rows)==len(seq) and not omit
    else:assert len(rows)>40 and len(omit)<5 and resolution
    return dict(id=name,exp=not af,resolution=resolution,points=[rows[p] for p in sorted(rows)],omit=omit)

def group(sig):
    if sig in ('Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic'):return 'P / LP'
    if sig in ('Benign','Likely_benign','Benign/Likely_benign'):return 'B / LB'
    if sig=='Uncertain_significance':return 'VUS'
    if sig.startswith('Conflicting'):return 'Conflicting'
    return 'Other'
def build(raw):
    raw.mkdir(exist_ok=True,parents=True)
    for key in SOURCES:ensure(raw,key)
    genes={};bychr=defaultdict(list);bytx={}
    with gzip.open(raw/'mane.txt.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            gene=row['symbol']
            if gene not in PANEL or row['MANE_status']!='MANE Select':continue
            un,pdb,np,offsets=PANEL[gene]
            assert np==row['RefSeq_prot']
            data=(raw/(np+'.fa')).read_text().splitlines()
            assert data[0].startswith('>'+np+' ') and 'Homo sapiens' in data[0]
            seq=''.join(data[1:]).upper()
            af=f'AF-{un}-F1-model_v6'
            ch=str(int(row['GRCh38_chr'][3:9]))
            nm=row['RefSeq_nuc']
            modeldata={'pdb':model(raw,pdb,seq,offsets),'af':model(raw,af,seq,{'A':0},True)}
            genes[gene]=dict(gene=gene,name=row['name'],np=np,nm=nm,un=un,seq=seq,ch=ch,acc=row['GRCh38_chr'],strand=row['chr_strand'],cds=[],models=modeldata,variants=[])
            bychr[ch].append(gene);bytx[nm]=gene
    assert set(genes)==set(PANEL)
    with gzip.open(raw/'mane.gff.gz','rt') as f:
        for l in f:
            if '\tCDS\t' not in l:continue
            a=l.rstrip().split('\t')
            m=re.search(r'Parent=rna-([^;]+)',a[8])
            if not m or m[1] not in bytx:continue
            g=genes[bytx[m[1]]]
            if a[0]=='chr'+g['ch']:g['cds'].append([int(a[3]),int(a[4])])
    lookup={}
    for ch,names in bychr.items():
        file='chr'+ch+'.fa.gz';SOURCES[file]=UCSC+file
        with gzip.open(ensure(raw,file),'rb') as f:
            assert f.readline().strip()==('>chr'+ch).encode()
            dna=f.read().replace(b'\n',b'').upper()
        for name in names:
            g=genes[name];minus=g['strand']=='-'
            g['cds'].sort(reverse=minus)
            seq=''
            for a,b in g['cds']:
                w=dna[a-1:b].decode()
                for j in range(b-a+1):lookup[ch,b-j if minus else a+j]=(name,len(seq)+j)
                seq+=rc(w) if minus else w
            assert translate(seq).rstrip('*')==g['seq'] and translate(seq).endswith('*'),name
            g['dna']=seq
        del dna
    date=''
    with gzip.open(raw/'clinvar.vcf.gz','rt') as f:
        for l in f:
            if l.startswith('##fileDate='):date=l.strip().split('=')[1]
            if l.startswith('#'):continue
            ch,p,vid,r,a,_,_,info=l.strip().split('\t',7)
            if len(r)!=1 or len(a)!=1 or a not in 'ACGT' or r not in 'ACGT' or (ch,int(p)) not in lookup:continue
            name,j=lookup[ch,int(p)]
            g=genes[name];i=j//3
            if i<1 or i>=len(g['seq']):continue
            rev=g['strand']=='-'
            assert g['dna'][j]==(rc(r) if rev else r)
            dna=g['dna'][i*3:i*3+3]
            alt=GENCODE[dna[:j%3]+(rc(a) if rev else a)+dna[j%3+1:]]
            if alt in ('*',g['seq'][i]):continue
            t=re.search('(?:^|;)CLNSIG=([^;]+)',info)
            sig=t[1] if t else 'not_provided'
            g['variants'].append([int(p),r,a,int(vid),i+1,alt,sig])
    assert date
    genes={k:genes[k] for k in PANEL}
    out={'build':'GRCh38.p14','release':'1.4','date':date,'genes':genes}
    Path('data/atlas.json').write_text(json.dumps(out,separators=(',',':'),ensure_ascii=True))
    sources={'sources':{key:dict(url=url,sha256=digest(raw/key)) for key,url in SOURCES.items()},
             'atlas_sha256':digest(Path('data/atlas.json')),'clinvar_date':date}
    Path('data/sources.json').write_text(json.dumps(sources,indent=2)+'\n')
    with open('examples/RefSeq_proteins.fa','w') as f:
        for g in genes.values():f.write((raw/(g['np']+'.fa')).read_text().rstrip()+'\n')
    with open('examples/ClinVar.tsv','w') as t,open('examples/ClinVar.vcf','w') as v:
        print('gene\tvariant\tgroup\tClinVar_ID\tCLNSIG',file=t)
        print('##fileformat=VCFv4.2\n##reference=GRCh38\n##source=ClinVar\n##fileDate='+date+'\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',file=v)
        for g in sorted(genes.values(),key=lambda x:(int(x['ch']),min(a for a,b in x['cds']))):
            print(g['gene'],len(g['seq']),len(g['models']['pdb']['points']),len(g['variants']))
            for pos,r,a,vid,i,alt,sig in g['variants']:
                print(g['gene'],'p.'+g['seq'][i-1]+str(i)+alt,group(sig),vid,sig,sep='\t',file=t)
                print(g['ch'],pos,vid,r,a,'.','.','.',sep='\t',file=v)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--raw',default='raw',type=Path)
    build(parser.parse_args().raw)

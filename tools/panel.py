"""Fixed coordinate mapping from author chain and sequence numbers to MANE RefSeq."""
# gene, UniProt, PDB, RefSeq, author chain/offset rules (checked against RefSeq)
PANEL={
'MEN1':('O00255','3U84','NP_001357188.2',{'A':0}),
'AIP':('O00170','4AIF','NP_003968.3',{'A':0}),
'GH1':('P01241','3HHR','NP_000506.2',{'A':26}),
'GHR':('P10912','3HHR','NP_000154.1',{'B':18}),
'RET':('P07949','2IVS','NP_066124.1',{'A':0}),
'CASR':('P41180','5K5S','NP_000379.3',{'A':0}),
'GCK':('P35557','1V4S','NP_000153.1',{'A':0}),
'LDLR':('P01130','1N7D','NP_000518.1',{'A':21}),
'IGF1R':('P08069','1K3A','NP_000866.1',{'A':30}),
'INS':('P01308','1TRZ','NP_000198.1',{'A':89,'B':24})}
AA=dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),"ARNDCQEGHILKMFPSTWYV"))
def alpha(p):
    for l in p.read_text().splitlines():
        if l[:6]=='ATOM  ' and l[12:16].strip()=='CA' and l[16] in (' ','A') and l[17:20] in AA:
            yield l[21],int(l[22:26]),l[26].strip(),AA[l[17:20]],l


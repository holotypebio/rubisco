import gzip,csv,sys,os
NAME=sys.argv[1]; coll=sys.argv[2]
d=f'/mnt/raid/derep_bitvectors/keepsets/{coll}'; os.makedirs(d,exist_ok=True)
cur=None; buf=[]; n=0
def flush():
    global n
    if cur is None: return
    with gzip.open(f'{d}/{cur}.txt.gz','wt') as fh:
        for x in buf: fh.write(x+'\n')
    n+=1
with gzip.open(f'/mnt/raid/derep_bitvectors/out/{NAME}.selection.tsv.gz','rt') as fh:
    rd=csv.reader(fh,delimiter='\t'); next(rd)
    for a,leaf,sp,k in rd:
        if a!=cur: flush(); cur=a; buf=[]
        if k=='1': buf.append(leaf)
flush(); print(NAME,'keepsets written',n)

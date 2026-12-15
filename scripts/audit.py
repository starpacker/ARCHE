import csv,math,sys
def audit(path):
    # Ordered readout file. No state of the hidden bit is used.
    groups={a:[0,0] for a in ('A','B','C','D')}
    with open(path,newline='') as f:
        reader=csv.DictReader(f)
        assert reader.fieldnames==['seq','block','beta_raw','bit0','bit1']
        for i,row in enumerate(reader):
            if i>=65536: raise ValueError('overflow')
            block='ABCD'[i//16384]
            beta=256 if block in 'AD' else 512
            if (int(row['seq']),row['block'],int(row['beta_raw']))!=(i,block,beta):
                raise ValueError('wrong order or beta')
            a,b=int(row['bit0']),int(row['bit1'])
            if {a,b}-{0,1}:raise ValueError('bad bit')
            groups[block][0]+=int(a==b)
            groups[block][1]+=1
    if any(n!=16384 for _,n in groups.values()):raise ValueError('incomplete')
    def prob(pair):return sum(groups[g][0] for g in pair)/32768
    h=math.sqrt(math.log(400)/65536)+.004
    a,b=prob('AD')+h,prob('BC')-h
    if not 0<b<1 or not 0<a<1:return 'ABSTAIN'
    logit=lambda p:math.log(p/(1-p))
    val=min((logit(b)-u*logit(a))/((u-1)*math.log(2)) for u in (1.99,2.01))
    return groups,prob('AD'),prob('BC'),val,'conditional only'
if __name__=='__main__':print(audit(sys.argv[1]))

import gemmi,sys,json,os
O,REPO=sys.argv[1],sys.argv[2]
rep={r['star3d_id']:r for r in json.load(open(O+'/staged_full.json'))}
for sid in sys.argv[3:]:
    c=gemmi.read_structure(os.path.join(REPO,sid+'.pdb')); f=gemmi.read_structure(f"{O}/full_pdb/{rep[sid]['full_id']}.pdb")
    A={(r.seqid.num,r.seqid.icode,a.name):a.pos for r in c[0][0] for a in r}; B={(r.seqid.num,r.seqid.icode,a.name):a.pos for r in f[0][0] for a in r}
    miss=[k for k in A if k not in B]; d=[A[k].dist(B[k]) for k in A if k in B]
    print(sid,'atoms',len(A),'missing in full',len(miss),miss[:3],'max shift %.3f'%max(d), 'n>0.001',sum(x>0.001 for x in d))

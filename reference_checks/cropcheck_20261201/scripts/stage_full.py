# Same gemmi calls as s05 stage(), but keeping the WHOLE chain (all label_seq_id), plus a check that
# the interval residues are coordinate-identical to the pipeline's cropped staged file.
import gemmi,json,sys,os,csv
O,REPO=sys.argv[1],sys.argv[2]
p=json.load(open(O+'/plan.json')); rep=[]
for sid,c in sorted(p['chains'].items()):
    st=gemmi.read_structure(f"{O}/dl/{c['pdb']}_{c['asym']}.cif"); st.setup_entities()
    while len(st)>1: del st[1]
    st.remove_alternative_conformations()
    out=gemmi.Structure(); out.name=sid[:4]; m=gemmi.Model("1"); nc=gemmi.Chain(c['alias']); conv=[]
    for ch in st[0]:
        for r in ch:
            if r.subchain!=c['asym'] or r.label_seq is None: continue
            nc.add_residue(r.clone()); conv.append((r.label_seq,r.seqid.num,r.seqid.icode.strip(),r.name))
    m.add_chain(nc); out.add_model(m); out.setup_entities()
    o=gemmi.PdbWriteOptions(minimal=True); o.ter_records=True
    fid='f'+sid[1:]   # same length as the original id, 'r'->'f'
    out.write_pdb(f"{O}/full_pdb/{fid}.pdb",o)
    # compare interval atoms with the staged cropped file
    cro=gemmi.read_structure(os.path.join(REPO,os.path.basename(c['staged'])))
    ca={(r.seqid.num,r.seqid.icode.strip(),a.name):(round(a.pos.x,3),round(a.pos.y,3),round(a.pos.z,3)) for r in cro[0][0] for a in r}
    fu={(r.seqid.num,r.seqid.icode.strip(),a.name):(round(a.pos.x,3),round(a.pos.y,3),round(a.pos.z,3)) for r in nc for a in r}
    same=all(fu.get(k)==v for k,v in ca.items())
    lo,hi=map(int,c['interval'].split('-'))
    inint=[x for x in conv if lo<=x[0]<=hi]
    rep.append(dict(star3d_id=sid,full_id=fid,chain=c['alias'],full_res=len(conv),interval_res=len(inint),cropped_res=len(conv)-len(inint),staged_atoms=len(ca),interval_coords_identical=same,
                    interval_auth=[f"{x[1]}{x[2]}" for x in inint]))
json.dump(rep,open(O+'/staged_full.json','w'),indent=0)
bad=[r['star3d_id'] for r in rep if not r['interval_coords_identical']]
print(len(rep),'chains staged; interval coordinates identical to pipeline files:',len(rep)-len(bad),'; differ:',bad)
print('residues cut per chain (total):',sum(r['cropped_res'] for r in rep))

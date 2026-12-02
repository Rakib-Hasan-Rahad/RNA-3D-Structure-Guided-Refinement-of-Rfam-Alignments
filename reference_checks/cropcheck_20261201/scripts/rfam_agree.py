import gzip,csv,json,sys,collections
O,REF=sys.argv[1:]
csv.field_size_limit(1<<30)
plan={q['pair_id']:q for q in json.load(open(O+'/plan.json'))['pairs']}
st={r['star3d_id']:r for r in json.load(open(O+'/staged_full.json'))}
R=collections.defaultdict(set)
for r in csv.DictReader(gzip.open(REF,'rt'),delimiter='\t'):
    if r['correspondence']=='residue_pair' and r['pair_id'] in plan: R[r['pair_id']].add((r['query_staged_resid'],r['target_staged_resid']))
def parse(p): return {(l.split('<->')[0].split(':',1)[1],l.strip().split('<->')[1].split(':',1)[1]) for l in open(p) if '<->' in l and not l.startswith('#')}
res=list(csv.DictReader(open(O+'/cropcheck_results.tsv'),delimiter='\t'))
tot=collections.Counter(); dif=collections.Counter(); better=collections.Counter()
for r in res:
    pid=r['pair_id']; q=plan[pid]; ia=set(st[q['a_id']]['interval_auth']); ib=set(st[q['b_id']]['interval_auth'])
    c=parse(f"{O}/remote/aln/crop/{pid}.aln"); f={x for x in parse(f"{O}/remote/aln/full/{pid}.aln") if x[0] in ia and x[1] in ib}
    ref=R[pid]; ac=len(c&ref); af=len(f&ref)
    tot['ref']+=len(ref); tot['crop']+=ac; tot['full']+=af
    if r['identical_inside']=='False':
        dif['ref']+=len(ref); dif['crop']+=ac; dif['full']+=af; better['crop' if ac>af else 'full' if af>ac else 'tie']+=1
print('pairs with Rfam reference:',sum(1 for p in plan if R[p]))
print(f"ALL 513 pairs: Rfam correspondences {tot['ref']}; reproduced by STAR3D cropped {tot['crop']} ({100*tot['crop']/tot['ref']:.2f}%), full {tot['full']} ({100*tot['full']/tot['ref']:.2f}%)")
print(f"49 differing pairs: Rfam {dif['ref']}; cropped {dif['crop']} ({100*dif['crop']/dif['ref']:.1f}%), full {dif['full']} ({100*dif['full']/dif['ref']:.1f}%); closer to Rfam: {dict(better)}")

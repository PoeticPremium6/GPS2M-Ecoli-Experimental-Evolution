"""Run independent checks from the v9.0 aggregate inputs with Python 3.8+."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import math,csv,zipfile
from collections import defaultdict, Counter
import exact,coordinates_check
root=Path(__file__).resolve().parents[1]
def rows(p):
    with open(p,encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp,delimiter='\t' if p.suffix=='.tsv' else ','))
def check(ok,msg):
    if not ok:raise ValueError(msg)
def eq(x,y):return math.isclose(float(x),float(y),rel_tol=1.e-10,abs_tol=1.e-10)
def ok(msg):print('[CHECKED] '+msg,flush=True)
def source(gl):return rows(next((root/'figures/source_data').rglob(gl)))
def sup(n):return rows(root/'tables/support'/n)
def prob(N,K,n,h):
    return sum(math.comb(K,i)*math.comb(N-K,n-i) for i in range(max(h,n-N+K),min(n,K)+1))/math.comb(N,n)
def test():
    release_table_ids = {1:1,2:2,3:4,4:5,5:6,6:7,7:8,8:9,9:10,10:3}
    tables={old:rows(next((root/'tables').glob('Table_S%d_*.tsv'%new))) for old,new in release_table_ids.items()}
    check(len(tables[1])>=20 and len(tables[2])==20,'scope')
    for co,n in [('Public ALE',553),('LTEE',1359)]:
        for cls in ['SIFTS','public_mask']:check(sum(int(v['sites']) for v in tables[2] if v['cohort']==co and v['classification']==cls)==n,'mapping')
    check(sum(int(v['count']) for v in tables[1] if v['scope']=='ALE tiers')==7392,'tiers')
    for den in [3228,553]:
        data=[v for v in tables[10] if int(v['denominator'])==den]
        check(sum(int(v['count']) for v in data)==den and all(abs(float(v['percent'])-100*int(v['count'])/den)<.0051 for v in data),'metadata')
    ok('S1–S3 denominators, public matching tiers and metadata totals')
    results=list(exact.results(root/'reproducibility/inputs/matched_counts.tsv'))
    key=lambda r:(r['selection'],r['outcome'])
    found={key(r):r for r in tables[3]+tables[4]}
    check(len(found)==len(results)==54,'structural outcome count')
    for r in results:
        check(all(eq(found[r[:2]][k],x) for k,x in zip(exact.cols[2:],r[2:])),str(r[:2]))
    for r,q in zip(results[12:],exact.adjusted([v[-2] for v in results[12:]])):
        check(eq(q,found[r[:2]]['bh_q_all_42_sensitivity_tests']),'42 tests')
    for row in source('Figure_02_exact_p_q.csv'):
        r=found[row['cohort'],row['outcome']]
        check(eq(r['exact_p'],row['conditional_p']) and eq(r['bh_q_six'],row['bh_q_six']),'v8.10 exact results')
    sums=defaultdict(lambda:[0,0,0])
    for row in rows(root/'reproducibility/inputs/resampling_totals.tsv'):
        rec=sums[(key(row),row['unit'])]
        rec[0]+=float(row['observed']);rec[1]+=float(row['expected']);rec[2]+=1
    for (k,unit),(x,y,n) in sums.items():
        check(eq(x,found[k]['observed']) and eq(y,found[k]['expected']) and n==int(found[k][unit+'s']),'cluster totals')
    check(len(sums)==38,'cluster groups')
    ok('S4 and S5 reproduced 12 primary and 42 exploratory exact probabilities and adjusted values')
    rr=source('S05_RpoB.csv')[0]
    ratio=(float(rr['RpoB_observed'])-float(rr['RpoB_expected']))/(float(rr['total_observed'])-float(rr['total_expected']))
    check(eq(ratio,rr['RpoB_share_of_excess']),'RpoB share')
    ok('RpoB accounts for %.1f%% of the observed ALE interface excess'%(100*ratio))
    terms=sup('S6_term_tests.tsv')
    mods=sup('S6_regulatory_modules.tsv')
    check(len(terms)==1020 and len(mods)==143,'annotation counts')
    families=defaultdict(list)
    for v in terms:
        p=prob(*[int(v[k]) for k in ['background_proteins','background_hits','query_proteins','query_hits']])
        check(eq(p,v['p_value']),'term probability')
        families[v['cohort'],v['denominator'],v['source']].append((p,float(v['fdr_bh_within_source'])))
    for v in mods:
        p=prob(*[int(v[k]) for k in ['universe','annotated','query','overlap']])
        check(eq(p,v['p']),'module probability')
        families['modules'].append((p,float(v['q'])))
    for k,data in families.items():
        q=exact.adjusted([p for p,v in data])
        check(all(eq(x,v) and x>=.05 for x,(_,v) in zip(q,data)),str(k))
    for r in tables[5]:
        g=families[r['cohort'],r['denominator'],r['source']]
        check(len(g)==int(r['tested_terms']) and eq(min(v for _,v in g),r['smallest_fdr']),'source summary')
    ok('S6 reproduced 1,020 term tests and 143 module tests')
    d=coordinates_check.check()
    for pdb,chain,res,a,lig,ligand_no,b,dist in d:
        match=[v for v in tables[6] if (v['pdb_id'],v['auth_chain'],v['pdb_residue'])==(pdb,chain,res)]
        check(len(match)==1 and abs(float(match[0]['nearest_metal_distance_A'])-dist)<.00006,'S7 distance')
    check(len(tables[6])==10 and sum(float(r['nearest_metal_distance_A'])<=8 for r in tables[6])==9 and sum(int(r['transition_metal_near_8a']) for r in tables[6])==8,'metal counts')
    ok('S7 reproduced four illustrated distances from three mmCIF files and checked both metal counts')
    grid=sup('S8_capacity_grid.tsv')
    full=[r for r in tables[7] if r['baseline_status']=='optimal']
    check(len(grid)==6804 and len(full)==75 and len(tables[7])==84,'model dimensions')
    check(sum(r['status']=='infeasible' and r['ATPM_zero_status']=='optimal' for r in grid)==729,'feasibility')
    count=0
    for r in full:
        ref=float(r['growth_both_full'])
        a,b,c=[1-float(r[k])/ref for k in ['growth_NarGHI_zero_NarZYWV_full','growth_NarGHI_full_NarZYWV_zero','growth_both_zero']]
        buf=abs(a)<1.e-5 and abs(b)<1.e-5 and c>.01
        check(eq(int(buf),r['buffered']),'buffering')
        count+=int(buf)
    check(count==32,'scenario count')
    check(len(tables[8])==15,'guanine caps')
    for r in tables[8]:
        ref=float(r['baseline_growth'])
        delta=ref-float(r['GUAD_geneKO_growth'])
        check(eq(delta/ref,r['GUAD_geneKO_growth_loss_fraction']),'total')
        gain=ref-float(r['no_uptake_growth'])
        if gain>1.e-8:check(eq(delta/gain,r['fraction_of_benefit_lost']),'benefit')
    ok('S8 and S9 checked model summaries against archived numbers, no simulation rerun')
    cols=[k for k in tables[9][0] if k.endswith('_log2_effect')]
    n=[sum(r[k]!='NA' for k in cols) for r in tables[9]]
    subset=[r for r in tables[9] if r['gene_symbols'] in ('narG','narH')]
    check((len(n),len(cols),sum(n),n.count(8),len(subset))==(102,8,805,93,12),'GSE3591')
    for r in subset:
        v=[float(r[k]) for k in cols]
        check(min(v)>=.5 or max(v)<=-.5,'Nar direction')
    x=sup('S10_growth_adjustment.tsv')
    n=[r for r in x if r['padj_primary']!='NA' and r['padj_growth_adjusted']!='NA']
    sgn=lambda a: (float(a)>0)-(float(a)<0)
    check((len(x),len(n),sum(sgn(r['log2FoldChange_primary'])!=sgn(r['log2FoldChange_growth_adjusted']) for r in x),sum((float(r['padj_primary'])<.05)!=(float(r['padj_growth_adjusted'])<.05) for r in n))==(216,183,31,19),'Caglar')
    ok('S10 verified 805 array effects available, 31 sign and 19 classification changes')
    for num in ['1','2','3','4','5']+['S'+str(i) for i in range(1,9)]:
        for ext in ('.png','.pdf','.svg'):
            p=root/'figures'/('supplementary' if 'S' in num else 'main')/('Figure_'+num+ext)
            check(p.is_file() and p.stat().st_size>1000,str(p))
    marker=root/'ANALYSIS_ONLY.txt'
    if marker.exists():
        check(marker.read_bytes()==b'GPS2M analysis v10.0\n' and not (root/'manuscript').exists(),'unexpected release layout')
        ok('Analysis archive with 39 standalone composite figure files and 12 supplementary tables. Word document supplied separately.')
        return
    with zipfile.ZipFile(next((root/'manuscript').glob('GPS*.docx'))) as z:
        check(z.testzip() is None and len([n for n in z.namelist() if n.startswith('word/media/')])==13,'document')
    ok('Manuscript with 13 figures, 39 standalone composite figure files and 12 supplementary tables')
if __name__=='__main__':test()


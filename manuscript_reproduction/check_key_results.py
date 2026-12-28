"""Read the distributed inputs and check the central claims. Python standard library only."""
from pathlib import Path
from math import isclose
import csv
from reproducibility import coordinates_check, exact

ROOT = Path(__file__).resolve().parent

def rows(name):
    path = ROOT / name
    with path.open(newline='', encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream, delimiter='\t' if path.suffix == '.tsv' else ','))

def require(condition, label):
    if not condition:
        raise ValueError('Check failed for ' + label)

def close(value, reference, label, tol=1e-8):
    require(isclose(float(value), float(reference), abs_tol=tol, rel_tol=0), label)

def read_structural():
    values = {(key, outcome): rest for key, outcome, *rest in
              exact.results(ROOT / 'reproducibility/inputs/matched_counts.tsv')}
    data = rows('tables/Table_S4_Matched_structural_outcomes.tsv')
    require(len(data) == 12, 'primary outcome count')
    for row in data:
        key = row['selection'], row['outcome']
        for col, value in zip(exact.cols[2:], values[key]):
            close(value, row[col], f'{key}, {col}')
    require(min(values[r['selection'], r['outcome']][-1] for r in data) > 0.05, 'primary q values')
    pools = rows('reproducibility/inputs/focus_pools.tsv')
    metal = 'transition_metal_near_8a'
    for co, target in [('Public ALE',17.02), ('LTEE',48.18)]:
        n, obs, exp, _, _, q = values[co,metal]
        group = [r for r in pools if r['cohort']==co and r['outcome']==metal]
        require(sum(int(r['sites']) for r in group)==n, 'eligible site total')
        full = sum(int(r['sites'])*int(r['positive_in_pool'])/int(r['eligible']) for r in group)
        close(full, target, 'full pool expectation', 0.005)
        print(f'[S4] {co} metal within 8 Å: {obs}/{n}, expected {exp:.2f}, full pool {full:.2f}, q = {q:.4f}')
    name = 'interface_near_8a'
    n, obs, exp, ratio, _, q = values['Public ALE', name]
    n0, obs0, exp0, ratio0, _, _ = values['Excluding RpoB',name]
    share = 100*((obs-obs0)-(exp-exp0))/(obs-exp)
    close(share,68.6,'RpoB share',0.05)
    require(n-n0==67 and obs-obs0==36,'RpoB counts')
    tab = rows('tables/Table_1_ALE_interface.tsv')
    for r, rate in zip(tab[:2], [ratio,ratio0]):
        require(r['Ratio (95% interval)'].startswith(f'{rate:.3f} '),'Table 1 ratio')
    print(f'[Table 1] ALE interface ratio {ratio:.3f} (q = {q:.4f}), excluding RpoB {ratio0:.3f}. RpoB share of excess {share:.1f}%.')

def read_systems():
    coordinates = coordinates_check.check()
    guad = [r for r in coordinates if r[:4] == ('6OHB','A','82','NE2')]
    require(len(guad)==1 and len(coordinates)==4, 'four annotated atom pairs')
    close(guad[0][-1],2.01,'His82 to zinc',0.005)
    print(f'[S7] Four reference distances checked. GuaD His82 to zinc {guad[0][-1]:.2f} Å.')
    nar = rows('tables/Table_S8_Nar_model_scenarios.tsv')
    feasible = [r for r in nar if r['baseline_status']=='optimal']
    buffered = 0
    for r in feasible:
        a,b,c = [1-float(r['growth_'+key])/float(r['growth_both_full']) for key in
                 ('NarGHI_zero_NarZYWV_full','NarGHI_full_NarZYWV_zero','both_zero')]
        buffered += int(abs(a)<1e-5 and abs(b)<1e-5 and c>0.01)
    require((len(nar),len(feasible),buffered)==(84,75,32), 'nitrate scenario totals')
    fig = rows('figures/source_data/main/Figure_4/Figure_4C_GEM_deletion.csv')
    require(len(fig)==5 and all(r['solver_status']=='optimal' for r in fig), 'Figure 4C rows')
    joint = [float(r['growth_ratio']) for r in fig if r['deletion_id']=='narGHI_plus_narZYV']
    single = [float(r['growth_ratio']) for r in fig if r['deletion_id']!='narGHI_plus_narZYV']
    require(len(joint)==1 and all(abs(x-1)<1e-8 for x in single), 'single route ratios')
    close(joint[0],0.915,'joint route comparison',0.0005)
    print(f'[S8, Fig. 4C] Buffering in {buffered}/{len(feasible)} feasible scenarios. Both routes absent in the illustrated setting: {joint[0]*100:.1f}% growth retained.')
    g = [r for r in rows('tables/Table_S9_Guanine_uptake.tsv') if r['condition_id']=='aerobic_glucose_reference']
    require(len(g)==3 and all(r['baseline_status']==r['GUAD_geneKO_status']=='optimal' for r in g), 'GuaD rows')
    paired = {int(r['guanine_uptake_limit']): (float(r['baseline_growth']),float(r['GUAD_geneKO_growth'])) for r in g}
    require(set(paired)=={0,1,10},'GuaD uptake limits')
    close(paired[0][0],paired[0][1], 'baseline')
    for i, total, benefit in [(1,0.59,11.90),(10,4.31,50.54)]:
        intact, deletion = paired[i]
        difference = intact - deletion
        fractions = 100*difference/intact, 100*difference/(intact-paired[0][0])
        close(fractions[0],total,'total growth',0.005)
        close(fractions[1],benefit,'growth gain',0.005)
        print(f'[S9] Cap {i}: intact {intact:.4f}, deletion {deletion:.4f} per hour. Loss {fractions[0]:.2f}% of total, {fractions[1]:.2f}% of gain over cap zero.')
    high = paired[10][0]-paired[1][0]
    delta = paired[10][1]-paired[1][1]
    close(high,0.0336,'increment in intact model',0.00005)
    close(delta,0,'increment in deletion model')
    print(f'[S9] Cap 1 to 10: intact growth change {high:.4f} per hour. Absolute change without GuaD below 1e-8 per hour.')
    print('[PASS] Grouped tests, reference coordinates and archived model arithmetic. No new optimization; model outputs do not measure allele effects.')

def read_glucose():
    data=rows('tables/Table_S12_RpoB_scan_glucose.tsv')
    require(len(data)==9,'S12 row count')
    expected={'E546V':'above','I572F':'below','I572L':'within','I572N':'above'}
    for rep in 'AB':
        subset={r['allele']:r for r in data if r['stock']==rep}
        require(set(subset)==set(expected),'S12 exact allele coverage')
        for allele,r in subset.items():
            v=float(r['slope'])
            require(float(r['glucose_reads_total'])>float(r['glucose_stop_99_cutoff']) and float(r['mse'])<=0.1,'S12 focal QC')
            for method,wanted in [('notebook',r['notebook_IQR_class']),('untrimmed',expected[allele])]:
                lo,hi=float(r[method+'_lower']),float(r[method+'_upper'])
                label='above' if v>hi else 'below' if v<lo else 'within'
                require(label==wanted,'S12 classification')
    missing=[r for r in data if r['allele']=='I966S']
    require(len(missing)==1 and missing[0]['status']=='outside_assayed_region' and not missing[0]['slope'],'S12 noncoverage')
    print('[S12] Four exact PAM-matched alleles, both stocks; I572L sensitive to trimming; I966S unassayed.')

if __name__ == '__main__':
    read_structural()
    read_systems()
    read_glucose()

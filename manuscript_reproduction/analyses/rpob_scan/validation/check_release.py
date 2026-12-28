#!/usr/bin/env python3
"""Offline v10.0 S12 audit from distributed derived records (no raw-count replay)."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from validate_glucose import thresholds, classify, MODES, SEED, ANCHORS, TARGETS
BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[2]
res=BASE/'results'
def require(ok,label):
    if not ok:raise ValueError(label)
def main():
    m=json.loads((res/'validation_summary.json').read_text())
    require(m['status']=='PASS' and m['recomputed_stock_slopes']==3340,'full scan report')
    rec=pd.read_csv(res/'recomputed_selected_slopes.csv')
    require(len(rec)==3340 and rec[['cluster','stock']].drop_duplicates().shape[0]==3340,'record count')
    require(np.max(np.abs(rec.stored_slope-rec.recalculated_slope))<1e-7 and
            np.max(np.abs(rec.stored_mse-rec.recalculated_mse))<1e-7,'archived slope and MSE agreement')
    syn=pd.read_csv(res/'synonymous_reference.csv'); t=pd.read_csv(res/'target_sequence_backgrounds.csv')
    b=pd.read_csv(res/'thresholds.csv')
    s12=pd.read_csv(ROOT/'tables/Table_S12_RpoB_scan_glucose.tsv',sep='\t')
    require(len(syn)==372 and len(t)==72 and len(b)==8 and len(s12)==9,'table sizes')
    require(set(s12.allele)==set(TARGETS) and s12.loc[s12.allele=='I966S','slope'].isna().all(),'allele coverage')
    counts={'A':165,'B':170}
    for j,rep in enumerate('AB'):
        ss=syn.loc[syn.stock==rep]; tt=t.loc[t.stock==rep]
        rr=s12.loc[s12.stock==rep].set_index('allele')
        require(len(ss)==186 and int(ss.retained_IQR.sum())==counts[rep],'synonyms')
        require(set(rr.index)==set(ANCHORS),'focal alleles')
        for k,method in enumerate(MODES):
            sub=ss if method not in ('PAM_only_IQR','MSE_both_IQR') else ss.loc[ss.contains_PAM if method=='PAM_only_IQR' else ss.MSE_both_le_0p1]
            new,keep=thresholds(sub.slope,SEED+10*j+k,method!='untrimmed')
            old=b.loc[(b.stock==rep)&(b.method==method)].iloc[0]
            require(int(old.n_before)==new['n_before'] and int(old.n_after)==new['n_after'],'reference counts')
            for col in ['lower','upper','mean','sigma','lower_resample_p025','lower_resample_p975','upper_resample_p025','upper_resample_p975']:
                require(abs(old[col]-new[col])<1e-10,f'{rep} {method} {col}')
            require(np.array_equal(classify(tt.slope,new['lower'],new['upper']),tt[method+'_class'].to_numpy()),'background classification')
            for _,x in tt.loc[tt.focal_PAM_only].iterrows():
                require(rr.at[x.allele,'cluster']==ANCHORS[x.allele] and abs(rr.at[x.allele,'slope']-x.slope)<1e-12
                    and abs(rr.at[x.allele,'mse']-x.mse)<1e-12 and bool(rr.at[x.allele,'MSE_both_le_0p1'])
                    and rr.at[x.allele,method+'_class']==x[method+'_class'],'focal S12 values')
            if method=='notebook_IQR':require(np.array_equal(keep,ss.retained_IQR.to_numpy()),'IQR membership')
        expect=rr['untrimmed_class'].to_dict()
        require(expect=={'E546V':'above','I572F':'below','I572L':'within','I572N':'above'},'sensitivity interpretation')
    print('[PASS] S12: 8 reference reconstructions from derived synonymous values; 72 background classifications; 8 focal records and I966S noncoverage')
if __name__=='__main__':main()

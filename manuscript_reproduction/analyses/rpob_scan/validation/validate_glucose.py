#!/usr/bin/env python3
"""Reproduce Choudhury et al. Code 4 glucose classifications from frozen inputs.

Starts with the deposited processed count/slope table, not FASTQ. Reconstructs
all notebook-selected glucose slopes/MSE and the synonymous thresholds. Extra
sensitivity analyses are labelled and never used to redefine the primary rule.
"""
import argparse
import itertools
import json
import platform
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
ROOT = BASE.parent.parent
sys.path.insert(0, str(BASE))
from notebook_audit import calc, TIMES, digest

SOURCE_SHA = "a720379265833a5d7b3a139d1506c939f19f44deb1cd9ae41eed3b6cdbba4956"
NOTEBOOK_MD5 = {
    "code3": "dfde37619ed39ee2c67700469d50e78e",
    "code4": "eada9d036f5b09875db4ac8cd1816aba",
}
S11_SHA = "dac755cea3472dde9299076b8be479f5fedb1abbf8a9432af5047b14335fe501"
REF_SHA = "ce6cba2a01c418790739bea276626a3a0a514bcaaf6dc79967d050d9d0d5839f"
ANCHORS = {"E546V": "A83T,C135G", "I572F": "A160T,C135G",
           "I572L": "A160C,C135G", "I572N": "T161A,C135G"}
TARGETS = tuple(ANCHORS) + ("I966S",)
ARCHIVED = {"A": (-0.01662, 0.01055), "B": (-0.01706, 0.01298)}
N_BOOT = 5000
SEED = 20261227
MODES = ("notebook_IQR", "untrimmed", "PAM_only_IQR", "MSE_both_IQR")
CODONS = dict(zip(map("".join, itertools.product("TCAG", repeat=3)),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))

def require(condition, message):
    if not condition:
        raise ValueError(message)

def qc_hash(path, expected, algorithm="sha256"):
    actual = digest(path, algorithm)
    require(actual == expected, f"{path.name}: {algorithm} mismatch")
    return actual

def csvout(frame, path):
    frame.to_csv(path, index=False, float_format="%.12g", lineterminator="\n")

def classify(x, lo, hi):
    return np.where(x > hi, "above", np.where(x < lo, "below", "within"))

def thresholds(x, seed, trim):
    """Notebook's normal MLE for each resample (ddof=0); deterministic RNG."""
    x = np.asarray(x, dtype=float)
    require(np.isfinite(x).all() and len(x) > 1, "Invalid synonymous values")
    q25, q75 = np.percentile(x, [25, 75])
    low, high = q25-1.5*(q75-q25), q75+1.5*(q75-q25)
    keep = (x > low) & (x < high) if trim else np.ones(len(x), dtype=bool)
    z = x[keep]
    require(len(z)>1, "Empty trimmed reference")
    rng = np.random.default_rng(seed)
    samples = rng.choice(z, size=(N_BOOT, len(z)), replace=True)
    means, stds = samples.mean(axis=1), samples.std(axis=1, ddof=0)
    mu, sigma = means.mean(), stds.mean()
    lows, highs = means-2.56*stds, means+2.56*stds
    return dict(n_before=len(x), n_after=len(z), q25=q25, q75=q75,
        iqr_lower=low, iqr_upper=high, trimmed=trim, mean=mu, sigma=sigma,
        lower=mu-2.56*sigma, upper=mu+2.56*sigma,
        lower_resample_p025=np.percentile(lows,2.5),
        lower_resample_p975=np.percentile(lows,97.5),
        upper_resample_p025=np.percentile(highs,2.5),
        upper_resample_p975=np.percentile(highs,97.5),
        bootstrap_n=N_BOOT, seed=seed), keep

def validate_anchor(row, allele, seq):
    """Check deposited amino acid and nucleotide labels, not a new alignment."""
    require(row.Cluster == ANCHORS[allele], "Wrong focal cluster")
    aa = row.aa_change.split(",")
    co = row.Codon_changes.split(",")
    require(set(aa) == {allele, "T563T"} and len(aa)==len(co)==2,
            "Unexpected focal codon/AA changes")
    edits = []
    for a, c in zip(aa, co):
        m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", a)
        n = re.fullmatch(r"([acgtACGT]{3})(\d+)([acgtACGT]{3})", c)
        require(m is not None and n is not None, "Invalid deposited labels")
        aa0, pos, aa1 = m.groups()
        c0, rel, c1 = n.groups()
        pos, rel = int(pos), int(rel)
        c0, c1 = c0.upper(), c1.upper()
        require(pos-rel==519 and seq[pos-1]==aa0 and
                CODONS[c0]==aa0 and CODONS[c1]==aa1, "Codon identity mismatch")
        for k,(nt0,nt1) in enumerate(zip(c0,c1)):
            if nt0!=nt1:
                edits.append(f"{nt0}{3*rel+k+1}{nt1}")
    require(sorted(edits)==sorted(row.Cluster.split(",")), "Edit coordinate mismatch")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--notebook3", type=Path, required=True)
    parser.add_argument("--notebook4", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args=parser.parse_args()
    print("[1/5] Verify source archive, notebooks, candidate table and RpoB reference",flush=True)
    s11 = ROOT/"tables/Table_S11_RpoB_experimental_context.tsv"
    reference = BASE/"reference_uniprot.json"
    source_hashes = {
        "table_with_slopes.csv": qc_hash(args.input,SOURCE_SHA),
        "Code 3 Fitness Estimates.ipynb": digest(args.notebook3,"sha256"),
        "Code 4 Glucose fitness effects.ipynb": digest(args.notebook4,"sha256"),
        "Table_S11_RpoB_experimental_context.tsv": qc_hash(s11,S11_SHA),
        "reference_uniprot.json": qc_hash(reference,REF_SHA),
    }
    qc_hash(args.notebook3,NOTEBOOK_MD5["code3"],"md5")
    qc_hash(args.notebook4,NOTEBOOK_MD5["code4"],"md5")
    selection=pd.read_csv(s11, sep="\t")
    expected=[a.strip() for x in selection.studied_substitutions for a in x.split(",")]
    require(tuple(expected)==TARGETS, "Focal candidate table changed")
    protein=json.loads(reference.read_text())
    require(protein["primaryAccession"]=="P0A8V2","Wrong reference protein")
    seq=protein["sequence"]["value"]
    require(all(seq[int(a[1:-1])-1]==a[0] for a in TARGETS),"Reference identity mismatch")
    print("[2/5] Reproduce published notebook filtering and allele mapping",flush=True)
    df=pd.read_csv(args.input,index_col=0)
    cols=[x for rep in "AB" for x in ["pre"+rep]+["Glc"+rep+"_"+t for t in TIMES]]
    require(len(df)==51855 and df.index.is_unique and df.Cluster.is_unique,
            "Unexpected full input dimensions or duplicates")
    require(np.isfinite(df[cols]).all().all() and (df[cols]>=0).all().all(),
            "Invalid count data")
    positions = {int(pos) for aa in df.aa_change.dropna() for pos in re.findall(r"[A-Z](\d+)[A-Z*]", aa)}
    require(min(positions)==519 and max(positions)==608, "Unexpected deposited label range")
    require(int(TARGETS[-1][1:-1])>max(positions), "Unexpected coverage of I966S")
    total=df[cols].sum(axis=1)
    stop=df.aa_change.str.find("*")>-1
    cutoff=np.percentile(total[stop],99)
    filtered=df.loc[(total>cutoff)&((df.aa_change.str.find("*")==-1)|(df.Cluster=="WT"))]
    one=filtered.loc[(filtered.No_Mutations<=1)|(filtered.No_nonsyn_mutations==1)]
    non=one.loc[one.Mutation_Type=="NonSyn"].assign(Mutation=lambda d:d.Non_syn_mutations)
    syn=one.loc[one.Mutation_Type=="Syn"].assign(Mutation=lambda d:d.NonPAM_Mutations)
    single=pd.concat([non,syn])
    single["Position"]=pd.to_numeric(single.Mutation.str[1:-1])
    single.loc[single.Cluster=="C135G",["Mutation","Position"]]=["T563T",563]
    single=single.loc[single.Position<=600].copy()
    single["glucose_reads_total"]=total.loc[single.index]
    single["MSE_both_le_0p1"]=(single.GlcA_meansquared<=0.1)&(single.GlcB_meansquared<=0.1)
    single["contains_PAM"]=single.Cluster.str.split(",").apply(lambda x: "C135G" in x)
    syn=single.loc[single.Mutation_Type=="Syn"].copy()
    require(int(stop.sum())==691 and abs(cutoff-919.6)<1e-8 and
            (len(filtered),len(single),len(syn))==(3175,1670,186),
            "Unexpected notebook counts")
    ref=df[df.Cluster=="C135G"]
    require(len(ref)==1, "Missing reference")
    ref=ref.iloc[0]
    require(df.aa_change.str.split(",").apply(lambda x:isinstance(x,list) and "I966S" in x).sum()==0,
            "Unexpected I966S observation")
    target=single.loc[single.Mutation.isin(ANCHORS)].copy()
    target["focal_PAM_only"]=target.apply(lambda x:x.Cluster==ANCHORS[x.Mutation],axis=1)
    require(target.groupby("Mutation").size().to_dict()==
            {"E546V":25,"I572F":2,"I572L":1,"I572N":8}, "Unexpected target counts")
    require(target.loc[target.focal_PAM_only].groupby("Mutation").size().to_dict()==
            dict.fromkeys(ANCHORS,1), "Missing or duplicate anchor")
    for _, row in target.loc[target.focal_PAM_only].iterrows():
        validate_anchor(row,row.Mutation,seq)
        require(bool(row.MSE_both_le_0p1), "Focal allele failed separate MSE check")
    print(f"[PASS] {len(df):,} rows -> {len(filtered):,} read/stop-filtered -> "
          f"{len(single):,} notebook-selected, {len(syn)} synonymous",flush=True)
    print("[3/5] Recalculate weighted slopes and MSE for all selected records",flush=True)
    recal=[]
    for _,row in single.iterrows():
        for rep in "AB":
            slope,mse=calc(row,ref,rep)
            ds=abs(slope-row[f"Glc{rep}_slope_weigted"])
            dm=abs(mse-row[f"Glc{rep}_meansquared"])
            recal.append(dict(cluster=row.Cluster,mutation=row.Mutation,mutation_type=row.Mutation_Type,
                stock=rep,stored_slope=row[f"Glc{rep}_slope_weigted"],recalculated_slope=slope,
                abs_slope_difference=ds,stored_mse=row[f"Glc{rep}_meansquared"],
                recalculated_mse=mse,abs_mse_difference=dm))
    recal=pd.DataFrame(recal)
    require(len(recal)==3340 and recal[["abs_slope_difference","abs_mse_difference"]].max().max()<1e-7,
            "Stored result disagreement exceeds 1e-7 rounding tolerance")
    print(f"[PASS] {len(recal):,} slopes and MSEs agree within 1e-7",flush=True)
    print("[4/5] Replicate-specific synonymous reference thresholds and sensitivity",flush=True)
    refs=[]; bounds=[]; targets=[]; class_counts={}
    for j,rep in enumerate("AB"):
        col=f"Glc{rep}_slope_weigted"
        for i,mode in enumerate(MODES):
            subset=syn if mode not in ("PAM_only_IQR","MSE_both_IQR") else syn.loc[
                syn.contains_PAM if mode=="PAM_only_IQR" else syn.MSE_both_le_0p1]
            result,keep=thresholds(subset[col],SEED+10*j+i,mode!="untrimmed")
            result.update(stock=rep,method=mode)
            result["archived_lower"],result["archived_upper"] = ARCHIVED[rep] if mode=="notebook_IQR" else (np.nan,np.nan)
            bounds.append(result)
            if mode=="notebook_IQR":
                require(max(abs(result[k]-a) for k,a in zip(("lower","upper"),ARCHIVED[rep]))<0.0002,
                        "Recomputed stochastic thresholds differ from archived output")
                label=classify(single[col],result["lower"],result["upper"])
                class_counts[rep]=pd.Series(label).value_counts().to_dict()
                print(f"[PASS] Stock {rep}: {result['n_after']}/{result['n_before']} synonymous retained, "
                      f"bounds [{result['lower']:.6f}, {result['upper']:.6f}]",flush=True)
                for (_,r),k in zip(subset.iterrows(),keep):
                    refs.append(dict(stock=rep,cluster=r.Cluster,mutation=r.Mutation,
                        slope=r[col],retained_IQR=bool(k),contains_PAM=r.contains_PAM,
                        MSE_both_le_0p1=r.MSE_both_le_0p1))
        bymode={x["method"]:x for x in bounds if x["stock"]==rep}
        for _,row in target.iterrows():
            item=dict(stock=rep,allele=row.Mutation,cluster=row.Cluster,aa_change=row.aa_change,
                focal_PAM_only=row.focal_PAM_only,contains_PAM=row.contains_PAM,
                MSE_both_le_0p1=row.MSE_both_le_0p1,glucose_reads_total=row.glucose_reads_total,
                slope=row[col],mse=row[f"Glc{rep}_meansquared"])
            for mode,b in bymode.items():
                item[mode+"_class"]=str(classify(row[col],b["lower"],b["upper"]).item())
            b=bymode["notebook_IQR"]
            item["notebook_lower"]=b["lower"];item["notebook_upper"]=b["upper"]
            item["outside_central_95pct_threshold_resamples"]=bool(
                row[col]<b["lower_resample_p025"] or row[col]>b["upper_resample_p975"])
            targets.append(item)
    target_rows=pd.DataFrame(targets)
    anchors=target_rows.loc[target_rows.focal_PAM_only].copy()
    require(len(anchors)==8,"Wrong focal record count")
    require(anchors.notebook_IQR_class.to_list()==[
        "above" if a!="I572F" else "below" for a in anchors.allele],
        "Unexpected focal classifications")
    coverage=[]
    for allele in TARGETS:
        sub=target_rows[target_rows.allele==allele]
        rec={"allele":allele,"status":"exact_PAM_matched_glucose" if len(sub) else "outside_assayed_region",
             "qualifying_sequence_backgrounds":len(sub)//2,
             "backgrounds_passing_both_MSE":int(sub.MSE_both_le_0p1.sum())//2}
        if len(sub):
            a=sub[sub.focal_PAM_only].set_index("stock")
            for rep in "AB":
                rec["slope_"+rep]=a.at[rep,"slope"]
                for mode in MODES:
                    rec[mode+"_"+rep]=a.at[rep,mode+"_class"]
            for mode in MODES:
                counts=sub.pivot(index="cluster",columns="stock",values=mode+"_class")
                rec[mode+"_both_above"]=int(((counts.A=="above")&(counts.B=="above")).sum())
                rec[mode+"_both_below"]=int(((counts.A=="below")&(counts.B=="below")).sum())
                rec[mode+"_both_within"]=int(((counts.A=="within")&(counts.B=="within")).sum())
                rec[mode+"_discordant"]=int((counts.A!=counts.B).sum())
        coverage.append(rec)
    print("[5/5] Export complete evidence, QC and plot inputs",flush=True)
    out=args.output
    out.mkdir(parents=True,exist_ok=False)
    csvout(recal,out/"recomputed_selected_slopes.csv")
    csvout(pd.DataFrame(refs),out/"synonymous_reference.csv")
    csvout(pd.DataFrame(bounds),out/"thresholds.csv")
    csvout(target_rows,out/"target_sequence_backgrounds.csv")
    csvout(anchors,out/"focal_allele_slopes.csv")
    csvout(pd.DataFrame(coverage),out/"allele_coverage_and_sensitivity.csv")
    candidate=anchors.copy()
    candidate["status"]="exact_PAM_matched_glucose"
    for rep in "AB":
        b=next(x for x in bounds if x["stock"]==rep and x["method"]=="untrimmed")
        candidate.loc[candidate.stock==rep,"untrimmed_lower"]=b["lower"]
        candidate.loc[candidate.stock==rep,"untrimmed_upper"]=b["upper"]
    candidate["qualifying_sequence_backgrounds"]=candidate.allele.map(
        {x["allele"]:x["qualifying_sequence_backgrounds"] for x in coverage})
    candidate["glucose_stop_99_cutoff"]=cutoff
    candidate=pd.concat([candidate,pd.DataFrame([{"allele":"I966S",
        "status":"outside_assayed_region","qualifying_sequence_backgrounds":0}])],ignore_index=True)
    candidate=candidate.sort_values(["allele","stock"])
    candidate=candidate[["allele","status","stock","cluster","aa_change",
        "qualifying_sequence_backgrounds","glucose_reads_total","glucose_stop_99_cutoff",
        "MSE_both_le_0p1","slope","mse","notebook_lower","notebook_upper",
        "notebook_IQR_class","untrimmed_lower","untrimmed_upper","untrimmed_class",
        "PAM_only_IQR_class","MSE_both_IQR_class",
        "outside_central_95pct_threshold_resamples"]]
    candidate.to_csv(out/"Table_S12_RpoB_scan_glucose.tsv",sep="\t",
        index=False,lineterminator="\n",float_format="%.12g",na_rep="")
    report=dict(status="PASS",source_sha256=source_hashes,notebook_md5=NOTEBOOK_MD5,
        study_doi="10.1038/s41467-023-41882-7",data_doi="10.5281/zenodo.8144064",
        python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
        full_rows=len(df),deposited_label_position_range=[min(positions),max(positions)],
        notebook_max_position=600,stop_rows=int(stop.sum()),stop_read_cutoff=float(cutoff),
        read_and_stop_filtered_rows=len(filtered),notebook_selected_rows=len(single),
        synonymous_sequence_rows=len(syn),synonymous_amino_acid_labels=syn.Mutation.nunique(),
        recomputed_stock_slopes=len(recal),max_abs_slope_difference=float(recal.abs_slope_difference.max()),
        max_abs_mse_difference=float(recal.abs_mse_difference.max()),rounded_archived_thresholds=ARCHIVED,
        notebook_class_counts=class_counts,classification="author rule, not a new significance test",
        scope="Targeted five alleles from Table S11; two library stocks. Synonymous sequence backgrounds are not independent biological replicates. No new mutation fitness CI, p value, FDR or metal mechanism inferred. Sensitivity bounds descriptive.")
    (out/"validation_summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(pd.DataFrame(coverage)[["allele","status","qualifying_sequence_backgrounds",
        "notebook_IQR_A","notebook_IQR_B","untrimmed_A","untrimmed_B"]].to_string(index=False),flush=True)
    print("[PASS] Validation complete. Output:",out,flush=True)

if __name__=="__main__":
    main()

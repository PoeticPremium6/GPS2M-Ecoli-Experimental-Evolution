"""Verify Catoiu et al. Dataset S5. Optional comparison emits no individual rows."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen
import os, tempfile

COMMIT="d7a1242ad22cc3d855c010c1f2ef194568ba9283"
MEMBER="Datasets/DatasetS5/DatasetS5-ALE_and_LTEE_mutations.xlsx"
URL="https://raw.githubusercontent.com/EdwardCatoiu/Alleleome/"+COMMIT+"/"+MEMBER
SHA_PUBLIC="952979086f9316c92b778a34136e5676907577655bd51011d95d049aeef8d730"
SHA_ARCHIVED="938f855545821fadc71a55850475bd88bb91c098bbbbb2ed2608da7a765929e1"
NAMES=["Description","DataS5A_ALE_mutations","DataS5B_LTEE_mutations"]

def digest(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for part in iter(lambda:f.read(1024*1024),b""):h.update(part)
    return h.hexdigest()

def fetch(path):
    if path.exists():raise ValueError("Choose a new download path")
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        tmpfile=Path(tmp)/"candidate.xlsx"
        with urlopen(URL,timeout=60) as resp,tmpfile.open('xb') as f:
            while True:
                block=resp.read(1024*1024)
                if not block:break
                f.write(block)
                if f.tell()>13136286:raise ValueError("Unexpected download size")
        if digest(tmpfile)!=SHA_PUBLIC:raise ValueError("Source digest mismatch. Nothing installed.")
        os.link(tmpfile,path)

def profile(path,expected):
    import openpyxl
    if digest(path)!=expected:raise ValueError('Unexpected workbook SHA-256')
    book=openpyxl.load_workbook(path,read_only=True,data_only=True)
    sheets={}
    flags=Counter()
    try:
        if book.sheetnames!=NAMES:raise ValueError("Unexpected worksheet order")
        for ws in book:
            counts=Counter()
            h=hashlib.sha256()
            headers=None
            for i,row in enumerate(ws.iter_rows(values_only=True),1):
                if not any(v is not None for v in row):continue
                if i==2:headers=row
                counts['populated_rows']+=1
                counts['populated_cells']+=sum(v is not None for v in row)
                if ws.title!=NAMES[0] and i>=3:
                    counts['data_rows']+=1
                    if ws.title==NAMES[1]:
                        flags[row[headers.index('DataPublished')]]+=1
                h.update((json.dumps([i,row],ensure_ascii=False,separators=(',',':'),allow_nan=False)+'\n').encode())
            sheets[ws.title]=dict(counts,columns=ws.max_column,ordered_values_sha256=h.hexdigest())
            print('[VALUES]',ws.title,counts['populated_cells'],'nonempty cells',flush=True)
    finally:book.close()
    if flags!=Counter(pub=7392,priv=38021) or sheets[NAMES[2]]['data_rows']!=10574:
        raise ValueError('Source totals differ')
    return {'sheets':sheets,'ALE_flags':dict(flags)}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--download',type=Path,help='Fetch only the pinned public file to a new local path')
    source.add_argument('--public',type=Path,help='Local copy of published S5 for offline use')
    parser.add_argument('--archived',type=Path,help='Optional historical GPS-2M workbook')
    parser.add_argument('--report',type=Path,help='Write an aggregate report to a new file')
    parser.add_argument('--hash-only',action='store_true',help='Check the public file with the standard library only')
    args=parser.parse_args()
    if args.hash_only and (args.archived or args.report):parser.error('Use full mode to compare or write a report')
    if args.download:fetch(args.download)
    path=args.public or args.download
    if digest(path)!=SHA_PUBLIC:raise ValueError('Unexpected public workbook digest')
    print('[PASS] Published workbook SHA-256',SHA_PUBLIC,flush=True)
    if args.hash_only:return
    import openpyxl
    public=profile(path,SHA_PUBLIC)
    reference=Path(__file__).resolve().parents[1]/'provenance/S5_COMPARISON.json'
    if reference.is_file():
        saved=json.loads(reference.read_text(encoding="utf-8"))
        if public!=saved['public_profile']:raise ValueError("Published worksheet profile changed")
        print('[PASS] Published values match the release profile')
    result={'commit':COMMIT,'source':URL,'public_sha256':SHA_PUBLIC,'openpyxl':openpyxl.__version__,
            'public_profile':public,'method':'For each populated row in workbook order, SHA-256 over UTF-8 compact JSON [Excel row number, array of native cell values] plus LF. Include null positions in populated rows. Read cached values. Exclude formatting, formulas as expressions, document properties and empty rows.',
            'scope':'Dataset S5 only. This check does not recreate GPS-2M tiers, condition annotations or structure mappings.'}
    if args.archived:
        archived=profile(args.archived,SHA_ARCHIVED)
        if public!=archived:raise ValueError("Workbook values differ")
        result.update(archived_sha256=SHA_ARCHIVED,archived_profile=archived,ordered_values_equal=True)
        print('[PASS] Ordered values match including flags and experiment metadata')
    if args.report:
        with args.report.open('x',encoding='utf-8') as out:json.dump(result,out,indent=2);out.write('\n')

if __name__=='__main__':main()

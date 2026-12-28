"""Read-only comparison of selected fields. No record or sample identifiers are written."""
import argparse,csv,hashlib,json
from pathlib import Path
from collections import Counter
import openpyxl

root=Path(__file__).resolve().parents[1]
expected=json.loads((root/'provenance/WORKBOOK_COMPARISON.json').read_text())
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--workbook',type=Path,required=True)
parser.add_argument('--data',type=Path,required=True,help='Data folder from the historical GPS-2M commit')
args=parser.parse_args()

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def key(row):
    return tuple(str(row[k] if row[k] is not None else '').strip() for k in expected['compared_fields'])

same=sha(args.workbook)==expected['archived_workbook_sha256']
print('Exact archived workbook SHA-256 match:',same)
wb=openpyxl.load_workbook(args.workbook,read_only=True,data_only=True)
for co in ('ALE','LTEE'):
    target=expected[co]
    src=args.data/(co+'_Mutations')
    if sha(src)!=target['git_file_sha256']:
        raise SystemExit('Wrong historical file for '+co)
    with src.open(encoding='utf-8-sig',newline='') as f:
        old=Counter(key({k.replace('Blattner_Number','Blattner Number'):v for k,v in r.items()}) for r in csv.DictReader(f,delimiter=';'))
    records=wb[target['worksheet']].iter_rows(min_row=2,values_only=True)
    header=[str(c).strip() for c in next(records)]
    local=Counter()
    for row in records:
        if any(row):
            local[key(dict(zip(header,row)))]+=1
    print(co,'common rows, counting multiplicity:',sum((old & local).values()),'of',sum(old.values()))
    if old!=local:
        raise SystemExit('Selected fields differ for '+co)
print('Seven fields agree. Experiment, flask, population, source flags and cohort membership were not compared.')
if not same:
    raise SystemExit('The workbook differs at byte level. Review separately before using it.')

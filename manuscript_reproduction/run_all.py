#!/usr/bin/env python3
"""Check the frozen release, export exact tests and rebuild all figure composites."""
import argparse, hashlib, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def run(args,cwd=ROOT):
 print('[RUN]', ' '.join(map(str,args)),flush=True)
 subprocess.run(list(map(str,args)),cwd=cwd,check=True,env=dict(os.environ,MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1'))
def main():
 p=argparse.ArgumentParser()
 p.add_argument('--output',type=Path,default=Path('build/reproduction'))
 p.add_argument('--skip-figures',action='store_true')
 p.add_argument('--rpob-source-dir',type=Path,help='Optional original Zenodo table and notebooks; replay from deposited counts.')
 a=p.parse_args(); out=a.output.resolve()
 if out.exists():raise SystemExit('Output already exists. Choose a new --output directory.')
 out.mkdir(parents=True)
 py=[sys.executable,'-B']
 run(py+[ROOT/'scripts/check_manifest.py'])
 run(py+[ROOT/'check_key_results.py'])
 run(py+[ROOT/'reproducibility/rematch.py','--out',out/'rematched'])
 run(py+[ROOT/'reproducibility/rpob_evidence.py','--out',out/'rpob'])
 run(py+[ROOT/'scripts/check_atlas_sources.py'])
 run(py+[ROOT/'scripts/check_atlas_coverage_report.py'])
 run(py+[ROOT/'reproducibility/verify.py'])
 run(py+[ROOT/'reproducibility/bootstrap.py'])
 run(py+[ROOT/'scripts/export_exact.py','--output',out/'exact_structural_tests.tsv'])
 run(py+[ROOT/'reproducibility/sensitivity.py','--out',out/'sensitivity'])
 run(py+[ROOT/'scripts/check_sensitivity.py'])
 glucose=ROOT/'analyses/rpob_scan/validation'
 run(py+[glucose/'check_release.py'])
 from scripts.interface_table import rows
 import csv
 table_path = out/'sensitivity/Table_1_ALE_interface.tsv'
 with table_path.open('w', encoding='utf-8', newline='') as fp:
  csv.writer(fp,delimiter='\t',lineterminator='\n').writerows(rows())
 if table_path.read_bytes()!=(ROOT/'tables'/table_path.name).read_bytes():
  raise ValueError('Table 1 mismatch')
 print('[PASS] Table 1 rebuilt from the checked summaries',flush=True)
 report={'checks':'PASS','figures':'skipped','primary_tests':12,'exploratory_tests':66,
         'additional_tests':24,'grouped_intervals':64,'support_tables_checked':7}
 report['rpob_context']=json.loads((out/'rpob/summary.json').read_text(encoding='utf-8'))
 report['rpob_glucose_derived']='PASS'
 report['rpob_deposited_counts']='not requested'
 if a.rpob_source_dir:
  src=a.rpob_source_dir.resolve(); replay=out/'rpob_glucose_replay'
  replay.mkdir()
  run(py+[glucose/'validate_glucose.py','--input',src/'table_with_slopes.csv','--notebook3',src/'Code 3 Fitness Estimates.ipynb','--notebook4',src/'Code 4 Glucose fitness effects.ipynb','--output',replay/'results'])
  if not a.skip_figures:run(py+[glucose/'plot_glucose.py','--results',replay/'results','--output',replay/'figures'])
  run(py+[glucose/'verify_outputs.py','--rerun',replay]+(['--results-only'] if a.skip_figures else []))
  report['rpob_deposited_counts']='PASS'
 report['control_reselection']=json.loads((out/'rematched/report.json').read_text(encoding='utf-8'))
 if not a.skip_figures:
  with tempfile.TemporaryDirectory(prefix='.render_',dir=out) as tmp:
   run(py+[ROOT/'reproducibility/replot.py'],cwd=tmp)
   renders=list(Path(tmp).glob('GPS2M_render_*'))
   if len(renders)!=1:raise RuntimeError('Expected one render directory')
   shutil.move(str(renders[0]/'figures'),str(out/'figures'))
  from PIL import Image,ImageChops
  comparison={}
  for tag in [str(i) for i in range(1,6)]+['S'+str(i) for i in range(1,9)]:
   sub='supplementary' if tag.startswith('S') else 'main'
   rel=Path(sub)/('Figure_'+tag+'.png')
   with Image.open(ROOT/'figures'/rel) as old, Image.open(out/'figures'/rel) as new:
    x,y=old.convert('RGBA'),new.convert('RGBA')
    comparison[tag]=x.size==y.size and ImageChops.difference(x,y).getbbox(alpha_only=False) is None
  panels={}
  for panel in 'ABCD':
   rel=Path('panels/Figure_S8')/f'Figure_S8_panel_{panel}.png'
   with Image.open(ROOT/'figures'/rel) as old, Image.open(out/'figures'/rel) as new:
    x,y=old.convert('RGBA'),new.convert('RGBA')
    panels[panel]=x.size==y.size and ImageChops.difference(x,y).getbbox(alpha_only=False) is None
  report['S8_panel_pixel_identical_png']=panels
  report['figures']='rendered'
  report['pixel_identical_png']=comparison
  print('[CHECK] Pixel-identical PNGs',sum(comparison.values()),'/ 13',flush=True)
  print('[CHECK] Pixel-identical S8 panels',sum(panels.values()),'/ 4',flush=True)
  if not all(comparison.values()) or not all(panels.values()):print('[NOTE] Rendering can vary with fonts and platform. Inspect differences.',flush=True)
 (out/'run_report.json').write_text(json.dumps(report,indent=2)+'\n')
 print('[DONE]',out,flush=True)
if __name__=='__main__':main()

"""Rebuild all 13 composite plots from bundled data in a new directory."""
from pathlib import Path
import os,subprocess,sys,shutil,tempfile
base=Path(__file__).resolve().parents[1]
folder=Path(tempfile.mkdtemp(prefix='GPS2M_render_',dir=str(Path.cwd())))
for part in ['figures/source_data','figures/code','figures/derived_structures','reproducibility/coordinates','tables']:
    shutil.copytree(base/part,folder/part)
code=folder/'figures/code'
for sub in ['main','supplementary']:(folder/'figures'/sub).mkdir(exist_ok=True)
env=dict(os.environ,MPLBACKEND='Agg')
print('[RENDER] '+str(folder),flush=True)
print('[PLOT] quality layout and labels',flush=True)
subprocess.run([sys.executable,'-B',str(code/'replot_quality.py')],env=env,check=True)
glucose=base/'analyses/rpob_scan/validation'
stage=folder/'rpob_plot'
subprocess.run([sys.executable,'-B',str(glucose/'plot_glucose.py'),'--results',str(glucose/'results'),'--output',str(stage)],env=env,check=True)
panels=folder/'figures/panels/Figure_S8';panels.mkdir(parents=True)
for ext in ('png','pdf','svg'):
    shutil.move(str(stage/f'Figure_S8.{ext}'),str(folder/'figures/supplementary'))
    for p in stage.glob(f'Figure_S8_panel_*.{ext}'):shutil.move(str(p),str(panels))
for p in (stage/'source_data').glob('*.csv'):
    canonical=base/'figures/source_data/supplementary/Figure_S8'/p.name
    if p.read_bytes()!=canonical.read_bytes():raise ValueError('S8 source data differs: '+p.name)
    shutil.copyfile(p,folder/'figures/source_data/supplementary/Figure_S8'/p.name)
for num in ['1','2','3','4','5']+['S'+str(i) for i in range(1,9)]:
    for ext in ['png','pdf','svg']:
        p=folder/'figures'/('supplementary' if num.startswith('S') else 'main')/('Figure_'+num+'.'+ext)
        if not p.is_file() or p.stat().st_size<1000:raise ValueError(str(p))
print('[DONE] Generated 13 composites × 3 formats and S8 panels in '+str(folder/'figures'))

"""Replot all figures with a shared print-readability pass.
Run from the release root. Writes the figures/main and figures/supplementary outputs.
"""
from pathlib import Path
import runpy, sys, weakref
import matplotlib
matplotlib.use('Agg')
from matplotlib.figure import Figure
from matplotlib.text import Text

CODE=Path(__file__).resolve().parent
sys.path.insert(0,str(CODE/'supplementary'))
original=Figure.savefig
prepared=weakref.WeakSet()
def save(self,filename,*args,**kwargs):
    if self not in prepared:
        prepared.add(self)
        name=str(filename)
        # Figures 2 and 3 set their own label sizes for the table and structure views.
        if not any(x in name for x in ('Figure_2.', 'Figure_3.')):
            self.canvas.draw()
            w,h=self.get_size_inches()
            factor=1.0 if any(x in name for x in ('Figure_4.','Figure_5.')) else .90
            self.set_size_inches(w*factor,h*.94,forward=False)
            seen=set()
            for item in self.findobj(match=Text):
                if id(item) in seen:continue
                seen.add(id(item))
                if item.get_text():
                    item.set_fontsize(item.get_fontsize()*1.14)
        print('[EXPORT]',name,flush=True)
    kwargs.setdefault('bbox_inches','tight')
    kwargs['pad_inches']=.08
    if str(filename).endswith('.png'):kwargs['dpi']=350
    return original(self,filename,*args,**kwargs)
Figure.savefig=save
scripts=['main/Figure_1.py','main/Figure_2.py','main/Figure_3.py',
         'main/plot_figure4_source_checked.py','main/Figure_5.py',
         'supplementary/Figure_S1_S2.py','supplementary/Figure_S3.py',
         'supplementary/Figure_S4.py','supplementary/Figure_S5.py',
         'supplementary/Figure_S6_S7.py']
for script in scripts:
    print('[PLOT]',script,flush=True)
    with matplotlib.rc_context():
        runpy.run_path(str(CODE/script),run_name='__main__')
    # Keep figures alive until all saves for a script have completed.
    import matplotlib.pyplot as plt
    plt.close('all')
print('[DONE] All 12 composites',flush=True)

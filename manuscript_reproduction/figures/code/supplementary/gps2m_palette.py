"""GPS-2M figure semantics v1.0. Shared visual encoding for all final figures.

For signed effects or growth deltas, gold represents NEGATIVE/decreased,
off-white represents ZERO and purple represents POSITIVE/increased.
Categorical identity uses shape/line style or the separate categorical palette.
Infeasible states use hatching, missing outcomes use a grey mask; neither is zero.
"""
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
INK='#24172E'
POSITIVE='#56218A'
POSITIVE_LIGHT='#9C6BBA'
NEGATIVE='#B77B21'
NEGATIVE_LIGHT='#E8C77B'
ZERO='#F8F6F8'
GREY='#B2ABB5'
GRID='#E9E3EC'
TEAL='#167985'  # categorical identity ONLY; never represents signed direction
BG='#FFFFFF'
DIVERGING = LinearSegmentedColormap.from_list(
    'gps2m_negative_gold_positive_purple',
    [NEGATIVE,'#E7C178',ZERO,'#C0A5D5',POSITIVE], N=256)
DIVERGING.set_bad(GREY)

def signed_color(value, threshold=0):
    if value > threshold: return POSITIVE
    if value < -threshold: return NEGATIVE
    return GREY

def signed_norm(bound):
    return TwoSlopeNorm(vmin=-abs(bound),vcenter=0,vmax=abs(bound))

def apply_style(plt):
    plt.rcParams.update({
        'font.family':'DejaVu Sans','font.size':9.8,'axes.labelsize':10.5,
        'axes.edgecolor':'#AAA0AF','axes.labelcolor':INK,
        'axes.linewidth':.85,'xtick.color':INK,'ytick.color':INK,
        'xtick.labelsize':8.8,'ytick.labelsize':8.7,'legend.fontsize':8.2,
        'figure.facecolor':'white','axes.facecolor':'white',
        'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white',
    })

# Identity colours never encode positive/negative direction.
CATEGORY_PURPLE = POSITIVE
CATEGORY_VIOLET = '#9470B8'
CATEGORY_TEAL = TEAL
CATEGORY_TEAL_LIGHT = '#6DB4BB'
CATEGORY_GREY = '#7F7987'

from matplotlib.colors import LinearSegmentedColormap
SEQUENTIAL_PURPLE = LinearSegmentedColormap.from_list(
    'gps2m_sequential_purple',
    ['#F8F6FA','#E8DBF0','#BD99D1','#8750AA','#451564'], 256)

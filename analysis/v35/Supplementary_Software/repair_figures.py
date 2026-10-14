"""Only Fig3 scale and ED5 legend placement change; all plotted values preserved."""
from pathlib import Path
import importlib.util,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent.parent;ROOT=H.parents[1]
OLD=H.parent/'submission_ready_20260921_nmi'
src=(OLD/'internal/make_figures.py').read_text(encoding='utf-8')
head=src[:src.index('for name in [')]
code=src[src.index('# Fig3:'):src.index('# Fig4:')]
# Local source data, no writes into source figures or previous deliveries.
head=head[:head.index('def read(name):')]+'def read(name):\n    return pd.read_csv(DATA/name)\n'
code=code.replace('126/25.4','137/25.4').replace('bottom=.10,top=.88','bottom=.23,top=.90')
code=code.replace("arr=np.array(rows);hm.imshow", "arr=np.array(rows);im=hm.imshow")
code=code.replace("save(fig,'fig2_dissociation_and_gate')", """pos=hm.get_position()
cax=fig.add_axes([pos.x0,.10,pos.width,.017])
cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[0,.08,.16])
cb.set_label('Δ Brier (model − MD) · positive = worse',fontsize=6.2,labelpad=3)
cb.ax.tick_params(labelsize=6,length=2)
save(fig,'fig2_dissociation_and_gate')""")
ns={'__file__':str(__file__)};exec(compile(head,'figure_header','exec'),ns)
ns['events']=__import__('pandas').read_csv(H/'Source_Data/contact_forecast_contrasts.csv')
exec(compile(code,'figure3','exec'),ns)
spec=importlib.util.spec_from_file_location('old_concise',ROOT/'submission_NMI/figures/final_v5/make_concise_revision.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
f=mod.ed5();before=mod.plotted_data(f)
for t in list(f.texts):
 if t.get_text() in ('b  Reference audit (n = 82)','Whiskers: 95% CI'):t.remove()
assert len(f.legends)>=2
f.legends[1].set_bbox_to_anchor((.515,.09))
f.legends[1].set_ncols(2)
f.legends[1].set_title('Reference audit (n = 82) · whiskers: 95% CI',prop={'size':5.8})
assert before==mod.plotted_data(f)
for ext in ('svg','pdf','png'):
 kw={'dpi':300}
 if ext=='pdf':kw['metadata']={'Creator':'','Producer':''}
 f.savefig(H/f'figures/final_v5/ed5_learned_order_and_temporal_support.{ext}',**kw)
plt.close(f)
(H/'internal/FIGURE_REPAIR.json').write_text(json.dumps({'backend':'Python','Fig3':'color scale and direction; unchanged numeric matrix','ED5':'legend relocated to right panel; plotted-data signature identical','Fig2':'untouched'},indent=2))

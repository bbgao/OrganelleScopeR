from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import json
root=Path(__file__).resolve().parents[1]
out=root/'figures';out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(10,6.8));ax.set_xlim(0,10);ax.set_ylim(0,6.8);ax.axis('off')
def box(x,y,w,h,title,body,fill='#f1f5f8'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.06,rounding_size=0.04',facecolor=fill,edgecolor='#60717e',linewidth=.9))
 ax.text(x+w/2,y+h-.18,title,ha='center',va='top',fontweight='bold',fontsize=10.5)
 ax.text(x+w/2,y+.16,body,ha='center',va='bottom',fontsize=9.5,linespacing=1.4)
def arrow(a,b):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=12,color='#53616a',linewidth=1.2))
ax.text(0,6.55,'OrganelleScopeR workflow',fontsize=16,fontweight='bold')
box(.1,5.05,3,.95,'Normalized measurements','Proteins × fractionated samples')
box(3.5,5.05,3,.95,'Sample metadata','Condition · replicate · fraction')
box(6.9,5.05,3,.95,'Feature annotations','Protein IDs · genes · localization')
for x in [1.6,5,8.4]:arrow((x,5),(5,4.7))
box(2,3.75,6,.85,'Validate and align identifiers','Preserve values and missingness · record input provenance','#e7edf2')
arrow((5,3.7),(5,3.35))
box(.1,2.25,3,1.1,'Explore profiles','PCA / UMAP / t-SNE / MDS / LDA\nOrganelle and marker views')
box(3.5,2.25,3,1.1,'Screen redistribution','Paired MR scores\nControl-reference assignments')
box(6.9,2.25,3,1.1,'Inspect fraction shifts','Any two fractions A and B\nOrganelle or custom components')
arrow((3,3.75),(1.6,3.4));arrow((7,3.75),(8.4,3.4))
for x in [1.6,5,8.4]:arrow((x,2.2),(5,1.85))
box(1.25,.8,7.5,.95,'Interpret and export','Local ORA / movement-strength GSEA · CSV tables\nRDS data bundle · settings · gene sets · R session','#e7edf2')
ax.text(5,.22,'Fractionation changes support candidate biochemical redistribution, not proof of physical translocation.',ha='center',fontsize=9,color='#444')
fig.tight_layout(pad=.3)
for ext in ['png','pdf','svg']:fig.savefig(out/f'Figure_1_workflow.{ext}',dpi=300,bbox_inches='tight')
plt.close(fig)
x=pd.read_csv(root/'inst/extdata/expression.csv',index_col=0)
pdmeta=pd.read_csv(root/'inst/extdata/sample_metadata.csv');fd=pd.read_csv(root/'inst/extdata/feature_metadata.csv')
fr=['1K','3K','6K','12K','24K','80K'];conds=['Control','Treatment'];cols=['#2d6b9a','#c86836']
av={c:np.array([x.loc[:,pdmeta.loc[(pdmeta.Treatments==c)&(pdmeta.Fraction==f),'sampleid']].mean(axis=1) for f in fr]).T for c in conds}
fig,axes=plt.subplots(2,2,figsize=(10,7.2),gridspec_kw={'height_ratios':[1,1.1]})
examples=[(0,'A  Planted profile redistribution'),(60,'B  Planted abundance-only change'),(140,'C  Background example')]
for ax,(i,title) in zip([axes[0,0],axes[0,1],axes[1,0]],examples):
 for c,color in zip(conds,cols):
  for r in [1,2,3]:
   sids=[f'{c}_R{r}_F{f}' for f in fr]
   ax.plot(range(6),x.iloc[i][sids],color=color,alpha=.25,lw=.8)
  ax.plot(range(6),av[c][i],color=color,lw=1.8,marker='o',ms=4,label=c)
 ax.set(title=title,xticks=range(6),xticklabels=fr,xlabel='Fraction',ylabel='Synthetic normalized value')
 ax.text(.98,.04,x.index[i],transform=ax.transAxes,ha='right',fontsize=9)
 ax.grid(axis='y',alpha=.18)
axes[0,0].legend(frameon=False,fontsize=9)
sel=np.r_[np.arange(12),np.arange(60,72)]
delta=av['Treatment']-av['Control'];im=axes[1,1].imshow(delta[sel],aspect='auto',cmap='RdBu_r',vmin=-1.7,vmax=1.7)
axes[1,1].set(title='D  Constructed condition differences',xticks=range(6),xticklabels=fr,xlabel='Fraction',yticks=[5.5,17.5],yticklabels=['Profile shift\n12 proteins','Abundance only\n12 proteins'])
axes[1,1].axhline(11.5,color='white',lw=1.5)
cbar=fig.colorbar(im,ax=axes[1,1],pad=.025,shrink=.8);cbar.set_label('Treatment − control',fontsize=9)
fig.tight_layout(pad=1.5)
for ext in ['png','pdf','svg']:fig.savefig(out/f'Figure_2_synthetic_profiles.{ext}',dpi=300,bbox_inches='tight')
plt.close(fig)
score=delta[:,1]-delta[:,2]
metrics={'fixture_proteins':240,'fixture_samples':36,'planted_shape_shift_proteins':12,'planted_abundance_only_proteins':12,
 'median_fraction_shift_planted_shape':float(np.median(score[:12])),
 'median_fraction_shift_abundance_only':float(np.median(score[60:72])),
 'mean_absolute_centered_delta_shape':float(np.mean(np.abs(delta[:12]-delta[:12].mean(axis=1)[:,None]))),
 'mean_absolute_centered_delta_abundance':float(np.mean(np.abs(delta[60:72]-delta[60:72].mean(axis=1)[:,None]))),
 'note':'Fixture arithmetic in Python; not R MR, SVM or enrichment validation.'}
(out/'synthetic_fixture_metrics.json').write_text(json.dumps(metrics,indent=2))
print(json.dumps(metrics,indent=2))

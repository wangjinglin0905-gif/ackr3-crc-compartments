from pathlib import Path
import pandas as pd, numpy as np, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
(ROOT/'Figures').mkdir(exist_ok=True)
r=pd.read_csv(ROOT/'S1_Data/compartment_tests.csv'); s=pd.read_csv(ROOT/'S1_Data/state_tests_all.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':9})
cohorts=['GSE132465','GSE144735_core','GSE178341_unsorted']; labels=['SMC','KUL core','Pelka']
rows=[]
def save(fig,name):
    for ext in ['png']:fig.savefig(ROOT/'Figures'/f'{name}.{ext}',dpi=300,facecolor='white')
    fig.savefig(ROOT/'Figures'/f'{name}.tiff',dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'})
    plt.close(fig)
fig,axs=plt.subplots(3,1,figsize=(7.1,7.4))
for j,(comp,title) in enumerate(zip(['fibroblast-epithelial','endothelial-epithelial','endothelial-fibroblast'],['Fibroblast minus epithelial','Endothelial minus epithelial','Endothelial minus fibroblast'])):
    ax=axs[j]
    for i,co in enumerate(cohorts):
        for off,method,c,mark,lab in [(.13,'observed_Dge2000','#777777','o','Observed in retained cells'),(-.13,'rarefied_2000','#0072B2','s','Expected at 2,000 UMIs')]:
            x=r[(r.cohort==co)&(r.method==method)&(r.comparison==comp)].iloc[0]
            mean,lo,hi=np.array([x['mean'],x.ci_low,x.ci_high])*100
            ax.errorbar(mean,2-i+off,xerr=[[mean-lo],[hi-mean]],fmt=mark,color=c,capsize=3,ms=5,label=lab if i==0 and j==0 else None)
            rows.append(dict(figure=1,panel=chr(97+j),cohort=co,method=method,comparison=comp,n=int(x.n),mean=mean,ci_low=lo,ci_high=hi,unit='percentage points',q=x.q_BH_3))
        ax.text(1.015,2-i,f'n = {int(x.n)}',transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=9)
    ax.set_yticks([2,1,0],labels);ax.set_ylim(-.45,2.45);ax.axvline(0,color='black',ls=':',lw=.7)
    ax.set_title(title,loc='left',fontsize=10,pad=7);ax.text(-.16,1.06,chr(97+j),transform=ax.transAxes,fontsize=12,fontweight='bold')
    ax.set_xlabel('Paired detection difference (pp)');ax.grid(axis='x',alpha=.13)
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.006),ncol=2,frameon=False,fontsize=9)
fig.subplots_adjust(left=.18,right=.85,top=.94,bottom=.11,hspace=.73)
save(fig,'Fig1')
fig,axs=plt.subplots(2,1,figsize=(7.1,5.8),sharex=True)
for j,method in enumerate(['CP10K','depth_matched_CP10K']):
    ax=axs[j]
    for i,co in enumerate(cohorts):
        x=s[(s.cohort==co)&(s.method==method)&(s.module=='iCAF')].iloc[0];m=x['mean']
        ax.errorbar(m,2-i,xerr=[[m-x.ci_low],[x.ci_high-m]],fmt='o',color=['#777777','#009E73'][j],capsize=4,ms=6)
        ax.text(1.025,2-i,f'n = {int(x.n)}\nq = {x.q_BH_3:.3g}',transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=8.5)
        rows.append(dict(figure=3,panel=chr(97+j),cohort=co,method=method,comparison='ACKR3 detected minus undetected',n=int(x.n),mean=m,ci_low=x.ci_low,ci_high=x.ci_high,unit='iCAF CP10K',q=x.q_BH_3))
    ax.set_yticks([2,1,0],labels);ax.set_ylim(-.5,2.5);ax.set_xlim(-1.3,3.05);ax.axvline(0,color='black',ls=':',lw=.7);ax.grid(axis='x',alpha=.13)
    ax.set_title(['All eligible fibroblasts','Within-subtype depth matched'][j],loc='left',fontsize=10,pad=8);ax.text(-.18,1.05,chr(97+j),transform=ax.transAxes,fontweight='bold',fontsize=12)
    ax.set_xlabel('iCAF score difference (CP10K)');ax.tick_params(labelbottom=True)
fig.subplots_adjust(left=.18,right=.78,top=.91,bottom=.12,hspace=.65)
save(fig,'Fibroblast_matching')
pd.DataFrame(rows).to_csv(ROOT/'Figures/plot_values_fig1_matching.csv',index=False,encoding='utf-8-sig')


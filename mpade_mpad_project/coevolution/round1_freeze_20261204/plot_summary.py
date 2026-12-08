"""Plot dataset depth and predicted contacts using the frozen decision files."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

p=Path(__file__).resolve().parent
cohorts=[p.parent/'round1_stage1_01',p/'reviewed_union',p/'fungal_p450_background']
depth=[json.loads((q/'analysis/decision.json').read_text())['Neff_over_L'] for q in cohorts]
data=json.loads((p/'background_validation.json').read_text())['structure']['top_contacts']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(9.6,2.65),gridspec_kw={'width_ratios':[1.18,1]})
fig.subplots_adjust(wspace=.40,left=.155,right=.975,bottom=.23,top=.81)
a.barh([2,1,0],depth,color=['#82939b','#5c747c','#216e64'],height=.48)
a.set_yticks([2,1,0],['RefSeq fusion','Evidence union','Fungal P450'])
a.set_xlim(0,.54);a.set_ylim(-.55,2.55);a.axvline(.30,linestyle='--',c='#525e64',lw=1)
a.text(.30,2.55,'0.30',ha='center',va='bottom',size=8,color='#3b464a')
for y,d in zip([2,1,0],depth):
    a.text(d+.008,y,f'{d:.3f}',va='center',size=9)
a.set_xlabel('Effective sequences per model position')
a.set_title('Alignment depth',loc='left',fontweight='bold',pad=16)
k=[20,50,100]; idx=np.arange(3)
for offset,name,label,col in [(-.19,'MIp','MIp','#82939b'),(.19,'CN','DCA','#216e64')]:
    v=[100*data[name][str(n)]['contacts']/n for n in k]
    b.bar(idx+offset,v,width=.34,color=col,label=label)
    for i,h,n in zip(idx,v,k): b.text(i+offset,h+3,f"{data[name][str(n)]['contacts']}/{n}",ha='center',size=7)
b.set_ylim(0,100);b.set_xticks(idx,['Top 20','Top 50','Top 100']);b.set_ylabel('Predicted contacts (%)')
b.set_title('Contact in AF-I7LRH3-F1 v6',loc='left',fontweight='bold',pad=16)
b.legend(loc='upper right',ncol=2,frameon=False,borderpad=0,fontsize=8,handlelength=1)
for ax in (a,b):ax.tick_params(length=3,color='#83909a')
fig.savefig(p/'round1_summary.png',dpi=190,bbox_inches='tight',facecolor='white')

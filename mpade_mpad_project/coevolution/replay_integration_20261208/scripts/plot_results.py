"""Standalone scientific plots; different cohorts are descriptive, not a benchmark."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from structure_utils import pdb_residues

RUN=Path(__file__).resolve().parents[1];OUT=RUN/'results/figures'
COLORS={'TamI':'#3a7ba8','TxtC':'#da8a42','RosC':'#5b9660','MpaD':'#9367a6'}


def save(fig,name):
    fig.savefig(OUT/(name+'.png'),dpi=190,bbox_inches='tight')
    fig.savefig(OUT/(name+'.svg'),bbox_inches='tight')
    plt.close(fig)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    summary=pd.read_csv(RUN/'results/four_system_summary.csv')
    contact=pd.read_csv(RUN/'results/structure/four_system_contact_summary.csv')
    fig,axes=plt.subplots(1,2,figsize=(12.2,4.6),layout='constrained')
    x=np.arange(4)
    for shift,(k,c) in enumerate([(20,'#a6bddb'),(50,'#4d8ab3'),(100,'#15496d')]):
        y=summary[f'Top{k}_intersection'].to_numpy()/k
        axes[0].bar(x+(shift-1)*.25,y,width=.23,color=c,label=f'Top{k}')
        for i,(v,n) in enumerate(zip(y,summary[f'Top{k}_intersection'])):
            axes[0].text(i+(shift-1)*.25,v+.012,f'{n}/{k}',ha='center',fontsize=8,rotation=90)
    axes[0].set(xticks=x,xticklabels=summary.system,ylim=(0,.53),ylabel='MIp / DCA intersection fraction',title='A  Agreement within each eligible pair pool')
    axes[0].legend(frameon=False,ncol=3,loc='upper right',fontsize=8)
    for shift,(selection,c,label) in enumerate([('MIp_top50','#5b9bbd','MIp Top50'),('DCA_top50','#e4a65d','DCA Top50'),('consensus_top50','#8ab68b','Top50 intersection')]):
        subset=contact[contact.selection==selection].set_index('system').loc[summary.system]
        axes[1].bar(x+(shift-1)*.25,subset.fraction,width=.23,color=c,label=label)
        for i,row in enumerate(subset.itertuples()):
            axes[1].text(i+(shift-1)*.25,row.fraction+.018,f'{row.contacts}/{row.evaluable}',ha='center',fontsize=8,rotation=90)
    axes[1].set(xticks=x,xticklabels=['TamI\n6XA2 A','TxtC\n6F0B A','RosC\n9VGM A','MpaD*\nAF v6 A'],
                ylim=(0,1.18),ylabel='Contacts / evaluable pairs (heavy atoms <=5 A)',title='B  Geometry of each selection')
    axes[1].legend(frameon=False,fontsize=8,ncol=1,loc='upper right')
    fig.suptitle('Descriptive comparison of four different P450 cohorts',fontsize=13)
    fig.supxlabel('* Predicted structure; other structures are experimental. MI estimators and weighting conventions differ.',fontsize=9)
    save(fig,'four_system_comparison')

    pairs=pd.read_csv(RUN/'results/structure/MpaD_consensus12_verified.tsv',sep='\t')
    labels=[f'{r.aa_i}{r.ref_i}-{r.aa_j}{r.ref_j}' for r in pairs.itertuples()]
    fig,axes=plt.subplots(1,2,figsize=(11.8,5.5),layout='constrained',gridspec_kw={'width_ratios':[1.5,1]})
    y=np.arange(len(pairs));c=np.where(pairs.contact_le5A==1,'#498f79','#bc7657')
    axes[0].barh(y,pairs.min_heavy_A,color=c,height=.7)
    axes[0].axvline(5,color='#333333',linestyle='--',linewidth=1,label='5 A cutoff')
    axes[0].set(yticks=y,yticklabels=labels,xlabel='Minimum heavy-atom distance (A)',xlim=(0,32),title='A  AF-I7LRH3-F1 v6, chain A')
    axes[0].invert_yaxis();axes[0].legend(frameon=False,fontsize=9)
    for i,row in enumerate(pairs.itertuples()):axes[0].text(row.min_heavy_A+.35,i,f'{row.min_heavy_A:.2f}',va='center',fontsize=9)
    axes[1].scatter(pairs.pLDDT_i,y,color='#597eaa',label='Endpoint i',s=30)
    axes[1].scatter(pairs.pLDDT_j,y,color='#d59a48',marker='s',label='Endpoint j',s=28)
    axes[1].set(yticks=y,yticklabels=[],xlim=(70,101),xlabel='Local confidence (pLDDT)',title='B  Endpoint local confidence')
    axes[1].invert_yaxis();axes[1].grid(axis='x',alpha=.2);axes[1].legend(frameon=False,fontsize=9,loc='lower left')
    fig.suptitle('MpaD-reference consensus: 7 of 12 pairs contact in the predicted model',fontsize=13)
    fig.supxlabel('All 12 frozen Top50-intersection keys recur in the replay. Local pLDDT does not establish functional coupling.',fontsize=9)
    save(fig,'MpaD_consensus12')

    source=pdb_residues(RUN/'results/structure/MpaD_CA.pdb')
    def coordinates(rows):
        xyz=[];previous=None
        for key,r in sorted(rows.items()):
            if previous is not None and key[0]>previous+1:xyz.append([np.nan]*3)
            xyz.append(r['atoms']['CA']);previous=key[0]
        return np.array(xyz)
    a=coordinates(source);fig=plt.figure(figsize=(12,4.3),layout='constrained')
    align=pd.read_csv(RUN/'results/alignment/alignment_summary.csv').set_index('target')
    for n,target in enumerate(['TamI','TxtC','RosC'],1):
        ax=fig.add_subplot(1,3,n,projection='3d');b=coordinates(pdb_residues(RUN/f'results/alignment/{target}_in_MpaD_frame_CA.pdb'))
        ax.plot(a[:,0],a[:,1],a[:,2],color='#b8bcc0',alpha=.65,lw=.75,label='MpaD AF core')
        ax.plot(b[:,0],b[:,1],b[:,2],color=COLORS[target],alpha=.85,lw=.8,label=target)
        ax.set_title(f'{target}: TM={align.loc[target,"TM_score_target_normalized"]:.3f}\nRMSD={align.loc[target,"RMSD_reported_A"]:.2f} A',fontsize=11)
        ax.view_init(elev=22,azim=-65);ax.set_axis_off();ax.set_box_aspect((1,1,1));ax.legend(loc='lower left',fontsize=8,frameon=False)
    fig.suptitle('P450-core structural overlays in the MpaD coordinate frame',fontsize=13)
    fig.supxlabel('CA traces only. TM scores are normalized by the target length; local residue correspondence remains approximate.',fontsize=9)
    save(fig,'P450_structural_overlays')
    print('Wrote 3 figures in PNG and SVG')


if __name__=='__main__':main()

#!/usr/bin/env python3
"""Draw an explanatory seven-class schematic; no cohort data required."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import analyze_roh_genes as m

# Negative, positive, or not evaluable in each reference.
TRACKS=[('negative','negative'),('positive','negative'),('negative','positive'),('positive','positive'),('positive','unknown'),('unknown','positive'),('unknown','negative')]
TITLES=['Neither','GRCh38 only','CHM13 only','Both','GRCh38 ROH / CHM13 unknown','CHM13 ROH / GRCh38 unknown','Indeterminate']
NOTES=['Both evaluable; neither ROH-positive.','Both evaluable; only GRCh38 positive.','Both evaluable; only CHM13 positive.','Both evaluable and ROH-positive.','GRCh38 positive; CHM13 not evaluable.','CHM13 positive; GRCh38 not evaluable.','No evaluable positive; ≥1 unknown.']

def legend(out,dpi=300):
    out=Path(out); out.parent.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'svg.fonttype':'none','pdf.fonttype':42,'font.size':9})
    fig,ax=plt.subplots(figsize=(4.5,9.3)); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis('off')
    ax.text(1,98,'Reference-specific ROH status',fontsize=12,fontweight='bold',va='top')
    for i,((g,c),title,note) in enumerate(zip(TRACKS,TITLES,NOTES)):
        y=91-i*12.1
        ax.add_patch(Rectangle((1,y-1),4,2,facecolor=m.STATE_COLORS[i],edgecolor='none'))
        ax.text(7,y,title,fontsize=9,fontweight='bold',va='center')
        for j,(r,status) in enumerate(zip(m.REFS,[g,c])):
            yy=y-3.1-j*2.7
            ax.text(1,yy+0.65,r,fontsize=7.5,va='center')
            ax.add_patch(Rectangle((20,yy),77,1.3,facecolor='#e5e7eb',edgecolor='none'))
            if status=='unknown':
                ax.add_patch(Rectangle((54,yy),34,1.3,facecolor='#a0a0a0',edgecolor='#777777',hatch='///',linewidth=.3))
            else:
                ax.add_patch(Rectangle((47 if status=='positive' else 24,yy),43 if status=='positive' else 24,1.3,facecolor='#75bbdc',edgecolor='none'))
            ax.add_patch(Rectangle((65,yy-.45),12,2.2,facecolor='none',edgecolor='#7442a8',linewidth=1.2))
        ax.text(1,y-7.5,note,fontsize=7.2,va='top')
    for x,c,l,hatch in [(1,'#75bbdc','ROH',''),(27,'white','Gene',''),(53,'#a0a0a0','Not evaluable','///')]:
        ax.add_patch(Rectangle((x,3.8),5,1.6,facecolor=c,edgecolor='#7442a8' if l=='Gene' else '#777777' if hatch else 'none',linewidth=1,hatch=hatch))
        ax.text(x+6,4.6,l,fontsize=7.5,va='center')
    ax.text(1,1,'Schematics, not actual loci. Unknown does not mean gene absent.',fontsize=6.9)
    fig.subplots_adjust(left=.025,right=.99,top=.99,bottom=.01); m.savefig(fig,out,dpi)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--out',type=Path,required=True,help='Output stem, no extension'); p.add_argument('--dpi',type=int,default=300); a=p.parse_args(); legend(a.out,a.dpi)

#!/usr/bin/env python3
"""Run V2 gene detection, statistics and configured plots."""
import argparse, subprocess, sys
from pathlib import Path
import analyze_roh_genes as m

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',required=True); p.add_argument('--out',type=Path)
    p.add_argument('--stage',choices=['all','inventory'],default='all'); p.add_argument('--permutations',type=int)
    p.add_argument('--skip-detailed-plots',action='store_true'); p.add_argument('--plot-dpi',type=int)
    a=p.parse_args(); cfg=m.load_config(a.config); q=cfg['analysis']; root=Path(a.out or cfg['output_dir']).resolve(); here=Path(__file__).resolve().parent
    cmd=[sys.executable,'-u',str(here/'analyze_roh_genes.py'),'--config',str(Path(a.config).resolve()),'--out',str(root),'--stage',a.stage]
    if a.permutations is not None: cmd+=['--permutations',str(a.permutations)]
    subprocess.run(cmd,check=True)
    if not a.skip_detailed_plots:
        for t in q.get('plot_thresholds',[q['primary_threshold']]):
            m.check(t in q['thresholds'],f'Plot threshold {t} not in analysis')
            subprocess.run([sys.executable,'-u',str(here/'plot_roh_gene_details.py'),'--run-dir',str(root),'--threshold',str(t),'--dpi',str(a.plot_dpi or q.get('detailed_plot_dpi',300))],check=True)
    subprocess.run([sys.executable,str(here/'plot_state_legend.py'),'--out',str(root/'05_figures/legend_seven_classes'),'--dpi',str(a.plot_dpi or q.get('detailed_plot_dpi',300))],check=True)
    print('V2 COMPLETE:',root,flush=True)
if __name__=='__main__': main()

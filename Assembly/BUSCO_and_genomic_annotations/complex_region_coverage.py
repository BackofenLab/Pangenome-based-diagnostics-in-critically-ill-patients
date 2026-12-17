#!/usr/bin/env python3
"""
Complex-region coverage: GIAB v3.6 reference-stratified difficult-region benchmarking.

Runs independently from annotation coverage. Baseline produces:
    - input-coordinate QC, primary-chromosome interval summaries
    - difficult/easy complement diagnostics
    - category-overlap table, CHM13 vs GRCh38 summaries
    - optional chromosome-level GRAPH metrics joined to annotation fractions
    - optional GFA REFERENCE W-interval presence (NOT reconstruction fidelity)

When annotation coverage finishes, rerun with --coverage-root PATH to add per-haplotype
assembly-to-LINEAR-reference regional alignment coverage from *.covered.bed.
That metric is NOT graph-specific assembly recovery.

No attempt is made to liftover coordinates or to claim CHM13/GRCh38 intervals
are homologous. No GIAB category overlap is assumed to be exclusive.

Python >= 3.9, standard library; matplotlib optional for plots.
"""
import argparse
import csv
import gzip
import logging
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
CHROM_SET = set(CHROMS)
REFS = ('CHM13', 'GRCh38')
CATEGORIES = [
    ('segdups', 'Segmental duplications', 'segdups'),
    ('tandem_repeats', 'Tandem repeats', 'AllTandemRepeats'),
    ('satellites', 'Satellite regions (GIAB slop5)', 'satellites_slop5'),
    ('low_mappability', 'Low mappability', 'lowmappabilityall'),
    ('all_difficult', 'All difficult regions', 'alldifficultregions'),
    ('not_difficult', 'Not in all difficult regions', 'notinalldifficultregions'),
]
CATEGORY_KEYS = [c[0] for c in CATEGORIES]
CATEGORY_LABEL = {c[0]: c[1] for c in CATEGORIES}
LOG = logging.getLogger('complex_regions')
W_HEADER = re.compile(rb'^W\t([^\t]+)\t([^\t]+)\t([^\t]+)\t([^\t]+)\t([^\t]+)\t')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--bed-root', type=Path, required=True)
    p.add_argument('--chm13-fai', type=Path, required=True)
    p.add_argument('--grch38-fai', type=Path, required=True)
    p.add_argument('--outdir', type=Path, default=Path('complex_region_results'))
    p.add_argument('--chrom-stats', type=Path, default=None,
                   help='Optional whole-chromosome graph statistics table.')
    p.add_argument('--with-walks', action='store_true',
                   help='Scan both primary GFAs for W records belonging to the REFERENCE sample; may take substantial I/O time.')
    p.add_argument('--chm13-gfa', type=Path, default=None)
    p.add_argument('--grch38-gfa', type=Path, default=None)
    p.add_argument('--coverage-root', type=Path, default=None,
                   help='Optional completed annotation coverage result directory containing genes/{REF}/*_hap*.covered.bed.')
    p.add_argument('--expected-haplotypes', type=int, default=None)
    p.add_argument('--allow-incomplete-coverage', action='store_true', help='Explore partial annotation coverage output (not publication-ready).')
    p.add_argument('--no-plots', action='store_true')
    args = p.parse_args()
    if args.with_walks and (args.chm13_gfa is None or args.grch38_gfa is None):
        p.error('--with-walks requires both GFA inputs')
    if args.coverage_root is not None and not args.allow_incomplete_coverage and (args.expected_haplotypes is None or args.expected_haplotypes < 1):
        p.error('Specify a positive --expected-haplotypes for coverage analysis')
    return args


def writer(path, columns, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(data)
    LOG.info('Wrote %s (%d rows)', path.name, len(data))


def canonical(chrom):
    chrom = str(chrom).strip()
    if chrom.startswith('chr'):
        return chrom if chrom in CHROM_SET else None
    new = 'chr' + chrom
    return new if new in CHROM_SET else None


def read_fai(path):
    if not path.is_file():
        raise FileNotFoundError(f'Missing reference FAI {path}. Run: samtools faidx <reference.fa>')
    sizes, original = {}, {}
    with path.open() as f:
        for lineno, line in enumerate(f, 1):
            x = line.rstrip('\n').split('\t')
            if len(x) < 2:
                raise ValueError(f'{path}:{lineno}: malformed FAI')
            chrom = canonical(x[0])
            if chrom is None:
                continue
            size = int(x[1])
            if size <= 0 or chrom in sizes:
                raise ValueError(f'{path}: invalid or duplicate primary chrom {chrom}')
            sizes[chrom] = size
            original[chrom] = x[0]
    missing = CHROM_SET.difference(sizes)
    if missing:
        raise ValueError(f'{path}: missing primary chromosomes: {sorted(missing)}')
    return sizes, original


def merge_intervals(ivs):
    """Union zero-based, half-open intervals; also merge adjacent intervals."""
    if not ivs:
        return []
    ivs.sort()
    result = [ivs[0]]
    for s, e in ivs[1:]:
        a, b = result[-1]
        if s <= b:
            if e > b:
                result[-1] = (a, e)
        else:
            result.append((s, e))
    return result


def total_bp(ivs):
    return sum(e-s for s, e in ivs)


def intersection_bp(a, b):
    """Intersect two disjoint sorted interval sets, in O(len(a)+len(b))."""
    i = j = n = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if e > s:
            n += e - s
        if a[i][1] <= b[j][1]:
            i += 1
        else:
            j += 1
    return n


def union_two(a, b):
    """Union two already merged sets without mutating the inputs."""
    return merge_intervals(a + b)


def open_bed(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else path.open('rt')


def read_bed(path, sizes, *, label, allow_empty=False):
    """Validate BED and return merged intervals for primary chromosomes only."""
    if not path.is_file():
        raise FileNotFoundError(f'Missing BED: {path}')
    if path.stat().st_size == 0 and not allow_empty:
        raise ValueError(f'Empty annotation BED: {path}')
    ivs = defaultdict(list)
    qc = dict(source=label, file=path.name, rows=0, accepted_primary_rows=0,
              skipped_nonprimary_rows=0, input_primary_bp=0, merged_primary_bp=0,
              merged_intervals=0)
    with open_bed(path) as f:
        for lineno, line in enumerate(f, 1):
            if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                continue
            x = line.rstrip('\n').split('\t')
            if len(x) < 3:
                raise ValueError(f'{path}:{lineno}: BED requires at least 3 TAB-separated fields')
            qc['rows'] += 1
            chrom = canonical(x[0])
            if chrom is None:
                qc['skipped_nonprimary_rows'] += 1
                continue
            try:
                start, end = int(x[1]), int(x[2])
            except ValueError as ex:
                raise ValueError(f'{path}:{lineno}: non-integer BED position') from ex
            if start < 0 or end <= start or end > sizes[chrom]:
                raise ValueError(f'{path}:{lineno}: invalid [{start},{end}) on {chrom}, length={sizes[chrom]}. '
                                 'Check reference assembly/version and BED 0-based coordinates.')
            qc['accepted_primary_rows'] += 1
            qc['input_primary_bp'] += end - start
            ivs[chrom].append((start, end))
    for chrom in list(ivs):
        ivs[chrom] = merge_intervals(ivs[chrom])
        qc['merged_primary_bp'] += total_bp(ivs[chrom])
        qc['merged_intervals'] += len(ivs[chrom])
    LOG.info('%s: primary %.1f Mb (%d merged intervals, %d non-primary records)',
             label, qc['merged_primary_bp']/1e6, qc['merged_intervals'], qc['skipped_nonprimary_rows'])
    return ivs, qc


def build_reference_baseline(ref, sizes, root):
    cats, qcrows = {}, []
    for key, name, suffix in CATEGORIES:
        path = root / ref / f'{ref}_{suffix}.bed.gz'
        regions, qc = read_bed(path, sizes, label=f'{ref}:{key}')
        cats[key] = regions
        qcrows.append(qc)
    return cats, qcrows


def region_baseline(ref, sizes, cats):
    rows, summary = [], []
    genome_bp = sum(sizes.values())
    for key in CATEGORY_KEYS:
        total = 0
        n_regions = 0
        for chrom in CHROMS:
            intervals = cats[key].get(chrom, [])
            bp = total_bp(intervals)
            nr = len(intervals)
            total += bp
            n_regions += nr
            rows.append(dict(reference=ref, category=key, chromosome=chrom,
                             reference_bp=sizes[chrom], region_bp=bp, region_intervals=nr,
                             fraction_of_chromosome=round(bp/sizes[chrom], 9),
                             percent_of_chromosome=round(100*bp/sizes[chrom], 5)))
        summary.append(dict(reference=ref, category=key,
                            category_name=CATEGORY_LABEL[key], reference_bp=genome_bp,
                            region_bp=total, region_intervals=n_regions,
                            fraction_of_primary_reference=round(total/genome_bp, 9),
                            percent_of_primary_reference=round(100*total/genome_bp, 5)))
    return rows, summary


def calculate_overlaps(ref, sizes, cats):
    rows = []
    keys = CATEGORY_KEYS
    for i, key_a in enumerate(keys):
        for key_b in keys[i+1:]:
            ab = sum(intersection_bp(cats[key_a].get(c, []), cats[key_b].get(c, [])) for c in CHROMS)
            aa = sum(total_bp(cats[key_a].get(c, [])) for c in CHROMS)
            bb = sum(total_bp(cats[key_b].get(c, [])) for c in CHROMS)
            union = aa + bb - ab
            rows.append(dict(reference=ref, category_a=key_a, category_b=key_b,
                             bp_a=aa, bp_b=bb, intersection_bp=ab,
                             union_bp=union, jaccard=(round(ab/union, 7) if union else 'NA')))
    all_union = {c: union_two(cats['all_difficult'].get(c, []), cats['not_difficult'].get(c, [])) for c in CHROMS}
    overlap = sum(intersection_bp(cats['all_difficult'].get(c, []), cats['not_difficult'].get(c, [])) for c in CHROMS)
    missing = sum(sizes[c] - total_bp(all_union[c]) for c in CHROMS)
    checks = dict(reference=ref, difficult_non_difficult_overlap_bp=overlap,
                  reference_bp_not_in_either_category=missing,
                  complete_disjoint_partition=(overlap == 0 and missing == 0))
    if overlap or missing:
        LOG.warning('%s all/not-difficult not exact complements: overlap=%d bp, neither=%d bp (not automatically an error)',
                    ref, overlap, missing)
    return rows, checks


def scan_reference_w_gfa(gfa, ref, sizes):
    """Reference W record coordinate PRESENCE only. Not a sequence validator."""
    if not gfa.is_file():
        raise FileNotFoundError(f'No GFA for --with-walks: {gfa}')
    LOG.info('Scanning full GFA for %s reference W intervals: %s', ref, gfa)
    intervals = defaultdict(list)
    all_w = reference_w = invalid = 0
    opener = gzip.open if str(gfa).endswith('.gz') else open
    with opener(gfa, 'rb') as fh:
        for line in fh:
            if not line.startswith(b'W\t'):
                continue
            all_w += 1
            # We only need 6 metadata fields; path string is intentionally not decoded.
            match = W_HEADER.match(line)
            if match is None:
                invalid += 1
                continue
            sample, hap, seqid, beg, end = match.groups()
            if sample.decode('utf-8', 'replace') != ref:
                continue
            reference_w += 1
            chrom = canonical(seqid.decode('utf-8', 'replace'))
            if chrom is None:
                continue
            try:
                s = int(beg); e = int(end)
            except ValueError:
                invalid += 1
                continue
            if not 0 <= s < e <= sizes[chrom]:
                raise ValueError(f'{gfa}: reference W interval {chrom}:{s}-{e} exceeds reference FAI length {sizes[chrom]}')
            intervals[chrom].append((s,e))
    if invalid:
        raise ValueError(f'{ref}: {invalid} malformed W entries in {gfa}')
    for chrom in list(intervals):
        intervals[chrom] = merge_intervals(intervals[chrom])
    missing = [c for c in CHROMS if not intervals.get(c)]
    if missing:
        raise ValueError(f'{ref}: no reference W records for primary chromosomes {missing}')
    LOG.info('%s W scan: %d total W, %d reference W, all 24 primary paths found', ref, all_w, reference_w)
    return intervals, dict(reference=ref, input_gfa=gfa.name, total_w_records=all_w,
                           reference_w_records=reference_w, invalid_w_records=invalid)


def compute_covered_rows(ref, sizes, cats, covered, *, sample, hap, source):
    rows = []
    for key in CATEGORY_KEYS:
        sum_denom = sum_num = 0
        for chrom in CHROMS:
            base = cats[key].get(chrom, [])
            b = covered.get(chrom, [])
            denom = total_bp(base)
            numerator = intersection_bp(base, b) if denom else 0
            sum_denom += denom
            sum_num += numerator
            rows.append(dict(reference=ref, sample=sample, haplotype=hap, source=source,
                             category=key, chromosome=chrom, region_bp=denom,
                             covered_bp=numerator, uncovered_bp=denom-numerator,
                             percent_covered=(round(100*numerator/denom, 6) if denom else 'NA')))
        rows.append(dict(reference=ref, sample=sample, haplotype=hap, source=source,
                         category=key, chromosome='PRIMARY_TOTAL', region_bp=sum_denom,
                         covered_bp=sum_num, uncovered_bp=sum_denom-sum_num,
                         percent_covered=(round(100*sum_num/sum_denom, 6) if sum_denom else 'NA')))
    return rows


def coverage_data_paths(coverage_root, ref):
    sub = coverage_root / 'genes' / ref
    if not sub.is_dir():
        raise FileNotFoundError(f'annotation coverage directory not found: {sub}')
    matches = {}
    for path in sorted(sub.glob('*_hap*.covered.bed')):
        m = re.fullmatch(r'([A-Za-z0-9][A-Za-z0-9_.-]*)_hap([12])\.covered\.bed', path.name)
        if not m:
            continue
        key = (m.group(1), m.group(2))
        if key in matches:
            raise ValueError(f'duplicate annotation coverage sample/hap {key} for {ref}')
        matches[key] = path
    return matches


def calculate_coverage(ref, sizes, cats, coverage_root, expected, partial):
    paths = coverage_data_paths(coverage_root, ref)
    if not paths:
        raise ValueError(f'{ref}: no annotation coverage *.covered.bed files under {coverage_root / "genes" / ref}')
    if not partial and len(paths) != expected:
        raise ValueError(f'{ref}: {len(paths)} annotation coverage haplotype BED files, expected {expected}. '
                         'Wait for gene mode to finish or add --allow-incomplete-coverage for QC.')
    LOG.info('%s annotation coverage: %d haplotype coverage BEDs', ref, len(paths))
    rows, input_rows = [], []
    for (sample, hap), path in sorted(paths.items()):
        covered, qc = read_bed(path, sizes, label=f'{ref}:{sample}:hap{hap}', allow_empty=True)
        input_rows.append(qc)
        rows.extend(compute_covered_rows(ref, sizes, cats, covered,
                                         sample=sample, hap=hap,
                                         source='coverage_assembly_to_linear_reference_alignment'))
        del covered
    return rows, input_rows, set(paths)


def coverage_summary(rows):
    groups = defaultdict(list)
    for r in rows:
        if r['region_bp'] > 0 and isinstance(r['percent_covered'], (float, int)):
            groups[(r['reference'], r['category'], r['chromosome'])].append(r)
    result = []
    for (ref, category, chrom), rws in sorted(groups.items()):
        percentages = [float(r['percent_covered']) for r in rws]
        vals = sorted(percentages)
        # Aggregate two different concepts: per-hap mean and base-weighted pooled fraction.
        pooled_denom = sum(r['region_bp'] for r in rws)
        pooled_num = sum(r['covered_bp'] for r in rws)
        result.append(dict(reference=ref, category=category, chromosome=chrom,
                           n_haplotypes=len(rws), reference_region_bp=rws[0]['region_bp'],
                           mean_haplotype_percent=round(statistics.mean(percentages), 6),
                           median_haplotype_percent=round(statistics.median(percentages), 6),
                           min_haplotype_percent=round(min(vals), 6),
                           max_haplotype_percent=round(max(vals), 6),
                           pooled_percent_covered=round(100*pooled_num/pooled_denom, 6),
                           interpretation='linear_reference_alignment_coverage_NOT_graph_recovery'))
    return result


def chromosome_graph_context(path, reference_rows):
    if path is None:
        return []
    if not path.is_file():
        LOG.warning('No chromosome graph stats found at %s; skipping context join', path)
        return []
    lookup = {(r['reference'],r['chromosome']): r for r in reference_rows if r['category'] == 'all_difficult'}
    fields = ['graph', 'chromosome', 'segments', 'links', 'walks', 'ACGT_bp',
              'graph_bp', 'ref_nonN_bp', 'ACGT_expansion_vs_nonN_ref',
              'represented_haplotype_bp', 'segment_N50']
    rows=[]
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            key=(r.get('graph'),r.get('chromosome'))
            if key not in lookup:
                continue
            anno=lookup[key]
            x=dict(reference=key[0], chromosome=key[1],
                   difficult_bp=anno['region_bp'], reference_bp=anno['reference_bp'],
                   percent_difficult=anno['percent_of_chromosome'],
                   NOTE='graph_metrics_are_WHOLE_CHROMOSOME_NOT_region_specific')
            x.update({f: r.get(f,'') for f in fields if f not in ('graph','chromosome')})
            rows.append(x)
    return rows


def plot_figure(path, make):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        LOG.warning('matplotlib unavailable; wrote TSV files but skipped figures')
        return
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none',
                         'axes.spines.top':False,'axes.spines.right':False})
    fig=make(plt)
    if fig is None:
        return
    fig.savefig(path.with_suffix('.svg'), bbox_inches='tight')
    fig.savefig(path.with_suffix('.png'), bbox_inches='tight', dpi=240)
    plt.close(fig)
    LOG.info('Plotted %s', path.stem)


def plot_baseline(rows, outdir):
    data={(r['reference'],r['category'],r['chromosome']):float(r['percent_of_chromosome']) for r in rows}
    def make(plt):
        fig, axes=plt.subplots(2,1,figsize=(16,5.6),sharex=True,layout='constrained')
        for ax,ref in zip(axes,REFS):
            values=[[data.get((ref,k,c),0) for c in CHROMS] for k in CATEGORY_KEYS]
            im=ax.imshow(values, vmin=0, vmax=100, cmap='viridis', aspect='auto')
            ax.set_yticks(range(len(CATEGORY_KEYS)),[CATEGORY_LABEL[k] for k in CATEGORY_KEYS])
            ax.set_title(f'{ref}: annotated fraction of chromosome (GIAB v3.6)')
        axes[-1].set_xticks(range(24),CHROMS,rotation=65,ha='right')
        fig.colorbar(im,ax=axes,orientation='vertical',fraction=0.014,pad=0.016,
                     label='Reference chromosome covered (%)')
        return fig
    plot_figure(outdir/'01_giab_category_fraction_by_chromosome',make)


def plot_regional_coverage(summaries, outdir):
    data={(r['reference'],r['category']):r for r in summaries if r['chromosome']=='PRIMARY_TOTAL'}
    if not data:
        return
    def make(plt):
        fig,ax=plt.subplots(figsize=(11,5),layout='constrained')
        xs=list(range(len(CATEGORY_KEYS)))
        for offset,ref,color in [(-0.18,'CHM13','#2878ad'),(0.18,'GRCh38','#e48a4a')]:
            heights=[float(data[(ref,c)]['mean_haplotype_percent']) if (ref,c) in data else float('nan') for c in CATEGORY_KEYS]
            ax.bar([i+offset for i in xs],heights,width=0.34,label=ref,color=color)
        ax.set_xticks(xs,[CATEGORY_LABEL[k] for k in CATEGORY_KEYS],rotation=25,ha='right')
        ax.set_ylim(0,101)
        ax.set_ylabel('Mean assembly-alignment reference coverage (%)')
        ax.legend(frameon=False)
        ax.set_title('Assembly alignment coverage by GIAB category (NOT graph-specific recovery)')
        return fig
    plot_figure(outdir/'02_alignment_coverage_by_category',make)


def main():
    args=parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s',
                        handlers=[logging.StreamHandler(sys.stderr), logging.FileHandler(args.outdir/'run.log',mode='w')])
    sizes_by_ref={
        'CHM13':read_fai(args.chm13_fai),
        'GRCh38':read_fai(args.grch38_fai),
    }
    all_qc=[]; all_ref_rows=[]; all_summary=[]; all_overlap=[]; all_partition=[]
    all_walk_rows=[]; all_walk_qc=[]; all_coverage=[]; all_coverage_inputs=[]
    coverage_haps={}
    gfas={'CHM13':args.chm13_gfa,'GRCh38':args.grch38_gfa}
    for ref in REFS:
        sizes, originals=sizes_by_ref[ref]
        LOG.info('==== %s: reading GIAB reference annotations ====',ref)
        cats, qc=build_reference_baseline(ref,sizes,args.bed_root)
        all_qc.extend(qc)
        baseline, summary=region_baseline(ref,sizes,cats)
        all_ref_rows.extend(baseline); all_summary.extend(summary)
        overlaps, partition=calculate_overlaps(ref,sizes,cats)
        all_overlap.extend(overlaps);all_partition.append(partition)
        if args.with_walks:
            walk_intervals, walkqc=scan_reference_w_gfa(gfas[ref],ref,sizes)
            all_walk_qc.append(walkqc)
            all_walk_rows.extend(compute_covered_rows(ref,sizes,cats,walk_intervals,
                                                      sample=ref,hap='REFERENCE',
                                                      source='GFA_W_REFERENCE_COORDINATE_PRESENCE_ONLY'))
        if args.coverage_root is not None:
            hap_rows, coverage_input_qc, haps=calculate_coverage(ref,sizes,cats,args.coverage_root,
                                                              args.expected_haplotypes,
                                                              args.allow_incomplete_coverage)
            all_coverage.extend(hap_rows); all_coverage_inputs.extend(coverage_input_qc)
            coverage_haps[ref]=haps
        del cats
    if coverage_haps and coverage_haps['CHM13']!=coverage_haps['GRCh38']:
        raise ValueError('annotation coverage CHM13 and GRCh38 sample/haplotype sets differ. Do not compare until resolved.')

    writer(args.outdir/'01_bed_input_qc.tsv',
           ['source','file','rows','accepted_primary_rows','skipped_nonprimary_rows',
            'input_primary_bp','merged_primary_bp','merged_intervals'],all_qc)
    writer(args.outdir/'02_region_by_chromosome.tsv',
           ['reference','category','chromosome','reference_bp','region_bp',
            'region_intervals','fraction_of_chromosome','percent_of_chromosome'],all_ref_rows)
    writer(args.outdir/'03_region_reference_totals.tsv',
           ['reference','category','category_name','reference_bp','region_bp',
            'region_intervals','fraction_of_primary_reference','percent_of_primary_reference'],all_summary)
    writer(args.outdir/'04_category_overlap_pairs.tsv',
           ['reference','category_a','category_b','bp_a','bp_b','intersection_bp','union_bp','jaccard'],all_overlap)
    writer(args.outdir/'05_difficult_non_difficult_partition_qc.tsv',
           ['reference','difficult_non_difficult_overlap_bp',
            'reference_bp_not_in_either_category','complete_disjoint_partition'],all_partition)
    if args.with_walks:
        writer(args.outdir/'06_graph_reference_W_region_presence.tsv',
               ['reference','sample','haplotype','source','category','chromosome',
                'region_bp','covered_bp','uncovered_bp','percent_covered'],all_walk_rows)
        writer(args.outdir/'06b_graph_reference_W_input_qc.tsv',
               ['reference','input_gfa','total_w_records','reference_w_records','invalid_w_records'],all_walk_qc)
    graphcontext=chromosome_graph_context(args.chrom_stats,all_ref_rows)
    if graphcontext:
        fields=['reference','chromosome','difficult_bp','reference_bp','percent_difficult',
                'segments','links','walks','ACGT_bp','graph_bp','ref_nonN_bp',
                'ACGT_expansion_vs_nonN_ref','represented_haplotype_bp','segment_N50','NOTE']
        writer(args.outdir/'07_graph_chromosome_context_NOT_region_specific.tsv',fields,graphcontext)
    if all_coverage:
        writer(args.outdir/'08_coverage_per_haplotype_region_coverage.tsv',
               ['reference','sample','haplotype','source','category','chromosome',
                'region_bp','covered_bp','uncovered_bp','percent_covered'],all_coverage)
        summary=coverage_summary(all_coverage)
        writer(args.outdir/'09_coverage_region_coverage_summary.tsv',
               ['reference','category','chromosome','n_haplotypes','reference_region_bp',
                'mean_haplotype_percent','median_haplotype_percent','min_haplotype_percent',
                'max_haplotype_percent','pooled_percent_covered','interpretation'],summary)
        writer(args.outdir/'10_coverage_input_qc.tsv',
               ['source','file','rows','accepted_primary_rows','skipped_nonprimary_rows',
                'input_primary_bp','merged_primary_bp','merged_intervals'],all_coverage_inputs)
    if not args.no_plots:
        plot_baseline(all_ref_rows,args.outdir)
        if all_coverage:
            plot_regional_coverage(summary,args.outdir)
    report=[
        'COMPLEX-REGION COVERAGE — GIAB v3.6 COMPLEX REGION STRATIFICATION',
        'Both references: 24 primary chromosomes (chr1-22,X,Y); 0-based half-open BED intervals.',
        f'Reference W path presence scanned: {args.with_walks}',
        f'Annotation coverage linear-reference coverage included: {bool(all_coverage)}',
        'BED category totals are reference-coordinate bases (unioned within a category).',
        'Different GIAB categories overlap. Never sum category counts to estimate all-difficult bases.',
        'CHM13 and GRCh38 BEDs are different coordinate systems; direct differences are not a matched-locus test.',
        'GFA W reference path presence shows coordinate inclusion, NOT reconstructed sequence identity.',
        'Annotation coverage *.covered.bed is assembly-to-LINEAR-reference alignment coverage, NOT graph-specific recovery.',
        'Whole-chromosome graph statistics joined to category percentages are NOT region-specific graph topology.',
        'To claim graph-specific regional assembly recovery, align or reconstruct graph paths and validate at reference-anchored intervals.',
        'Strict Annotation coverage mode requires equal CHM13/GRCh38 haplotype sets and expected counts.',
    ]
    (args.outdir/'README_interpretation.txt').write_text('\n'.join(report)+'\n')
    LOG.info('COMPLETED: %s',args.outdir)


if __name__=='__main__':
    try:
        main()
    except (ValueError,FileNotFoundError,OSError) as exc:
        logging.error('FATAL: %s',exc)
        sys.exit(1)

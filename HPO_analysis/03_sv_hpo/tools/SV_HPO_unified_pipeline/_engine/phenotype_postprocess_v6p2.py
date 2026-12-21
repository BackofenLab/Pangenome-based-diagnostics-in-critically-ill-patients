                      
"""Non-clustering HPO post-processing helpers for the precomputed-cluster pipeline.

This module intentionally contains no patient clustering, dendrogram cutting,
node discovery, or phenotype-group inference. It only normalizes supplied HPO
rows, attaches already-precomputed cluster metadata, computes the retained
integrated ranking, and builds descriptive stratified summaries.
"""
from __future__ import annotations

from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd

MISSING = {"", ".", "nan", "none", "na", "null", "<na>"}

def _series_or_default(df: pd.DataFrame, column: str, default=np.nan) -> pd.Series:
    """Always return an index-aligned Series for an optional column."""
    if column in df.columns:
        return df[column]
    return pd.Series(default, index=df.index)

def _clean(x, default=''):
    if x is None or pd.isna(x):
        return default
    s = str(x).strip()
    return default if s.lower() in MISSING else s

def _norm_pid(x):
    s = _clean(x)
    if not s:
        return ''
    try:
        return str(int(float(s)))
    except Exception:
        digits = ''.join((ch for ch in s if ch.isdigit()))
        return str(int(digits)) if digits else s

def _parse_first_candidate(value):
    import ast, json
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ('', '', np.nan)
    txt = str(value).strip()
    if not txt:
        return ('', '', np.nan)
    try:
        obj = json.loads(txt)
    except Exception:
        try:
            obj = ast.literal_eval(txt)
        except Exception:
            return ('', '', np.nan)
    if not isinstance(obj, list) or not obj or (not isinstance(obj[0], dict)):
        return ('', '', np.nan)
    first = obj[0]
    try:
        sim = float(first.get('similarity', np.nan))
    except Exception:
        sim = np.nan
    return (_clean(first.get('hpo_id', '')), _clean(first.get('term', '')), sim)

def normalize_provided_patient_hpo(path: Path | str, min_candidate_similarity: float=0.0):
    """Resolve explicit patient HPO columns or the first top_hpo_candidates entry.

    This is input normalization only; it does not apply or recreate v5p3 curated
    pathology groups.
    """
    p = Path(path)
    df = pd.read_csv(p, low_memory=False) if p.suffix.lower() == '.csv' else pd.read_csv(p, sep='\t', low_memory=False)
    if 'patient_id' not in df.columns:
        if 's' in df.columns:
            df['patient_id'] = df['s']
        elif 'patient' in df.columns:
            df['patient_id'] = df['patient']
        else:
            raise ValueError('Patient HPO file requires patient_id, s, or patient column')
    df['patient_id'] = df['patient_id'].map(_norm_pid)
    id_col = next((c for c in ['hpo_id', 'best_hpo_id', 'best_candidate_hpo_id', 'HPO_ID'] if c in df.columns), None)
    term_col = next((c for c in ['hpo_term', 'best_hpo_term', 'best_candidate_term', 'term'] if c in df.columns), None)
    sim_col = next((c for c in ['similarity', 'best_similarity', 'best_candidate_similarity', 'mapping_similarity'] if c in df.columns), None)
    rows = []
    audits = []
    for _, r in df.iterrows():
        hid = _clean(r.get(id_col, '')) if id_col else ''
        term = _clean(r.get(term_col, '')) if term_col else ''
        try:
            sim = float(r.get(sim_col, 1.0)) if sim_col else 1.0
        except Exception:
            sim = 0.0
        source = 'explicit_hpo_columns'
        import re
        if not re.fullmatch('HP:\\d{7}', hid or '') and 'top_hpo_candidates' in df.columns:
            ch, ct, cs = _parse_first_candidate(r.get('top_hpo_candidates'))
            if re.fullmatch('HP:\\d{7}', ch or ''):
                hid, term, sim = (ch, ct, cs)
                source = 'top_hpo_candidates'
        keep = bool(re.fullmatch('HP:\\d{7}', hid or '')) and pd.notna(sim) and (float(sim) >= float(min_candidate_similarity))
        a = r.to_dict()
        a.update({'resolved_hpo_id': hid or '.', 'resolved_hpo_term': term or '.', 'resolved_similarity': sim, 'resolved_mapping_source': source, 'resolved_keep': keep})
        audits.append(a)
        if keep:
            rows.append({'patient_id': _norm_pid(r.get('patient_id')), 'hpo_id': hid, 'hpo_term': term or '.', 'similarity': float(sim), 'phrase': _clean(r.get('phrase', r.get('clinical_phenotype', '.')), '.'), 'clinical_phenotype': _clean(r.get('clinical_phenotype', r.get('original_clinical_phenotypes', '.')), '.'), 'category': _clean(r.get('category', '.'), '.'), 'reason': _clean(r.get('reason', '.'), '.'), 'best_for_phrase': True, 'mapping_method': _clean(r.get('mapping_method', source), source), 'provided_mapping_source_v6': source})
    norm = pd.DataFrame(rows)
    if not norm.empty:
        norm = norm.sort_values('similarity', ascending=False).drop_duplicates(['patient_id', 'hpo_id'])
    return (norm, pd.DataFrame(audits))

def merge_hierarchy_summary(df: pd.DataFrame, summary: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out['patient_id'] = out['patient_id'].map(_norm_pid)
    sm = summary.copy()
    sm['patient_id'] = sm['patient_id'].map(_norm_pid)
    overlap = [c for c in sm.columns if c != 'patient_id' and c in out.columns]
    out = out.drop(columns=overlap, errors='ignore')
    return out.merge(sm, on='patient_id', how='left', validate='many_to_one')

def build_stratified_level_summary(merged: pd.DataFrame, ranked: pd.DataFrame, patient_summary: pd.DataFrame, stratifiers: Sequence[str]) -> pd.DataFrame:
    rows = []
    for st in stratifiers:
        if st in patient_summary.columns:
            for val, sub in patient_summary.groupby(st, dropna=False):
                rows.append({'level': '00_cohort', 'stratifier': st, 'stratum': _clean(val, 'Unknown'), 'category': 'ALL', 'n_patients': sub['patient_id'].nunique(), 'n_unique_svs': np.nan, 'n_unique_genes': np.nan, 'median_hpo_score': np.nan, 'max_hpo_score': np.nan})
    base = merged.drop_duplicates([c for c in ['patient_id', '_event_key_v4', 'Gene_name'] if c in merged.columns])
    specs = [('01_technical', 'EVENT_TECHNICAL_TIER_V4'), ('02_rarity', 'RARITY_CLASS_V4'), ('04_hierarchy', 'hierarchy_group'), ('08_regions', 'region_class')]
    for level, catcol in specs:
        if catcol not in base.columns:
            continue
        for st in stratifiers:
            if st not in base.columns:
                continue
            for (val, cat), sub in base.groupby([st, catcol], dropna=False):
                rows.append({'level': level, 'stratifier': st, 'stratum': _clean(val, 'Unknown'), 'category': _clean(cat, 'Unknown'), 'n_patients': sub['patient_id'].nunique(), 'n_unique_svs': sub['_event_key_v4'].nunique() if '_event_key_v4' in sub else np.nan, 'n_unique_genes': sub['Gene_name'].nunique() if 'Gene_name' in sub else np.nan, 'median_hpo_score': pd.to_numeric(sub.get('final_patient_hpo_score'), errors='coerce').median(), 'max_hpo_score': pd.to_numeric(sub.get('final_patient_hpo_score'), errors='coerce').max()})
    return pd.DataFrame(rows)

def apply_v6p2_integrated_ranking(df: pd.DataFrame, rare_af_max: float=0.1) -> pd.DataFrame:
    """v6p2 ranking: rarity gate -> individual HPO tier -> hierarchy gene focus -> HPO score -> SV consequence/quality.

    The hierarchy focus score may reorder candidates *within* an individual HPO
    evidence tier, but its maximum contribution is deliberately less than one
    full HPO-tier step. Thus a recurrent hierarchy-supported MODERATE candidate
    cannot automatically outrank a HIGH candidate solely because of group recurrence.
    """
    out = df.copy()
    tech_order = {'VERY_HIGH': 5, 'HIGH': 4, 'REVIEW': 3, 'UNASSESSED': 2, 'MODERATE': 2, 'LOW': 1, 'FAIL': 0}
    hpo_order = {'HIGH': 9, 'HIGH_HIERARCHY': 8, 'MODERATE_HIGH': 7, 'MODERATE_HIGH_HIERARCHY_ONLY': 6, 'MODERATE': 5, 'LOW_SIMILAR_TERM': 4, 'LOW_ORGAN_SYSTEM_MATCH': 3, 'LOW': 2, 'BROAD_HPO_ONLY': 1, 'NO_MATCH': 0, 'GENE_NOT_IN_HPO_DB': 0, 'NO_PATIENT_HPO': 0, 'NO_PATIENT_OR_GENE_HPO': 0}
    tech_col = 'EVENT_TECHNICAL_TIER_V5' if 'EVENT_TECHNICAL_TIER_V5' in out.columns else 'EVENT_TECHNICAL_TIER_V4'
    tech_series = out[tech_col] if tech_col in out.columns else pd.Series('UNASSESSED', index=out.index)
    out['technical_rank_component_v6p2'] = tech_series.astype(str).str.upper().map(tech_order).fillna(0).astype(int)
    pri = out['priority_label'] if 'priority_label' in out.columns else pd.Series('NO_MATCH', index=out.index)
    out['hpo_label_rank_component_v6p2'] = pri.map(hpo_order).fillna(0).astype(int)
    out['final_patient_hpo_score'] = pd.to_numeric(_series_or_default(out, 'final_patient_hpo_score', 0), errors='coerce').fillna(0)
    rare_source = next((c for c in ['causal_rarity_eligible_v6', 'causal_rarity_eligible_v5p3'] if c in out.columns), None)
    if rare_source:
        rare = out[rare_source].eq(True).fillna(False).astype(bool)
    else:
        eff_col = 'locus_effective_af_v5p3' if 'locus_effective_af_v5p3' in out.columns else 'validated_carrier_af'
        eff = pd.to_numeric(_series_or_default(out, eff_col, np.nan), errors='coerce')
        rare = eff.notna() & eff.le(float(rare_af_max))
    out['causal_rarity_eligible_v6p2'] = rare
    out['causal_rarity_rank_component_v6p2'] = rare.astype(int)
    focus = pd.to_numeric(_series_or_default(out, 'hierarchy_group_gene_focus_score_v6p2', 0), errors='coerce').fillna(0).clip(0, 100)
    out['hierarchy_gene_focus_component_v6p2'] = focus
    out['hierarchy_group_causal_bonus_v6p2'] = focus.gt(0)
    func = pd.to_numeric(_series_or_default(out, 'functional_consequence_score_v6p2', 0), errors='coerce').fillna(0).clip(0, 1)
    qual = pd.to_numeric(_series_or_default(out, 'sv_quality_score_v6p2', 0), errors='coerce').fillna(0).clip(0, 1)
    out['functional_consequence_rank_component_v6p2'] = func
    out['sv_quality_rank_component_v6p2'] = qual
    if 'locus_event_representations_n_v5p3' in out.columns:
        nrep = pd.to_numeric(out['locus_event_representations_n_v5p3'], errors='coerce').fillna(1)
    else:
        nrep = pd.Series(1, index=out.index, dtype=float)
    out['locus_simplicity_rank_component_v6p2'] = np.where(nrep.le(1), 2, np.where(nrep.le(2), 1, 0)).astype(int)
    hpo_scaled = np.log1p(out['final_patient_hpo_score'].clip(lower=0))
    out['GENE_BIOLOGICAL_RELEVANCE_SCORE_V6P2'] = out['hpo_label_rank_component_v6p2'] * 100 + focus + hpo_scaled
    out['INTEGRATED_PRIORITY_SCORE_V6P2'] = out['causal_rarity_rank_component_v6p2'] * 1000000 + out['hpo_label_rank_component_v6p2'] * 10000 + focus * 50 + hpo_scaled * 10 + func * 100 + qual * 50 + out['technical_rank_component_v6p2'] * 5 + out['locus_simplicity_rank_component_v6p2']
    eff_col = 'locus_effective_af_v5p3' if 'locus_effective_af_v5p3' in out.columns else 'validated_carrier_af'
    if eff_col not in out.columns:
        out[eff_col] = np.nan
    out = out.sort_values(['patient_id', 'causal_rarity_rank_component_v6p2', 'hpo_label_rank_component_v6p2', 'hierarchy_gene_focus_component_v6p2', 'final_patient_hpo_score', 'functional_consequence_rank_component_v6p2', 'sv_quality_rank_component_v6p2', 'technical_rank_component_v6p2', 'locus_simplicity_rank_component_v6p2', eff_col, 'Gene_name'], ascending=[True, False, False, False, False, False, False, False, False, True, True], kind='stable')
    out['final_rank_within_patient_v6p2'] = out.groupby('patient_id').cumcount() + 1
    out['causal_rank_within_patient_v6p2'] = pd.Series(pd.NA, index=out.index, dtype='Int64')
    ridx = out.index[out['causal_rarity_eligible_v6p2']]
    out.loc[ridx, 'causal_rank_within_patient_v6p2'] = out.loc[ridx].groupby('patient_id').cumcount().add(1).astype('Int64')
    out['gene_biology_rank_within_patient_v6p2'] = out.sort_values(['patient_id', 'hpo_label_rank_component_v6p2', 'hierarchy_gene_focus_component_v6p2', 'final_patient_hpo_score', 'Gene_name'], ascending=[True, False, False, False, True], kind='stable').groupby('patient_id').cumcount().add(1).reindex(out.index)
    out['causal_rarity_eligible_v6'] = out['causal_rarity_eligible_v6p2']
    out['INTEGRATED_PRIORITY_SCORE_V6'] = out['INTEGRATED_PRIORITY_SCORE_V6P2']
    out['INTEGRATED_PRIORITY_SCORE_V5P3'] = out['INTEGRATED_PRIORITY_SCORE_V6P2']
    out['INTEGRATED_PRIORITY_SCORE_V5'] = out['INTEGRATED_PRIORITY_SCORE_V6P2']
    out['final_rank_within_patient_v6'] = out['final_rank_within_patient_v6p2']
    out['final_rank_within_patient_v5p3'] = out['final_rank_within_patient_v6p2']
    out['final_rank_within_patient_v5'] = out['final_rank_within_patient_v6p2']
    out['causal_rank_within_patient_v6'] = out['causal_rank_within_patient_v6p2']
    out['causal_rank_within_patient_v5p3'] = out['causal_rank_within_patient_v6p2']
    out['gene_biology_rank_within_patient_v6'] = out['gene_biology_rank_within_patient_v6p2']
    out['gene_biology_rank_within_patient_v5p3'] = out['gene_biology_rank_within_patient_v6p2']
    return out

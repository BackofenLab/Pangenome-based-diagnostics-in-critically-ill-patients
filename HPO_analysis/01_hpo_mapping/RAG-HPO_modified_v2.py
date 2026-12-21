                                                         
import os
import sys
import time
import json
import argparse
import csv
import unicodedata
import re
import subprocess
from contextlib import contextmanager
import shutil
import traceback
import tiktoken
import pandas as pd
import numpy as np
import requests
import faiss
from typing import List, Dict, Any
from fastembed import TextEmbedding
from rapidfuzz import fuzz as rfuzz
from tabulate import tabulate
from tqdm import tqdm
from collections import defaultdict
from sentence_transformers import SentenceTransformer

                                                                  
FLAG_FILE = "LLaMa-4-Scout.flag"
TEMP_FILES = {
    'input':    'temp_input.pkl',
    'combined': 'temp_combined_results.pkl',
    'exact':    'temp_exact_matches.pkl',
    'non_exact':'temp_non_exact_matches.pkl',
    'final':    'temp_final_result.pkl',
    'responses':'responses_backup.pkl'
}

                                                              
class Logger:
    def __init__(self):
        self.printed_messages = set()

    def log(self, msg, once=False):
        """Prints a timestamped message. If once=True, message is only printed once per session."""
        if once:
                                                               
            msg_hash = hash(msg)
            if msg_hash in self.printed_messages:
                return
            self.printed_messages.add(msg_hash)
        print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} - {msg}")

logger = Logger()

                                                            
class LLMClient:
    def __init__(self, api_key, base_url, model_name="llama3-groq-70b-8192-tool-use-preview", max_tokens_per_day=500000, max_queries_per_minute=30, temperature=0.7):
        self.api_key = api_key
        self.base_url = base_url
        self.model_name = model_name
        self.max_tokens_per_day = max_tokens_per_day
        self.max_queries_per_minute = max_queries_per_minute
        self.temperature = temperature
        self.total_tokens_used = 0
        self.headers = {
            "Authorization": f"Bearer {self.api_key}",
            "Content-Type": "application/json"
        }
        try:
            self.encoder = tiktoken.encoding_for_model(self.model_name)
        except KeyError:
            self.encoder = tiktoken.get_encoding("cl100k_base")

    def query(self, user_input, system_message):
                                                             
        tokens_ui = len(self.encoder.encode(user_input))
        tokens_sys = len(self.encoder.encode(system_message))
        estimated = tokens_ui + tokens_sys
        if self.total_tokens_used + estimated > self.max_tokens_per_day:
            raise Exception("Token limit exceeded for the day.")
        time.sleep(60 / self.max_queries_per_minute)
        payload = {
            "model": self.model_name,
            "messages": [
                {"role": "system", "content": system_message},
                {"role": "user",   "content": user_input}
            ],
            "temperature": self.temperature,
        }
        resp = requests.post(self.base_url, headers=self.headers, json=payload)
        resp.raise_for_status()
        result = resp.json()
        if "usage" in result and "total_tokens" in result["usage"]:
            self.total_tokens_used += result["usage"]["total_tokens"]
        else:
            self.total_tokens_used += estimated
        choices = result.get("choices") or []
        return choices[0].get("message", {}).get("content", "") if choices else ""

                                                                
def load_prompts(file_path="system_prompts.json"):
    if not os.path.exists(file_path):
        logger.log(f"Error: Prompt file '{file_path}' not found.")
        sys.exit(1)
    with open(file_path, "r") as f:
        return json.load(f)

prompts = load_prompts()
system_message_I = prompts.get("system_message_I", "")
system_message_II = prompts.get("system_message_II", "")

                                                                   
llm_client = None

def check_and_initialize():
    global llm_client
    if os.path.exists(FLAG_FILE):
        with open(FLAG_FILE, "r") as f:
            config = json.load(f)
        llm_client = LLMClient(
            api_key=config["api_key"],
            base_url=config.get("base_url", ""),
            model_name=config.get("model_name", ""),
            max_tokens_per_day=config.get("max_tokens_per_day", 500000),
            max_queries_per_minute=config.get("max_queries_per_minute", 30),
            temperature=config.get("temperature", 0.7)
        )
        return True
    else:
        initialize_groq_environment()
        return False

def initialize_groq_environment():
    global llm_client
    api_key = input("Enter your API key (required): ").strip()
    base_url = input("Enter base URL (default https://api.groq.com/openai/v1/chat/completions): ") or "https://api.groq.com/openai/v1/chat/completions"
    model_name = input("Enter model name (default llama3-groq-70b-8192-tool-use-preview): ") or "llama3-groq-70b-8192-tool-use-preview"
    max_tokens = input("Max tokens/day (default 500000): ")
    max_tokens = int(max_tokens) if max_tokens else 500000
    max_qpm = input("Max queries/minute (default 30): ")
    max_qpm = int(max_qpm) if max_qpm else 30
    temp = input("Temperature (0.0–1.0, default 0.2): ")
    try:
        temp = float(temp) if temp else 0.2
    except ValueError:
        temp = 0.7
    llm_client = LLMClient(api_key, base_url, model_name, max_tokens, max_qpm, temp)
    with open(FLAG_FILE, "w") as f:
        json.dump({
            "api_key": api_key,
            "base_url": base_url,
            "model_name": model_name,
            "max_tokens_per_day": max_tokens,
            "max_queries_per_minute": max_qpm,
            "temperature": temp
        }, f)

                                                                      
@contextmanager
def managed_subprocess(*args, **kwargs):
    proc = subprocess.Popen(*args, **kwargs)
    try:
        yield proc
    finally:
        proc.terminate()
        proc.wait()

def timestamped_print(msg):
    logger.log(msg)

                                                                    
PAT = re.compile(r'\(.*?\)')

def clean_text(txt: str) -> str:
    return PAT.sub('', txt or '').replace('_', ' ').lower().strip()

def initialize_embeddings_model(use_sbert: bool = True, sbert_model: str = 'pritamdeka/SapBERT-mnli-snli-scinli-scitail-mednli-stsb', bge_model: str = 'BAAI/bge-small-en-v1.5'):
    try:
        if use_sbert:
            return SentenceTransformer(sbert_model)
        return TextEmbedding(model_name=bge_model)
    except Exception as e:
        logger.log(f"[FATAL] Could not initialize embedding model: {e}")
        sys.exit(1)

def load_vector_db(meta_path: str = 'hpo_meta.json',
                   vec_path:  str = 'hpo_embedded.npz'):
                           
    if not os.path.exists(meta_path) or not os.path.exists(vec_path):
        logger.log(f"[FATAL] DB files not found: {meta_path}, {vec_path}")
        sys.exit(1)

                                     
    try:
        with open(meta_path, 'r', encoding='utf-8') as f:
            combined = json.load(f)
            constants = combined.get('constants', {})
            entries  = combined.get('entries', [])
    except Exception as e:
        logger.log(f"[FATAL] Could not load metadata JSON: {e}")
        sys.exit(1)

                                 
    try:
        arr = np.load(vec_path)
        emb_matrix = arr['emb'].astype(np.float32)
    except Exception as e:
        logger.log(f"[FATAL] Could not load embedding npz: {e}")
        sys.exit(1)

                                      
    if len(entries) != emb_matrix.shape[0]:
        logger.log("[WARN] Metadata entries count and embedding rows mismatch "
              f"({len(entries)} vs {emb_matrix.shape[0]})")

                                                                 
    docs = []
    for entry, vec in zip(entries, emb_matrix):
        hp_id = entry.get('hp_id')
        const = constants.get(hp_id, {})

        doc = {
            'hp_id':          hp_id,
            'info':           entry.get('info'),
            'lineage':        const.get('lineage'),
            'organ_system':   const.get('organ_system'),
            'direction':      entry.get('direction'),
                                                                 
            'depth':          const.get('depth'),
            'parent_count':   const.get('parent_count'),
            'child_count':    const.get('child_count'),
            'descendant_count': const.get('descendant_count'),
            'embedding':      vec
        }
        docs.append(doc)

    return docs, emb_matrix
def create_faiss_index(emb_matrix: np.ndarray, metric: str = 'cosine'):
                                      
    dim = emb_matrix.shape[1]
    if metric == 'cosine':
        faiss.normalize_L2(emb_matrix)
        index = faiss.IndexFlatIP(dim)
    else:
        index = faiss.IndexFlatL2(dim)
    index.add(emb_matrix)
    return index

def embed_query(text: str, model, metric: str = 'cosine'):
    if hasattr(model, 'encode'):
        vec = model.encode(text, convert_to_numpy=True)
    else:
        vec = np.array(list(model.embed([text]))[0], dtype=np.float32)
    if vec.ndim == 1:
        vec = vec.reshape(1, -1)
    if metric == 'cosine':
        faiss.normalize_L2(vec)
    return vec

def clean_note(text: str) -> str:
                                 
    text = text.encode('latin1', errors='ignore').decode('utf-8', errors='ignore')
                                            
    text = unicodedata.normalize("NFKD", text)
                                                                                     
    text = re.sub(r'[^\x00-\x7F]+', ' ', text)
                                     
    text = re.sub(r'\s+', ' ', text).strip()
    return text

                                                                      
def _collect_metadata_best(
    phrase: str,
    query_vec: np.ndarray,
    index: faiss.Index,
    docs: List[Dict[str, Any]],
    top_k: int = 500,
    similarity_threshold: float = 0.35,
    min_unique: int = 15,
    max_unique: int = 20
) -> List[Dict[str, Any]]:
    """
    Single‐pass hybrid retrieval: token overlap, threshold, fill to min_unique.
    """
    clean_tokens = set(re.findall(r'\w+', phrase.lower()))
    dists, idxs = index.search(query_vec, top_k)
    sims, indices = dists[0], idxs[0]

    seen_hp = set()
    results = []

    for sim, idx in sorted(zip(sims, indices), key=lambda x: x[0], reverse=True):
        if len(results) >= max_unique:
            break
        doc = docs[idx]
        hp = doc.get('hp_id')
        if not hp or hp in seen_hp:
            continue

        info = doc.get('info', '') or ''
        token_overlap = bool(clean_tokens & set(re.findall(r'\w+', info.lower())))

                                                                                        
        if token_overlap or sim >= similarity_threshold or len(results) < min_unique:
            seen_hp.add(hp)
            results.append({
                'hp_id': hp,
                'phrase': info,
                'definition': doc.get('definition'),
                'organ_system': doc.get('organ_system'),
                'similarity': float(sim)
            })

    return results

def split_exact_nonexact(df: pd.DataFrame, hpo_term_col='HPO_Term'):
                                                                        
    if 'category' not in df.columns:
        raise KeyError(f"[FATAL] 'category' missing; columns: {df.columns.tolist()}")
    if hpo_term_col not in df.columns:
        raise KeyError(f"[FATAL] '{hpo_term_col}' missing; columns: {df.columns.tolist()}")

                             
    df_ab = df[df['category'] == 'Abnormal']
                                                                     

    exact_df     = df_ab.dropna(subset=[hpo_term_col]).copy()
    non_exact_df = df_ab[df_ab[hpo_term_col].isna()].copy()
                                                                                                  
    return exact_df, non_exact_df

def process_findings(findings, clinical_note: str, embeddings_model, index, docs,
                    metric: str = 'cosine',
                    keep_top: int = 15):
    """
    Processes findings and returns DataFrame with phrase, category,
    metadata, sentence, patient_id.
    - keep_top: number of unique metadata entries to retrieve.
    """
                                                                        
    sentences = [s.strip() for s in clinical_note.split('.') if s.strip()]
    rows = []

    for f in findings:
        phrase = f.get('phrase', '').strip()
        category = f.get('category', '')
        if not phrase:
            continue

                                              
        qv = embed_query(phrase, embeddings_model, metric=metric)

                                                               
        unique_metadata = _collect_metadata_best(
            phrase=phrase,                                             
            query_vec=qv,                                 
            index=index,                              
            docs=docs,                                     
            top_k=500,                                         
            similarity_threshold=0.35,                                      
            min_unique=keep_top,                                           
            max_unique=keep_top                                   
        )

                                                             
        fw = set(re.findall(r'\b\w+\b', phrase.lower()))
        best_sent, best_score = None, 0
        for s in sentences:
            sw = set(re.findall(r'\b\w+\b', s.lower()))
            score = len(fw & sw)
            if score > best_score:
                best_score, best_sent = score, s

                                         
        rows.append({
            'phrase':           phrase,
            'category':         category,
            'unique_metadata':  unique_metadata,
            'original_sentence': best_sent,
            'patient_id':       f.get('patient_id')
        })

    return pd.DataFrame(rows)

def clean_and_parse(s: str):
                                          
    try:
        m = re.search(r'\{.*\}', s, flags=re.S)
        js_str = m.group(0) if m else s.strip()
        return json.loads(js_str)
    except Exception:
        return None

def extract_findings(response: str) -> list:
                                         
    if not response:
        return []
    parsed = clean_and_parse(response)
    if not isinstance(parsed, dict):
        return []
    return parsed.get("phenotypes", [])

                                                                       
def process_row(clinical_note, system_message, embeddings_model, index, embedded_documents):
                                                       
    clinical_note = clean_note(clinical_note)
                   
    raw = llm_client.query(clinical_note, system_message)
                                                                              

                                    
    findings = extract_findings(raw)
                                                                                               
    if not findings:
        try:
            parsed = json.loads(raw)
            if isinstance(parsed, list):
                findings = parsed
        except Exception:
            pass

                                                                                
    if not findings:
        try:
            matches = re.findall(r'\{[^\}]*\}', raw)
            findings = []
            for m in matches:
                try:
                    d = json.loads(m)
                    if 'phrase' in d and 'category' in d:
                        findings.append(d)
                except Exception:
                    continue
        except Exception:
            pass

    findings = [f for f in findings if isinstance(f, dict) and f.get('category') == 'Abnormal']

                                                                            
    required_cols = ['phrase', 'category', 'unique_metadata', 'original_sentence', 'patient_id']
    if not findings:
        return pd.DataFrame(columns=required_cols)
                         
    df = process_findings(findings, clinical_note, embeddings_model, index, embedded_documents)
                                             
    for col in required_cols:
        if col not in df.columns:
            df[col] = np.nan
    return df

                                                                     
def _iter_term_hp(item):
                                                           
    if isinstance(item, str):
        try:
            d = json.loads(item)
        except Exception:
            return
    elif isinstance(item, dict):
        d = item
    else:
        return
    if "hp_id" in d:
        term_text = d.get("info") or d.get("label")
        hp = d["hp_id"]
        if hp and term_text:
            yield term_text, hp
        return
    for k, v in d.items():
        if isinstance(v, str) and v.startswith("HP:"):
            yield k, v

def build_cluster_index(metadata_list):
                                                    
    idx = defaultdict(lambda: defaultdict(list))
    for entry in metadata_list:
        for term, hp in _iter_term_hp(entry):
            ct = clean_text(term)
            if not ct:
                continue
            toks = ct.split()
            sig = " ".join(sorted(toks))
            idx[sig][len(toks)].append(hp)
    return idx

def extract_hpo_term(phrase, metadata_list, cluster_index):
                                                                      
    if not metadata_list or (isinstance(metadata_list, float) and pd.isna(metadata_list)):
        return None
    cp = clean_text(phrase)
    if not cp:
        return None
    toks = cp.split()
    sig = " ".join(sorted(toks))
    if sig in cluster_index and len(toks) in cluster_index[sig]:
        return cluster_index[sig][len(toks)][0]
    pairs = []
    for entry in metadata_list:
        for term, hp in _iter_term_hp(entry):
            ct = clean_text(term)
            if ct:
                pairs.append((ct, hp))
    pset = set(toks)
    for ct, hp in pairs:
        if set(ct.split()) == pset:
            return hp
    for ct, hp in pairs:
        if ct == cp:
            return hp
    if len(pset) > 1:
        for ct, hp in pairs:
            if re.search(rf"\b{re.escape(ct)}\b", cp):
                return hp
    best_hp, best_score = None, 0
    for ct, hp in pairs:
        score = rfuzz.token_sort_ratio(cp, ct)
        if score > best_score:
            best_hp, best_score = hp, score
    return best_hp if best_score >= 80 else None

def parse_llm_mapping(resp_text: str, candidate_ids: set) -> (str, str, dict):
    """
    Simplified parsing: strict JSON → key lookup → regex fallback.
    """
                          
    try:
        js = json.loads(resp_text)
    except json.JSONDecodeError:
        js = None

                                         
    if isinstance(js, dict):
        candidate = next(
            (js[k].strip().strip('"') for k in ("hpo_id", "HPO_ID", "hp_id", "id")
             if isinstance(js.get(k), str)),
            None
        )
        if candidate:
            low = candidate.lower()
            if low in ("null", "no candidate fit"):
                return None, "null_label", js
            if candidate in candidate_ids:
                return candidate, "ok", js
            return candidate, "hp_not_in_candidates", js

                                      
    for m in re.findall(r"(HP:\d{6,7})", resp_text):
        if m in candidate_ids:
            return m, "regex_fallback", None

                      
    return None, "no_hpo_found", None


def generate_hpo_terms(df_row: pd.DataFrame, system_message: str) -> pd.DataFrame:
    """
    Streamlined LLM + fallback logic with phrase normalization.
    """
                                   
    phrase = df_row['phrase'].iloc[0].strip()
    normalized = phrase.lower().replace('-', ' ').strip()
    category = df_row['category'].iloc[0]
    original = df_row['original_sentence'].iloc[0]
    metadata_list = df_row['unique_metadata'].iloc[0] or []

                             
    candidates = []
    seen = set()
    for m in metadata_list:
        term = m.get('phrase') or m.get('info')
        hp = m.get('hp_id')
        if term and hp and hp not in seen:
            candidates.append({'term': term, 'id': hp})
            seen.add(hp)
    candidate_ids = {c['id'] for c in candidates}

                           
    payload = json.dumps({
        'phrase': normalized,
        'category': category,
        'original_sentence': original,
        'candidates': candidates
    })
    resp = llm_client.query(payload, system_message)
    hpo_id, reason, _ = parse_llm_mapping(resp, candidate_ids)

                                 
    if not hpo_id:
        cluster_idx = build_cluster_index(metadata_list)
        local_id = extract_hpo_term(normalized, metadata_list, cluster_idx)
        if local_id:
            hpo_id, reason = local_id, "fallback_local"

                              
    return pd.DataFrame([{
        'HPO_Terms': [{'phrase': phrase, 'HPO_Term': hpo_id}],
        'raw_llm_resp': resp,
        'llm_parse_reason': reason
    }])


def standardize_input(df):
    return validate_input(df)

                                                                          
def validate_input(df):
    if 'clinical_note' not in df.columns:
        raise KeyError("Missing required column: 'clinical_note'.")
    df = df.dropna(subset=['clinical_note']).copy()
    df['clinical_note'] = df['clinical_note'].astype(str)
                                                               
    df['clinical_note'] = df['clinical_note'].apply(clean_note)
    if 'patient_id' not in df.columns:
        df = df.reset_index(drop=True)
        df['patient_id'] = df.index + 1
    else:
        df['patient_id'] = df['patient_id'].astype(int)
    return df

def load_state(temp_files):
                                          
    state = {}
    for key, path in temp_files.items():
        try:
            if os.path.exists(path):
                df = pd.read_pickle(path)
                state[key] = df
                                                   
            else:
                state[key] = pd.DataFrame()
        except Exception as e:
            state[key] = pd.DataFrame()
            print(f"Warning loading '{key}': {e}. Starting fresh for this key.")
    return state

def process_results(final_df):
                                                      
    if final_df.empty:
        logger.log("No final results to process.")
        return
    choice = input("Save results as CSV or display? (save/display): ").strip().lower()
    if choice == 'save':
        fname = input("Output CSV filename (e.g., results.csv): ").strip()
        if not fname:
            print("Filename cannot be empty. Skipping save.")
            return
        rows = []
        for idx, r in final_df.iterrows():
            pid = r.get('patient_id', idx)
            for term in r.get('HPO_Terms', []):
                ph = term.get('phrase', '').strip()
                cat = term.get('category', '')
                hp = term.get('HPO_Term') or ''
                if isinstance(hp, str):
                    hp = hp.replace("HP:HP:", "HP:")
                if hp:
                    rows.append({
                        'Patient ID': pid,
                        'Category': cat,
                        'Phenotype name': ph,
                        'HPO ID': hp
                    })
                else:
                    print(f"Warning: Blank HPO_Term for patient {pid}, phrase '{ph}', category '{cat}' - not included in CSV.")
        if rows:
            output_df = pd.DataFrame(rows)
            output_df.to_csv(fname, index=False)
            logger.log(f"Saved tabular results to {fname}")
        else:
            logger.log("No valid HPO terms to save in tabular format.")
        final_df.to_csv(f"{os.path.splitext(fname)[0]}_json_raw.csv", index=False)
        logger.log(f"Saved raw JSON results to {os.path.splitext(fname)[0]}_json_raw.csv")
    elif choice == 'display':
        tbl = []
        for idx, r in final_df.iterrows():
            pid = r.get('patient_id', idx)
            for term in r.get('HPO_Terms', []):
                ph = term.get('phrase', '').strip()
                cat = term.get('category', '')
                hp = term.get('HPO_Term') or ''
                if isinstance(hp, str):
                    hp = hp.replace("HP:HP:", "HP:")
                tbl.append({
                    'Case': f"Case {pid}",
                    'Category': cat,
                    'Phenotype name': ph,
                    'HPO ID': hp
                })
        if tbl:
            print(tabulate(pd.DataFrame(tbl), headers='keys', tablefmt='psql'))
        else:
            logger.log("No terms to display.")
    else:
        print("Invalid choice; please enter 'save' or 'display'.")

def cleanup(temp_files, success):
                                              
    if success:
        logger.log("Pipeline succeeded. Cleaning up temporary files...")
        for path in temp_files.values():
            try:
                if os.path.exists(path):
                    os.remove(path)
                                                              
            except OSError as e:
                logger.log(f"Error removing temp file {path}: {e}")
    else:
        logger.log("Pipeline failed. Keeping temporary files for debugging/resume.")

def save_state_checkpoint(state, temp_files, keys=('input','combined', 'exact', 'non_exact', 'final')):
                                  
    for key in keys:
        df = state.get(key)
        if df is None or df.empty:
            continue
        rel_path = temp_files.get(key)
        if not rel_path:
            logger.log(f"Warning: No path configured for '{key}'. Skipping.")
            continue
        abs_path = os.path.abspath(rel_path)
        tmp_path = abs_path + ".tmp"
        try:
            df.to_pickle(tmp_path)
            shutil.move(tmp_path, abs_path)
            logger.log(f"[SAVE] Checkpointed '{key}' ({len(df)} rows) -> {abs_path}", once=True)
        except Exception as e:
            logger.log(f"Error saving '{key}': {e}")
            if os.path.exists(tmp_path): os.remove(tmp_path)


                                                                       
def raise_csv_field_limit() -> None:
    """Raise Python csv parser field-size limit for very long phenotype cells."""
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            return
        except OverflowError:
            limit = int(limit / 10)


def infer_table_separator(path: str) -> str:
    """Infer the file separator from extension/header without using pandas sep=None."""
    ext = os.path.splitext(path)[1].lower()
    if ext in {".tsv", ".tab"}:
        return "\t"
    if ext == ".csv":
        return ","

    with open(path, "r", encoding="utf-8", errors="replace", newline="") as handle:
        header = handle.readline()

    counts = {"\t": header.count("\t"), ",": header.count(","), ";": header.count(";")}
    sep, count = max(counts.items(), key=lambda kv: kv[1])
    return sep if count > 0 else ","


def read_table_auto(path: str) -> pd.DataFrame:
    """
    Read CSV/TSV input robustly.

    This avoids pandas sep=None delimiter sniffing because it uses Python's csv
    parser, which can fail on very long clinical_phenotypes fields with:
    _csv.Error: field larger than field limit (131072).
    """
    if not os.path.exists(path):
        raise FileNotFoundError(f"Input file not found: {path}")

    raise_csv_field_limit()
    sep = infer_table_separator(path)

    try:
        return pd.read_csv(
            path,
            sep=sep,
            dtype=str,
            keep_default_na=False,
            engine="c",
        ).fillna("")
    except Exception as first_error:
                                                                                      
        try:
            return pd.read_csv(
                path,
                sep=sep,
                dtype=str,
                keep_default_na=False,
                engine="python",
            ).fillna("")
        except Exception as second_error:
            raise RuntimeError(
                f"Could not read input table '{path}' with separator {repr(sep)}. "
                f"First error: {first_error}. Second error: {second_error}"
            ) from second_error


def split_phenotype_list(value: str, delimiter: str = ",") -> List[str]:
    """
    Split a clinical_phenotypes cell into phenotype phrases.

    Note: if phenotype names themselves contain commas, use a safer delimiter in the
    input file (for example ';' or '|') and pass --phenotype-delimiter ';'.
    """
    if value is None:
        return []
    text = str(value).strip()
    if not text:
        return []
    parts = [p.strip().strip('"').strip("'") for p in text.split(delimiter)]
    return [p for p in parts if p]


def detect_id_columns(df: pd.DataFrame, phenotype_col: str = "clinical_phenotypes") -> List[str]:
    """
    Preserve row identifiers/metadata from supported input types.

    Examples:
      - clinical_genes + clinical_phenotypes
      - sample_id + clinical_phenotypes
      - Gene_name + clinical_phenotypes + database_name

    The phenotype-list column is excluded; all other columns are retained so the
    saved outputs can be traced back to the source table.
    """
    preferred = [
        "clinical_genes", "Gene_name", "gene_name", "gene", "Gene",
        "sample_id", "patient_id", "database_name"
    ]
    ordered = [c for c in preferred if c in df.columns and c != phenotype_col]
    ordered.extend([c for c in df.columns if c != phenotype_col and c not in ordered])
    return ordered


def standardize_phenotype_file(df: pd.DataFrame,
                               phenotype_col: str = "clinical_phenotypes",
                               delimiter: str = ",") -> pd.DataFrame:
    """
    Convert supported phenotype-list files to one row per phenotype phrase.
    Keeps clinical_genes or sample_id so the saved output can be traced back.
    """
    if phenotype_col not in df.columns:
        raise KeyError(
            f"Missing required column '{phenotype_col}'. "
            "Expected either clinical_genes + clinical_phenotypes or "
            "sample_id + clinical_phenotypes."
        )

    id_cols = detect_id_columns(df, phenotype_col=phenotype_col)
    rows = []
    for row_idx, row in df.reset_index(drop=True).iterrows():
        phenotypes = split_phenotype_list(row.get(phenotype_col, ""), delimiter=delimiter)
        if not phenotypes:
            continue
        base = {c: row.get(c, "") for c in id_cols}
        base["source_row"] = row_idx + 1
        base["original_clinical_phenotypes"] = row.get(phenotype_col, "")
        for phen in phenotypes:
            out = dict(base)
            out["clinical_phenotype"] = clean_note(phen)
            out["phrase"] = out["clinical_phenotype"]
            out["category"] = "Abnormal"
            out["patient_id"] = row_idx + 1
            rows.append(out)
    if not rows:
        raise ValueError("No phenotype phrases found after splitting clinical_phenotypes.")
    return pd.DataFrame(rows)


def map_prelisted_phenotypes(df_long: pd.DataFrame,
                             embeddings_model,
                             index,
                             docs,
                             system_message: str,
                             keep_top: int = 15,
                             use_llm_mapping: bool = True) -> pd.DataFrame:
    """
    Map pre-listed phenotype phrases to HPO IDs.
    This bypasses the note-extraction LLM step because clinical_phenotypes already
    contains phenotype phrases.
    """
    results = []
    for _, row in tqdm(df_long.iterrows(), total=len(df_long), desc="Mapping phenotypes", unit="phenotype"):
        phrase = str(row["clinical_phenotype"]).strip()
        qv = embed_query(phrase, embeddings_model, metric="cosine")
        metadata = _collect_metadata_best(
            phrase=phrase,
            query_vec=qv,
            index=index,
            docs=docs,
            top_k=500,
            similarity_threshold=0.35,
            min_unique=keep_top,
            max_unique=keep_top,
        )

        cluster_idx = build_cluster_index(metadata)
        hpo_id = extract_hpo_term(phrase, metadata, cluster_idx)
        method = "local_exact_or_fuzzy" if hpo_id else "no_local_match"
        raw_llm_resp = ""

        if not hpo_id and use_llm_mapping:
            row_df = pd.DataFrame([{
                "phrase": phrase,
                "category": "Abnormal",
                "unique_metadata": metadata,
                "original_sentence": phrase,
                "patient_id": row.get("patient_id"),
            }])
            out_df = generate_hpo_terms(row_df, system_message)
            if not out_df.empty:
                hpo_id = out_df.at[0, "HPO_Terms"][0].get("HPO_Term")
                method = out_df.at[0, "llm_parse_reason"]
                raw_llm_resp = out_df.at[0, "raw_llm_resp"]

        out = row.to_dict()
        out["hpo_term"] = (hpo_id or "")
        out["mapping_method"] = method
        out["top_hpo_candidates"] = json.dumps(
            [{"hpo_id": m.get("hp_id"), "term": m.get("phrase"), "similarity": m.get("similarity")} for m in metadata],
            ensure_ascii=False,
        )
        out["raw_llm_resp"] = raw_llm_resp
        results.append(out)

    return pd.DataFrame(results)


def make_wide_hpo_output(long_df: pd.DataFrame) -> pd.DataFrame:
    """
    Produce one output row per original input row with comma-separated HPO IDs.
    Retains all original identifier/metadata columns, including Gene_name and
    database_name when present.
    """
    per_phenotype_cols = {
        "clinical_phenotype", "phrase", "category", "hpo_term",
        "mapping_method", "top_hpo_candidates", "raw_llm_resp"
    }
    group_cols = [c for c in long_df.columns if c not in per_phenotype_cols]
    if not group_cols:
        group_cols = ["source_row"]

    wide = (
        long_df
        .groupby(group_cols, dropna=False)
        .agg(
            clinical_phenotype=("clinical_phenotype", lambda x: ", ".join([str(v) for v in x if str(v).strip()])),
            hpo_term=("hpo_term", lambda x: ", ".join([str(v) for v in x if str(v).strip()])),
        )
        .reset_index()
    )
    return wide


def output_paths_for_input(input_path: str, output: str = None) -> (str, str):
    """
    Return long and wide CSV paths for an input file.
    If --output is a directory or multiple inputs are supplied by caller, use the
    input stem. If --output is a .csv path, derive _long/_wide from that path.
    """
    stem = os.path.splitext(os.path.basename(input_path))[0]
    if output:
        if output.lower().endswith(".csv"):
            base = os.path.splitext(output)[0]
            return f"{base}_long.csv", f"{base}_wide.csv"
        os.makedirs(output, exist_ok=True)
        return os.path.join(output, f"{stem}_hpo_long.csv"), os.path.join(output, f"{stem}_hpo_wide.csv")
    return f"{stem}_hpo_long.csv", f"{stem}_hpo_wide.csv"


def run_batch_phenotype_file(input_path: str,
                             output: str = None,
                             phenotype_col: str = "clinical_phenotypes",
                             delimiter: str = ",",
                             keep_top: int = 15,
                             use_llm_mapping: bool = True,
                             meta_path: str = "hpo_meta.json",
                             vec_path: str = "hpo_embedded.npz"):
    """
    End-to-end batch mode for files with clinical_phenotypes.
    Saves:
      - *_hpo_long.csv: one row per phenotype phrase
      - *_hpo_wide.csv: one row per original input row with joined HPO IDs
    """
    timestamped_print(f"Loading input file: {input_path}")
    raw = read_table_auto(input_path)
    long_input = standardize_phenotype_file(raw, phenotype_col=phenotype_col, delimiter=delimiter)

    if use_llm_mapping:
        check_and_initialize()

    emb_model = initialize_embeddings_model(use_sbert=True)
    docs, emb_matrix = load_vector_db(meta_path=meta_path, vec_path=vec_path)
    index = create_faiss_index(emb_matrix, metric="cosine")

    mapped = map_prelisted_phenotypes(
        long_input,
        embeddings_model=emb_model,
        index=index,
        docs=docs,
        system_message=system_message_II,
        keep_top=keep_top,
        use_llm_mapping=use_llm_mapping,
    )

    long_out, wide_out = output_paths_for_input(input_path, output=output)
    mapped.to_csv(long_out, index=False)
    make_wide_hpo_output(mapped).to_csv(wide_out, index=False)
    logger.log(f"Saved long phenotype-level output to {long_out}")
    logger.log(f"Saved wide sample/gene-level output to {wide_out}")
    return long_out, wide_out


def parse_args():
    parser = argparse.ArgumentParser(
        description="RAG-HPO pipeline. Use --input for batch files with clinical_phenotypes, or run with no args for the original interactive mode."
    )
    parser.add_argument("-i", "--input", nargs="+", help="One or more CSV/TSV files containing clinical_phenotypes.")
    parser.add_argument("-o", "--output", default=None, help="Output directory, or a CSV prefix path for one input file.")
    parser.add_argument("--phenotype-col", default="clinical_phenotypes", help="Phenotype-list column name. Default: clinical_phenotypes")
    parser.add_argument("--phenotype-delimiter", default=",", help="Delimiter inside clinical_phenotypes. Default: comma. Use ';' if phenotype names contain commas.")
    parser.add_argument("--keep-top", type=int, default=15, help="Number of HPO candidates to retrieve per phenotype. Default: 15")
    parser.add_argument("--no-llm-mapping", action="store_true", help="Use only local exact/fuzzy/vector candidate matching; do not call the LLM for unresolved terms.")
    parser.add_argument("--meta-path", default="hpo_meta.json", help="Path to hpo_meta.json")
    parser.add_argument("--vec-path", default="hpo_embedded.npz", help="Path to hpo_embedded.npz")
    return parser.parse_args()


def main():
    args = parse_args()
    if args.input:
        output_arg = args.output
        if len(args.input) > 1 and output_arg and output_arg.lower().endswith(".csv"):
            raise ValueError("When processing multiple input files, --output must be a directory, not a single CSV file.")
        for input_path in args.input:
            run_batch_phenotype_file(
                input_path=input_path,
                output=output_arg,
                phenotype_col=args.phenotype_col,
                delimiter=args.phenotype_delimiter,
                keep_top=args.keep_top,
                use_llm_mapping=not args.no_llm_mapping,
                meta_path=args.meta_path,
                vec_path=args.vec_path,
            )
    else:
        interactive_pipeline()

                                                               
def interactive_pipeline():
                               
    if not check_and_initialize():
        print("Environment initialized.")
    timestamped_print("Starting HPO extraction pipeline...")
    start_time = time.time()

                                
    state = load_state(TEMP_FILES)
    for key, df in state.items():
        if not df.empty:
            timestamped_print(f"Loaded checkpoint '{key}' ({len(df)} rows)")
        else:
            timestamped_print(f"No checkpoint found for '{key}', starting fresh.")

                                   
    if state['combined'].empty:
        if input("Manual notes? (yes/no): ").strip().lower() == 'yes':
            notes = []
            while True:
                note = input("Note (or 'done'): ")
                if note.lower() == 'done':
                    break
                notes.append(note)
            df_input = pd.DataFrame({'clinical_note': notes})
        else:
            while True:
                fname = input("CSV filename: ")
                try:
                    raw = pd.read_csv(fname)
                    df_input = standardize_input(raw)
                    break
                except Exception as e:
                    print(f"Error loading CSV: {e}")
        state['input'] = validate_input(df_input)
        save_state_checkpoint(state, TEMP_FILES, keys=['input'])
    else:
        timestamped_print("Resuming from existing 'combined' checkpoint.")

                                      
    emb_model    = initialize_embeddings_model(use_sbert=True)
    docs, emb_matrix = load_vector_db(meta_path='hpo_meta.json', vec_path='hpo_embedded.npz')
    index        = create_faiss_index(emb_matrix, metric='cosine')
    cluster_index = build_cluster_index(docs)

    success = False
    try:
                                                 
        if state['combined'].empty:
            timestamped_print("Processing clinical notes...")
            combined = pd.DataFrame()
            pids     = sorted(state['input']['patient_id'].unique())
            total    = len(pids)
            for i, pid in enumerate(tqdm(pids, desc="Processing Notes", unit="note")):
                note = state['input'].loc[state['input']['patient_id'] == pid, 'clinical_note'].iloc[0]
                res  = process_row(note, system_message_I, emb_model, index, docs)
                if not res.empty:
                    res['patient_id'] = pid
                    combined = pd.concat([combined, res], ignore_index=True)
                                           
                if (i + 1) % 20 == 0 or (i + 1) == total:
                    state['combined'] = combined.copy()
                    save_state_checkpoint(state, TEMP_FILES, keys=['combined'])
            state['combined'] = combined.copy()
            save_state_checkpoint(state, TEMP_FILES, keys=['combined'])
        else:
            timestamped_print("Skipped clinical processing; checkpoint exists.")

                                          
        if state['exact'].empty or state['non_exact'].empty:
            timestamped_print("Splitting exact vs non-exact…")
            df = state['combined'].copy()

                                               
            if 'HPO_Term' not in df.columns:
                df['HPO_Term'] = np.nan

                                              
            if not df.empty:
                df['HPO_Term'] = (
                    df.apply(
                        lambda r: extract_hpo_term(r['phrase'], r['unique_metadata'], cluster_index)
                                if pd.isna(r['HPO_Term']) else r['HPO_Term'],
                        axis=1
                    )
                    .astype(object)
                    .where(lambda x: pd.notna(x), np.nan)
                )

            exact_df, non_exact_df = split_exact_nonexact(df, hpo_term_col='HPO_Term')
            state['exact']     = exact_df
            state['non_exact'] = non_exact_df
            save_state_checkpoint(state, TEMP_FILES, keys=['exact', 'non_exact'])
        else:
            timestamped_print("Skipped splitting; checkpoints exist.")

                                           
        non_ex = state['non_exact'].copy()
        for col in ("llm_parse_reason", "raw_llm_resp"):
            non_ex[col] = non_ex.get(col, pd.Series(dtype="object")).astype("object")

        idxs = non_ex[
            (non_ex['category'] == 'Abnormal') &
            (non_ex['HPO_Term'].isna()) &
            (non_ex['HPO_Term'] != "No Candidate Fit")
        ].index

        if not idxs.empty:
            timestamped_print(f"Generating HPO for {len(idxs)} entries...")
            counter = 0
            for i, idx in enumerate(tqdm(idxs, desc="Generating HPO", unit="entry")):
                row_df = non_ex.loc[[idx]]
                out_df = generate_hpo_terms(row_df, system_message_II)
                hp     = (out_df.at[0, 'HPO_Terms'][0]['HPO_Term']
                          if not out_df.empty else None)
                                                    
                if 'llm_parse_reason' in out_df.columns:
                    non_ex.at[idx, 'llm_parse_reason'] = out_df.at[0, 'llm_parse_reason']
                if 'raw_llm_resp' in out_df.columns:
                    non_ex.at[idx, 'raw_llm_resp']       = out_df.at[0, 'raw_llm_resp']
                non_ex.at[idx, 'HPO_Term'] = hp or "No Candidate Fit"

                counter += 1
                if counter >= 50 or (i + 1) == len(idxs):
                    state['non_exact'] = non_ex.copy()
                    save_state_checkpoint(state, TEMP_FILES, keys=['non_exact'])
                    counter = 0
        else:
            timestamped_print("No non-exact entries to process.")

                                  
        if state['final'].empty:
            timestamped_print("Compiling final results...")
            merged = pd.concat([state['exact'], state['non_exact']], ignore_index=True)
            merged = merged.dropna(subset=['HPO_Term'])
            if not merged.empty:
                grouped = (
                    merged
                      .groupby('patient_id')[['phrase','category','HPO_Term']]
                      .apply(lambda g: g.to_dict('records'))
                      .reset_index(name='HPO_Terms')
                )
                state['final'] = grouped.copy()
            else:
                state['final'] = pd.DataFrame(columns=['patient_id','HPO_Terms'])
            save_state_checkpoint(state, TEMP_FILES, keys=['final'])
        else:
            timestamped_print("Skipped final compilation; checkpoint exists.")

                   
        process_results(state['final'])
        success = True
        logger.log(f"Pipeline completed in {time.time() - start_time:.2f}s")

    except Exception as e:
        logger.log(f"Pipeline error: {e}. Saving progress and exiting.")
        save_state_checkpoint(state, TEMP_FILES)
        traceback.print_exc()
                     

    finally:
        cleanup(TEMP_FILES, success)

                                                                            
import requests
from tqdm import tqdm
import time

def get_ols_term_status(hpo_id, max_retries=3, sleep_seconds=1):
                                                    
    if not hpo_id.startswith("HP:"):
        print(f"[SKIP] Invalid HPO ID format: {hpo_id}")
        return False, None, "invalid_format"
    iri = f"http://purl.obolibrary.org/obo/{hpo_id.replace(':', '_')}"
    url = f"https://www.ebi.ac.uk/ols4/api/ontologies/hp/terms?iri={requests.utils.quote(iri)}"
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.get(url, timeout=10)
            r.raise_for_status()
            data = r.json()
            term = data.get("_embedded", {}).get("terms", [{}])[0]
            is_obsolete = term.get("is_obsolete", False)
            replacement_id = term.get("term_replaced_by")
            return is_obsolete, replacement_id, None
        except requests.exceptions.RequestException as e:
            print(f"[WARN] {hpo_id} failed (attempt {attempt}): {e}")
            if attempt < max_retries:
                time.sleep(sleep_seconds * attempt)
            else:
                return False, None, str(e)
    return False, None, "unknown_error"

def process_and_replace_all(infile, outfile):
                                                                
    failures = []
    replaced_count = 0
    skipped_count = 0
    with open(infile, newline='') as rf:
        reader = list(csv.DictReader(rf))
        fieldnames = reader[0].keys() | {"was_replaced", "original_term"}
        with open(outfile, 'w', newline='') as wf:
            writer = csv.DictWriter(wf, fieldnames=fieldnames)
            writer.writeheader()
            for row in tqdm(reader, desc="Processing HPO terms", unit="row"):
                hpo_field = row.get("hpo_term", "").strip()
                if not hpo_field or hpo_field.lower() == "none":
                    row["original_term"] = hpo_field
                    row["was_replaced"] = "False"
                    skipped_count += 1
                    writer.writerow(row)
                    continue
                hpo_ids = [h.strip() for h in hpo_field.split(",") if h.strip().startswith("HP:")]
                replaced_ids = []
                was_any_replaced = False
                for hpo_id in hpo_ids:
                    is_obs, replacement, error = get_ols_term_status(hpo_id)
                    if error:
                        failures.append({"hpo_id": hpo_id, "error": error, "row": row})
                        replaced_ids.append(hpo_id)
                        continue
                    if is_obs and replacement:
                        replaced_ids.append(replacement)
                        was_any_replaced = True
                        replaced_count += 1
                        print(f"[REPLACED] {hpo_id} → {replacement}")
                    elif is_obs and not replacement:
                        print(f"[OBSOLETE w/o replacement] {hpo_id}")
                        replaced_ids.append(hpo_id)
                    else:
                        replaced_ids.append(hpo_id)
                row["original_term"] = hpo_field
                row["hpo_term"] = ", ".join(replaced_ids)
                row["was_replaced"] = str(was_any_replaced)
                writer.writerow(row)
    print(f"\n✅ Batch complete. Updated file saved to:\n{outfile}")
    print(f"🟢 Terms replaced: {replaced_count}")
    print(f"🟡 Skipped (empty or 'none'): {skipped_count}")
    print(f"🔴 Failed API lookups: {len(failures)}")
    if failures:
        failfile = outfile.replace(".csv", "_failures.csv")
        with open(failfile, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=["hpo_id", "error", "row"])
            writer.writeheader()
            writer.writerows(failures)
        print(f"🗂️ Failures saved to: {failfile}")


import pandas as pd
import re                                 

def enrich_results_with_hpo_info(results_csv: str,
                                 hpo_full_csv: str,
                                 output_csv: str):
    """
    Read your pipeline results (with column 'hpo_term') and the full HPO terms file,
    replace any alt_id in 'hpo_term' with its canonical hp_id, then merge in
    alt_ids, snomedct, and umls by matching hpo_term → hp_id, and save.
    """
                                                               
    results_df = pd.read_csv(results_csv, dtype=str).fillna('')

                                                                  
    hpo_full_df = pd.read_csv(hpo_full_csv, dtype=str).fillna('')
    hpo_info_df = (
        hpo_full_df
        .loc[:, ['hp_id', 'alt_ids', 'snomedct', 'umls']]
        .drop_duplicates(subset=['hp_id'])
    )

                                                                         
    alt_map = {}
    for hp_id, alt_ids in zip(hpo_info_df['hp_id'], hpo_info_df['alt_ids']):
        if not alt_ids:
            continue
        for alt in re.split(r'[;,]\s*', alt_ids):
            alt = alt.strip()
            if alt:
                alt_map[alt] = hp_id

                                                                              
    original_terms = results_df['hpo_term'].copy()                        
    results_df['hpo_term'] = results_df['hpo_term'].apply(
        lambda x: alt_map.get(x, x)
    )
    num_replaced = (results_df['hpo_term'] != original_terms).sum()           
    print(f"[INFO] Replaced {num_replaced} alt_id entries with canonical hp_id")           

                          
    enriched_df = results_df.merge(
        hpo_info_df,
        how='left',
        left_on='hpo_term',
        right_on='hp_id'
    )

                                    
    enriched_df.drop(columns=['hp_id'], inplace=True)

                                     
    enriched_df.to_csv(output_csv, index=False)


if __name__ == '__main__':
    main()

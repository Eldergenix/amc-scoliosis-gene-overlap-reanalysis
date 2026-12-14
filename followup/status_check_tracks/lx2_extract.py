"""LX2 extraction: scoliosis status counts for one gene's patients in one paper (MACHINE EXTRACTION, quote-checked).
Prompt v2: presence logic as v1; absence split into explicit / from-frequency / general-negative (atlas absent = explicit + from-frequency).
norm() and quote_found() are copied unchanged from v1 (lx_extract.py)."""
import re, json, hashlib, unicodedata, time
PROMPT_VERSION = "v2a"
MAX_CHARS = 160000
MAX_TOKENS = 3000
RETRY_MAX_TOKENS = 6000
TOOL = {"name": "record_scoliosis_counts", "description": "Record what the paper states about scoliosis in the target gene's patients.",
 "input_schema": {"type": "object", "properties": {
  "n_individuals": {"type": ["integer", "null"], "description": "Individuals with a variant in the target gene who are newly described in THIS paper (not cases cited from earlier literature). null if it cannot be determined."},
  "n_scoliosis_present": {"type": ["integer", "null"], "description": "Of those, how many are stated to have scoliosis (including kyphoscoliosis)."},
  "n_absent_explicit": {"type": ["integer", "null"], "description": "Of those, how many are stated NOT to have scoliosis by a statement or table entry about scoliosis, spinal curvature or the spine itself (category 2)."},
  "n_absent_from_frequency": {"type": ["integer", "null"], "description": "Of those, how many are absent by the cohort frequency rule (n-k of a 'k of n' scoliosis count; category 3)."},
  "n_absent_general_negative": {"type": ["integer", "null"], "description": "Of those, how many are covered only by a general negative statement that does not name scoliosis, spinal curvature or the spine (category 4)."},
  "n_not_stated": {"type": ["integer", "null"], "description": "Of those, how many have no statement about scoliosis either way (category 5)."},
  "any_scoliosis_present": {"type": "string", "enum": ["yes", "no", "unclear"]},
  "present_quotes": {"type": "array", "items": {"type": "string"}, "description": "Up to 3 short VERBATIM quotes (max 25 words each, copied exactly from the text, one table row or sentence fragment) that show scoliosis present in a target-gene patient."},
  "absent_explicit_quotes": {"type": "array", "items": {"type": "string"}, "description": "Up to 3 short VERBATIM quotes supporting n_absent_explicit."},
  "frequency_quotes": {"type": "array", "items": {"type": "string"}, "description": "Up to 3 short VERBATIM quotes giving the 'k of n' scoliosis count used for n_absent_from_frequency."},
  "general_negative_quotes": {"type": "array", "items": {"type": "string"}, "description": "Up to 3 short VERBATIM quotes supporting n_absent_general_negative."},
  "curve_details": {"type": "string", "description": "Curve type, location, severity (e.g. Cobb angle) if stated, else ''."},
  "age_at_recognition": {"type": "string", "description": "Age when scoliosis was first noted, if stated, else ''."},
  "spinal_surgery": {"type": "string", "enum": ["yes", "no", "not stated"]},
  "patient_data_only_in_supplement_or_image": {"type": "boolean", "description": "true if individual-level clinical data for the target gene's patients (e.g. a per-patient phenotype table) are in supplementary files or images that are not part of the text below."},
  "notes": {"type": "string", "description": "One or two sentences on any difficulty (e.g. counts ambiguous, cohort aggregated, how the frequency rule was applied)."}},
  "required": ["n_individuals", "n_scoliosis_present", "n_absent_explicit", "n_absent_from_frequency", "n_absent_general_negative", "n_not_stated", "any_scoliosis_present",
               "present_quotes", "absent_explicit_quotes", "frequency_quotes", "general_negative_quotes", "curve_details", "age_at_recognition", "spinal_surgery",
               "patient_data_only_in_supplement_or_image", "notes"]}}
INSTRUCTIONS = """You are extracting data from a published clinical genetics paper for a research database.
Target gene: {gene}

Task: consider only the individuals with a variant in {gene} who are newly described in this paper (patients, affected relatives and fetuses the authors report themselves; not cases summarised from earlier publications). Record how many there are and what the paper states about SCOLIOSIS in them.

Place every such individual in exactly ONE of five categories; when n_individuals is known the five counts must add up to it. If an individual fits several, use the first that applies.
1. present: stated to have scoliosis.
2. absent_explicit: stated NOT to have scoliosis by a statement or table entry about scoliosis, spinal curvature or the spine itself, for that individual or for a group that clearly includes them (e.g. 'no scoliosis', 'scoliosis was absent', 'straight spine', 'normal spine', 'spine radiograph normal', 'no spinal deformity', or a '-', 'no', 'absent' or '0' entry in a scoliosis row or column of a table).
3. absent_from_frequency (COHORT FREQUENCY RULE): when the paper gives the number with scoliosis among the target gene's newly described individuals as 'k of n', 'k/n', a percentage with its denominator, or a table row or cell with such a count, and the n individuals of that denominator were evidently all assessed for scoliosis (the count is reported for that set of individuals), then the other n-k individuals of that denominator are absent_from_frequency. Apply this rule every time it fits, in small and in large cohorts alike. Do not apply it when no denominator is given (e.g. only 'three patients had scoliosis'), when the denominator is unclear, or for individuals outside the denominator. If the denominator mixes newly described {gene} individuals with others, count only those you can attribute and explain in notes. Individuals who also have their own explicit entry go in category 2, never in both.
4. absent_general_negative: the only negative statement covering the individual is a general one that does not name scoliosis, spinal curvature or the spine (e.g. 'no skeletal abnormalities', 'no other malformations', 'physical examination was otherwise normal', 'no dysmorphic features'). Record these here; they are NOT counted as absent.
5. not_stated: no statement either way. Silence is 'not stated', never absent. A statement about kyphosis, lordosis or vertebrae alone is not a statement about scoliosis.

Rules:
- Scoliosis means lateral curvature of the spine, including kyphoscoliosis and any qualified form (thoracic, lumbar, congenital, progressive, neuromuscular). Isolated kyphosis, lordosis, 'spinal deformity' or vertebral anomalies without the word scoliosis do NOT count as present.
- Use only what is written in the text below. Do not use outside knowledge about the gene or disease. If the text does not allow a count, give null.
- Quotes must be copied character for character from the text below (a sentence fragment or one table row). Do not paraphrase and do not join separate passages. Every non-zero count needs at least one quote in its own field: present_quotes, absent_explicit_quotes, frequency_quotes (the passage or table row that gives k of n), general_negative_quotes.
- any_scoliosis_present: 'yes' if at least one such individual is stated to have scoliosis, 'no' if none is, 'unclear' if the text is ambiguous.

Paper text:
<<<
{text}
>>>
"""
def norm(s):
    s = unicodedata.normalize("NFKD", s).lower()
    s = re.sub(r"[\u2010-\u2015\u2212]", "-", s)
    return re.sub(r"[^a-z0-9]+", " ", s).strip()
def quote_found(q, text_norm):
    qn = norm(q)
    return len(qn) >= 8 and qn in text_norm
def config_sha256():
    blob = json.dumps(dict(v=PROMPT_VERSION, tool=TOOL, instr=INSTRUCTIONS, max_chars=MAX_CHARS, max_tokens=MAX_TOKENS, retry=RETRY_MAX_TOKENS), sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()
def build_request(gene, text, model=None, max_tokens=None):
    r = {"prompt": INSTRUCTIONS.format(gene=gene, text=text[:MAX_CHARS]), "tools": [TOOL],
         "tool_choice": {"type": "tool", "name": TOOL["name"]}, "max_tokens": max_tokens or MAX_TOKENS}
    if model: r["model"] = model
    return r
def _int(x):
    try: return int(x) if x is not None else 0
    except (TypeError, ValueError): return 0
QFIELDS = {"present": "present_quotes", "explicit": "absent_explicit_quotes", "frequency": "frequency_quotes", "general": "general_negative_quotes"}
CFIELDS = {"explicit": "n_absent_explicit", "frequency": "n_absent_from_frequency", "general": "n_absent_general_negative"}
def postprocess(out, text):
    """Quote check (v1 rule): a call or count counts only if at least one of its own quotes is found in the text."""
    tn = norm(text); o = dict(out); nq = nv = 0
    for k, f in QFIELDS.items():
        qs = [q for q in (o.get(f) or []) if isinstance(q, str)]
        o[f] = qs; o[f + "_verified"] = [q for q in qs if quote_found(q, tn)]; nq += len(qs); nv += len(o[f + "_verified"])
    o["n_quotes"] = nq; o["n_quotes_verified"] = nv
    o["call_present_raw"] = bool(o.get("any_scoliosis_present") == "yes" or _int(o.get("n_scoliosis_present")) >= 1)
    o["call_present_verified"] = bool(o["call_present_raw"] and len(o["present_quotes_verified"]) >= 1)
    for k, f in CFIELDS.items():
        raw = _int(o.get(f)); o[f"abs_{k}_raw"] = raw
        o[f"abs_{k}_verified"] = raw if (raw >= 1 and len(o[QFIELDS[k] + "_verified"]) >= 1) else 0
    o["absent_atlas_raw"] = o["abs_explicit_raw"] + o["abs_frequency_raw"]
    o["absent_atlas_verified"] = o["abs_explicit_verified"] + o["abs_frequency_verified"]
    o["call_absent_raw"] = o["absent_atlas_raw"] >= 1
    o["call_absent_verified"] = o["absent_atlas_verified"] >= 1
    o["call_absent_with_general_verified"] = (o["absent_atlas_verified"] + o["abs_general_verified"]) >= 1
    o["n_present_verified"] = _int(o.get("n_scoliosis_present")) if o["call_present_verified"] else 0
    cats = [o.get(c) for c in ["n_scoliosis_present", "n_absent_explicit", "n_absent_from_frequency", "n_absent_general_negative", "n_not_stated"]]
    o["categories_sum_ok"] = bool(o.get("n_individuals") is not None and all(c is not None for c in cats) and sum(_int(c) for c in cats) == _int(o.get("n_individuals")))
    return o
def run_pairs(pairs, texts, llm, model, ledger_path, tag, max_concurrency=12):
    """pairs: list of dicts with pm, hgnc_id, symbol. texts: dict pm -> text. Returns list of output dicts (postprocessed).
    Technical retries: an API error or a response without tool input is retried up to twice; stop_reason 'max_tokens' is retried once with RETRY_MAX_TOKENS."""
    results = [None] * len(pairs); todo = list(range(len(pairs))); attempt = 0
    while todo and attempt < 3:
        reqs = [build_request(pairs[i]["symbol"], texts[pairs[i]["pm"]], model=model,
                              max_tokens=RETRY_MAX_TOKENS if (results[i] or {}).get("_trunc") else None) for i in todo]
        res = llm(reqs, max_concurrency=max_concurrency); nxt = []
        with open(ledger_path, "a") as L:
            for i, r in zip(todo, res):
                u = (r or {}).get("usage") or {}
                L.write(json.dumps(dict(tag=tag, pm=pairs[i]["pm"], hgnc_id=pairs[i]["hgnc_id"], attempt=attempt, model=r.get("model") if isinstance(r, dict) else None,
                                        in_tok=u.get("input_tokens"), out_tok=u.get("output_tokens"), stop=r.get("stop_reason") if isinstance(r, dict) else None,
                                        error=r.get("error") if isinstance(r, dict) else "none", utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))) + "\n")
                tu = r.get("tool_use") if isinstance(r, dict) else None
                if isinstance(r, dict) and "error" not in r and tu and r.get("stop_reason") != "max_tokens":
                    o = postprocess(tu["input"], texts[pairs[i]["pm"]][:MAX_CHARS])
                    o.update(pm=pairs[i]["pm"], symbol=pairs[i]["symbol"], hgnc_id=pairs[i]["hgnc_id"], model=r.get("model"), in_tok=u.get("input_tokens"),
                             out_tok=u.get("output_tokens"), stop=r.get("stop_reason"), prompt_version=PROMPT_VERSION, attempts=attempt + 1,
                             text_sha256=hashlib.sha256(texts[pairs[i]["pm"]].encode()).hexdigest())
                    results[i] = o
                else:
                    results[i] = dict(_trunc=isinstance(r, dict) and r.get("stop_reason") == "max_tokens", _err=str((r or {}).get("error", r.get("stop_reason") if isinstance(r, dict) else r))[:200])
                    nxt.append(i)
        todo = nxt; attempt += 1
    for i in todo:
        results[i] = dict(pm=pairs[i]["pm"], symbol=pairs[i]["symbol"], hgnc_id=pairs[i]["hgnc_id"], failed=True, error=results[i].get("_err"), prompt_version=PROMPT_VERSION)
    return results

"""LX extraction: scoliosis status counts for one gene's patients in one paper (machine extraction, with quote check)."""
import re, unicodedata
PROMPT_VERSION = "v1"
TOOL = {"name": "record_scoliosis_counts", "description": "Record what the paper states about scoliosis in the target gene's patients.",
 "input_schema": {"type": "object", "properties": {
  "n_individuals": {"type": ["integer", "null"], "description": "Individuals with a variant in the target gene who are newly described in THIS paper (not cases cited from earlier literature). null if it cannot be determined."},
  "n_scoliosis_present": {"type": ["integer", "null"], "description": "Of those, how many are stated to have scoliosis (including kyphoscoliosis)."},
  "n_scoliosis_absent": {"type": ["integer", "null"], "description": "Of those, how many are explicitly stated NOT to have scoliosis (e.g. 'no scoliosis', 'spine normal', a table cell '-' or 'no' in a scoliosis column)."},
  "n_not_stated": {"type": ["integer", "null"], "description": "Of those, how many have no statement about scoliosis either way."},
  "any_scoliosis_present": {"type": "string", "enum": ["yes", "no", "unclear"]},
  "present_quotes": {"type": "array", "items": {"type": "string"}, "description": "Up to 3 short VERBATIM quotes (max 25 words each, copied exactly from the text, one table row or sentence fragment) that show scoliosis present in a target-gene patient."},
  "absent_quotes": {"type": "array", "items": {"type": "string"}, "description": "Up to 3 short VERBATIM quotes showing scoliosis explicitly absent in a target-gene patient."},
  "curve_details": {"type": "string", "description": "Curve type, location, severity (e.g. Cobb angle) if stated, else ''."},
  "age_at_recognition": {"type": "string", "description": "Age when scoliosis was first noted, if stated, else ''."},
  "spinal_surgery": {"type": "string", "enum": ["yes", "no", "not stated"]},
  "patient_data_only_in_supplement_or_image": {"type": "boolean"},
  "notes": {"type": "string", "description": "One sentence on any difficulty (e.g. counts ambiguous, cohort aggregated)."}},
  "required": ["n_individuals", "n_scoliosis_present", "n_scoliosis_absent", "n_not_stated", "any_scoliosis_present", "present_quotes", "absent_quotes", "curve_details", "age_at_recognition", "spinal_surgery", "patient_data_only_in_supplement_or_image", "notes"]}}
INSTRUCTIONS = """You are extracting data from a published clinical genetics paper for a research database.
Target gene: {gene}

Task: consider only the individuals with a variant in {gene} who are newly described in this paper (patients, affected relatives and fetuses the authors report themselves; not cases summarised from earlier publications). Record how many there are and what the paper states about SCOLIOSIS in them.

Rules:
- Scoliosis means lateral curvature of the spine, including kyphoscoliosis and any qualified form (thoracic, lumbar, congenital, progressive, neuromuscular). Isolated kyphosis, lordosis, 'spinal deformity' or vertebral anomalies without the word scoliosis do NOT count as present.
- 'Absent' requires an explicit statement for that patient or group (text such as 'no scoliosis' or 'normal spine', or a negative entry in a scoliosis column of a table). Silence is 'not stated', never 'absent'.
- Use only what is written in the text below. Do not use outside knowledge about the gene or disease. If the text does not allow a count, give null.
- Quotes must be copied character for character from the text below (a sentence fragment or one table row). Do not paraphrase and do not join separate passages.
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
def build_request(gene, text, model=None, max_chars=160000):
    r = {"prompt": INSTRUCTIONS.format(gene=gene, text=text[:max_chars]), "tools": [TOOL],
         "tool_choice": {"type": "tool", "name": TOOL["name"]}, "max_tokens": 1500}
    if model: r["model"] = model
    return r
def postprocess(out, text):
    tn = norm(text); o = dict(out)
    pq = [q for q in o.get("present_quotes", []) if isinstance(q, str)]; aq = [q for q in o.get("absent_quotes", []) if isinstance(q, str)]
    o["present_quotes_verified"] = [q for q in pq if quote_found(q, tn)]; o["absent_quotes_verified"] = [q for q in aq if quote_found(q, tn)]
    o["n_quotes"] = len(pq) + len(aq); o["n_quotes_verified"] = len(o["present_quotes_verified"]) + len(o["absent_quotes_verified"])
    o["call_present_raw"] = bool(o.get("any_scoliosis_present") == "yes" or (o.get("n_scoliosis_present") or 0) >= 1)
    o["call_present_verified"] = bool(o["call_present_raw"] and len(o["present_quotes_verified"]) >= 1)
    o["call_absent_raw"] = bool((o.get("n_scoliosis_absent") or 0) >= 1)
    o["call_absent_verified"] = bool(o["call_absent_raw"] and len(o["absent_quotes_verified"]) >= 1)
    return o

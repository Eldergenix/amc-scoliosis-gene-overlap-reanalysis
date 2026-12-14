#!/usr/bin/env python3
"""Build the manuscript and Supplementary Materials PDFs in the published
Genes (MDPI) page layout, without the publisher's logo, name or notices.

Sources: src/*.md (Markdown from the Claude Science project), src/figures/.
Needs pandoc and tectonic. Output: out/*.pdf. build/ holds self-contained
LaTeX sources (pure ASCII, \pdfoutput=1, relative paths) that also compile
with pdfLaTeX, as arXiv requires; arxiv.py packages them.

    python3 build.py            # both documents
    python3 build.py main       # manuscript only
"""
import csv
import json
import shutil
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC, BUILD, OUT = HERE / "src", HERE / "build", HERE / "out"

FIGURES = {  # Claude Science artifact version id -> figure file
    "6f4ffbf8-98c8-4b37-869c-b5e2195ba2da": "fig1_m0_overlap_and_contrast.png",
    "bd8b6371-8427-4bd7-b661-467bb602702a": "fig7_ext_primary_tests.png",
    "ea216bed-25c9-467e-9a4e-baed34ab5525": "fig8_tier3_primary_tests.png",
    "107daffc-9e11-42e7-843d-72d76f350f0d": "ev5_figure.png",
    "8cdb4646-2451-4ef7-887d-8aa3bcc1abd0": "fig2_m1_crossvalidation_and_chr5.png",
    "084862e6-05a4-41fa-9084-daa35e608410": "fig3_m2_persistent_homology.png",
    "5dd38676-d050-4bfe-b9ef-f9f9fcdb3050": "fig4_m3_variants_and_gwas.png",
    "08cad99a-1e30-45eb-a252-2c4ecde01864": "fig5_m4_rod_model.png",
    "091b9c7b-f08a-450a-91af-072b04ff5835": "fig6_m5_sign_filter.png",
}

DOCS = {
    "main": ("AMC_SC_Genes_manuscript.md", "AMC_SC_manuscript"),
    "supp": ("AMC_SC_Genes_supplementary_materials.md", "AMC_SC_supplementary_materials"),
}

YEAR = "2026"
AUTHOR_SHORT = "Creadore, S.G."
LICENSE = (r"\textbf{Copyright:} \textcopyright{} " + YEAR + r" by the author. This article "
           r"is distributed under the terms and conditions of the Creative Commons "
           r"Attribution (CC BY) license (\url{https://creativecommons.org/licenses/by/4.0/}).")

SEP = "XXBLOCKSEPXX"


def md2tex(chunks):
    """Convert a list of Markdown snippets to LaTeX in one pandoc call."""
    if not chunks:
        return []
    doc = f"\n\n{SEP}\n\n".join(chunks)
    out = subprocess.run(
        ["pandoc", "-f", "markdown+autolink_bare_uris-auto_identifiers-implicit_figures",
         "-t", "latex", "--wrap=none"],
        input=doc, capture_output=True, text=True, check=True).stdout
    parts = [p.strip() for p in out.split(SEP)]
    if len(parts) != len(chunks):
        sys.exit(f"pandoc split mismatch: {len(parts)} parts for {len(chunks)} chunks")
    return [fix_tex(p) for p in parts]


def fix_tex(s):
    s = s.replace(r"\tightlist", "")
    # The text font has no superscript minus: set signed exponents in math.
    s = re.sub(r"\\textsuperscript\{[\u2212-](\d+)\}", r"\\ensuremath{^{-\1}}", s)
    # Let file paths and identifiers break after "/" and "_".
    s = re.sub(r"\\texttt\{([^{}]*)\}",
               lambda m: r"\texttt{" + m.group(1).replace("/", r"/\allowbreak{}")
               .replace(r"\_", r"\_\allowbreak{}") + "}", s)
    return s


ASCII = {  # pdfLaTeX (arXiv) reads the source as ASCII: spell out the rest
    "\u2212": r"\ensuremath{-}", "\u00d7": r"\ensuremath{\times}", "\u2265": r"\ensuremath{\geq}",
    "\u2264": r"\ensuremath{\leq}", "\u2032": r"\ensuremath{'}", "\u03b2": r"\ensuremath{\beta}",
    "\u00f6": r'\"{o}', "\u00fc": r'\"{u}', "\u00e4": r'\"{a}', "\u00f1": r"\~{n}", "\u00e3": r"\~{a}",
    "\u0161": r"\v{s}", "\u017d": r"\v{Z}", "\u00ed": r"\'{\i}", "\u00e1": r"\'{a}", "\u00e9": r"\'{e}",
    "\u00e7": r"\c{c}", "\u00a0": "~", "\u2013": "--", "\u2014": "---", "\u2018": "`", "\u2019": "'",
    "\u201c": "``", "\u201d": "''",
}


def to_ascii(s):
    s = "".join(ASCII.get(ch, ch) for ch in s)
    bad = sorted({ch for ch in s if ord(ch) > 127})
    if bad:
        sys.exit("no ASCII spelling for: " + " ".join(f"{c} U+{ord(c):04X}" for c in bad))
    return s


CITE = re.compile(r"\{\[\}(\d[\d,\u2013\-\s]*)\{\]\}")
XREF = re.compile(r"(?<!original )\b(Figures?|Tables?)(~|\s)(\d+(?:[a-z])?)\b(?!\s+of\b|\s*\\cref\{\[)")


def colour_refs(s):
    """Colour numeric citations and Figure/Table cross-references like links."""
    s = CITE.sub(lambda m: r"\cref{[" + m.group(1) + "]}", s)
    s = XREF.sub(lambda m: m.group(1) + "~" + r"\cref{" + m.group(3) + "}", s)
    return s


def cell_breaks(s):
    """Allow narrow table cells to break long formulas after "/"."""
    if "\\url" in s or "\\href" in s:
        return s
    return re.sub(r"([a-z)])/([a-zA-Z(])", r"\1/\\allowbreak{}\2", s)


def split_blocks(text):
    return [b.strip("\n") for b in re.split(r"\n\s*\n", text) if b.strip()]


def parse_table(lines):
    rows = [[c.strip() for c in re.split(r"(?<!\\)\|", ln.strip().strip("|"))] for ln in lines]
    if len({len(r) for r in rows}) != 1:
        sys.exit("table rows have different cell counts: " + lines[0][:60])
    head, sep, body = rows[0], rows[1], rows[2:]
    widths = [max(len(c.strip(":")), 3) for c in sep]
    aligns = []
    for c in sep:
        if c.startswith(":") and c.endswith(":"):
            aligns.append("center")
        elif c.endswith(":"):
            aligns.append("right")
        else:
            aligns.append("left")
    return head, body, widths, aligns


def table_tex(caption_md, lines, conv):
    """Full-measure table. Short tables float with the caption above; long
    tables break across pages with a "Table N. Cont." line."""
    head, body, _, aligns = parse_table(lines)
    n = len(head)
    plain = lambda c: re.sub(r"[*_`\\]", "", c)
    # Column widths (pt): at least the longest unbreakable word, the rest of
    # the 523.3 pt measure shared by typical cell length.
    FULL = 523.3
    minw, weights = [], []
    for j in range(n):
        lens = [len(plain(r[j])) for r in body if j < len(r)] or [1]
        words = [len(w) * 5.0 for r in body if j < len(r) for w in plain(r[j]).split()]
        words += [len(w) * 5.6 for w in plain(head[j]).split()]
        minw.append(max(words, default=10) + 9)
        weights.append(sum(lens) / len(lens) + 0.25 * max(lens))
    widths = list(minw)
    free = [j for j in range(n)]
    while True:
        rest = FULL - sum(widths[j] for j in range(n) if j not in free)
        tot = sum(weights[j] for j in free)
        share = {j: rest * weights[j] / tot for j in free}
        low = [j for j in free if share[j] < minw[j]]
        if not low:
            for j in free:
                widths[j] = share[j]
            break
        for j in low:
            widths[j] = minw[j]
            free.remove(j)
        if not free:
            break
    colspec = []
    for wd, a in zip(widths, aligns):
        width = f"{wd - 8:.1f}pt"
        ragged = {"left": r"\RaggedRight", "center": r"\centering", "right": r"\RaggedLeft"}[a]
        colspec.append(rf">{{{ragged}\arraybackslash}}p{{{width}}}")
    # A cell must not start a heading or a list.
    cellmd = lambda c: re.sub(r"^(#|\d+\.(?=\s|$)|[-+*](?=\s|$))", r"\\\1", c)
    cells = conv([cellmd(c) for c in head + [c for r in body for c in r]] +
                 ([caption_md] if caption_md else []))
    hcells, rest = cells[:n], cells[n:]
    cap = rest[-1] if caption_md else None
    bcells = rest[:-1] if caption_md else rest
    rows_tex = [" & ".join(bcells[i * n:(i + 1) * n]) + r" \\" for i in range(len(body))]
    header = " & ".join(rf"\textbf{{{h}}}" for h in hcells) + r" \\"
    caption = (r"\caption*{" + cap + "}") if cap else ""
    label = re.match(r"\*\*(Table S?\d+)\.\*\*", caption_md or "")
    if len(body) <= 18:
        return "\n".join([
            r"\begin{table}[htbp]", r"\begin{adjustwidth}{-\extralength}{0pt}", caption,
            r"\tablefont\begin{tabular}{@{}" + "".join(colspec) + "@{}}",
            r"\toprule", header, r"\midrule", *rows_tex, r"\bottomrule",
            r"\end{tabular}", r"\end{adjustwidth}", r"\end{table}", ""])
    cont = (r"\multicolumn{" + str(n) + r"}{@{}l}{\textbf{" + label.group(1) +
            r".} \textit{Cont.}}\\[3pt]") if label else ""
    out = []
    if cap:
        out += [r"\par\Needspace{8\baselineskip}",
                r"\begin{adjustwidth}{-\extralength}{0pt}\captionsetup{type=table}" + caption +
                r"\end{adjustwidth}\nopagebreak"]
    out += [r"{\tablefont\setlength{\LTleft}{-\extralength}\setlength{\LTright}{0pt}",
            r"\setlength{\LTpre}{" + ("0pt" if cap else "6pt") + "}",
            r"\begin{longtable}{@{}" + "".join(colspec) + "@{}}",
            r"\toprule", header, r"\midrule", r"\endfirsthead"]
    out += ([cont] if cont else []) + [r"\toprule", header, r"\midrule", r"\endhead",
                                         r"\bottomrule", r"\endlastfoot", r"\endfoot"]
    out += rows_tex + [r"\end{longtable}}", ""]
    return "\n".join(out)


FIG = re.compile(r"^!\[(.*)\]\(\{\{artifact:([0-9a-f\-]+)\}\}\)\s*$", re.S)


def figure_tex(caption_tex, artifact):
    fig = FIGURES[artifact]
    path = "figures/" + fig
    return "\n".join([
        r"\begin{figure}[htbp]",
        r"\begin{adjustwidth}{-\extralength}{0pt}",
        r"\centering",
        rf"\includegraphics[width=0.94\linewidth,height=0.46\textheight,keepaspectratio]{{{path}}}",
        r"\caption*{" + caption_tex + "}",
        r"\end{adjustwidth}",
        r"\end{figure}", ""])


def load_pmids():
    pm = {}
    with open(SRC / "AMC_SC_references_mdpi.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            m = re.search(r"https://doi\.org/(\S+?)[.;,]?(?:\s|$)", r["mdpi_entry"])
            if m and r.get("pmid"):
                pm[m.group(1).lower()] = r["pmid"].strip()
    return pm


def references_tex(lines, pmids):
    items, links = [], []
    for ln in lines:
        m = re.match(r"^(\d+)\.\s+(.*)$", ln.strip())
        if not m:
            sys.exit(f"unparsed reference line: {ln[:80]}")
        num, text = m.groups()
        found = []

        def repl(mm):
            doi = mm.group(1).rstrip(".;,")
            tail = mm.group(1)[len(doi):]
            found.append(doi)
            return f"XXDOI{len(found) - 1}XX" + tail
        text = re.sub(r"https://doi\.org/(\S+)", repl, text)
        items.append((num, text))
        links.append(found)
    conv = md2tex([t for _, t in items])
    out = [r"\begin{greferences}"]
    for (num, _), tex, dois in zip(items, conv, links):
        for k, doi in enumerate(dois):
            lnk = r"\href{https://doi.org/" + doi.replace("%", r"\%").replace("#", r"\#") + r"}{[CrossRef]}"
            pmid = pmids.get(doi.lower())
            if pmid and k == 0:
                lnk += r" \href{https://pubmed.ncbi.nlm.nih.gov/" + pmid + r"/}{[PubMed]}"
            tex = tex.replace(f"XXDOI{k}XX", lnk)
        out.append(r"\item[" + num + ".] " + tex)
    out.append(r"\end{greferences}")
    return "\n".join(out)


def build(key):
    md_name, out_name = DOCS[key]
    text = (SRC / md_name).read_text()
    body_md, refs_md = text.split("\n# References\n")
    blocks = split_blocks(body_md)

    kind = blocks[0].strip("*")                       # Article / Supplementary Materials
    title = re.sub(r"^#\s+|\s*\{-\}\s*$", "", blocks[1])
    author = blocks[2].strip("*")
    affil_line = blocks[3]
    affil, _, corr = affil_line.partition("; Correspondence:")
    corr = corr.strip()
    rest = blocks[4:]

    abstract = keywords = None
    if rest and rest[0].startswith("**Abstract:**"):
        abstract, keywords, rest = rest[0], rest[1], rest[2:]

    # Classify the remaining blocks.
    items = []          # (kind, payload)
    pending_caption = None
    in_back = False
    for b in rest:
        if b.startswith("**Supplementary Materials:**"):
            in_back = True
        if in_back:
            items.append(("back", b))
            continue
        if b.startswith("#"):
            level = len(b) - len(b.lstrip("#"))
            items.append((f"h{level}", b.lstrip("#").strip()))
        elif FIG.match(b):
            cap, art = FIG.match(b).groups()
            items.append(("fig", (cap, art)))
        elif b.startswith("Table:"):
            lines = b.split("\n")
            pending_caption = lines[0][len("Table:"):].strip()
            if len(lines) > 1 and lines[1].startswith("|"):
                items.append(("table", (pending_caption, lines[1:])))
                pending_caption = None
        elif all(ln.lstrip().startswith("|") for ln in b.split("\n")):
            items.append(("table", (pending_caption, b.split("\n"))))
            pending_caption = None
        else:
            items.append(("para", b))
    if pending_caption:
        sys.exit("table caption without table")

    # Batch-convert headings, paragraphs, figure captions and back matter.
    plain_idx = [i for i, (k, _) in enumerate(items) if k in ("para", "back", "h1", "h2", "h3")]
    fig_idx = [i for i, (k, _) in enumerate(items) if k == "fig"]
    front_md = [title, author, affil.strip(), corr] + ([abstract, keywords] if abstract else [])
    def esc(i):
        k, v = items[i]
        return re.sub(r"^(\d+)\.", r"\1\\.", v) if k.startswith("h") else v
    conv = md2tex(front_md + [esc(i) for i in plain_idx] + [items[i][1][0] for i in fig_idx])
    front_tex, conv = conv[:len(front_md)], conv[len(front_md):]
    plain_tex = dict(zip(plain_idx, conv[:len(plain_idx)]))
    fig_tex = dict(zip(fig_idx, conv[len(plain_idx):]))

    t_title, t_author, t_affil, t_corr = front_tex[:4]
    citation = (r"\textbf{Citation:} " + AUTHOR_SHORT + " " + t_title.rstrip(".") + ". " +
                (r"Supplementary Materials. " if key == "supp" else "") + YEAR + ".")

    tex = [r"\pdfoutput=1",
           r"\input{genes_layout}",
           r"\renewcommand{\runninghead}{" + AUTHOR_SHORT + r" \textbf{" + YEAR + "}}",
           r"\hypersetup{pdftitle={" + title + r"},pdfauthor={" + author + "}}",
           r"\begin{document}", r"\thispagestyle{firstpage}",
           r"\vspace*{-3pt}",
           r"\begin{adjustwidth}{-\extralength}{0pt}",
           r"\noindent{\itshape " + kind + r"}\par\vspace{6pt}",
           r"\noindent{\fontsize{18}{19}\selectfont\bfseries\raggedright\hyphenpenalty=10000\exhyphenpenalty=10000 " + t_title + r"\par}",
           r"\vspace{14pt}",
           r"\noindent{\fontsize{10}{12.5}\selectfont\bfseries " + t_author + r"\par}",
           r"\end{adjustwidth}",
           r"\vspace{18pt}",
           r"{\fontsize{8}{11}\selectfont\noindent " + t_affil + r"\par\vspace{3pt}",
           r"\noindent Correspondence: " + t_corr + r"\par}",
           r"\vspace{17pt}"]
    if abstract:
        t_abs, t_kw = front_tex[4], front_tex[5]
        tex += [r"{\fontsize{9}{12.9}\selectfont\noindent\sidenote{" + citation + "}" + t_abs + r"\par",
                r"\vspace{12pt}\noindent " + t_kw + r"\par}"]
        pending_side = LICENSE
    else:
        pending_side = citation   # the licence is stated once, in the main text

    for i, (k, payload) in enumerate(items):
        if k in ("h1", "h2", "h3"):
            cmd = {"h1": r"\gsection", "h2": r"\gsubsection", "h3": r"\gsubsubsection"}[k]
            head = plain_tex[i]
            opt = ""
            if pending_side and k == "h1":
                opt = "[{" + r"\sidenote[2pt]{" + pending_side + "}" + "}]"
                pending_side = None
            tex.append(cmd + opt + "{" + head + "}")
        elif k == "para":
            p = colour_refs(plain_tex[i])
            if pending_side and not p.startswith(r"\begin"):
                p = r"\noindent\sidenote[2pt]{" + pending_side + "}" + p
                pending_side = None
            tex.append(p + "\n")
        elif k == "fig":
            tex.append(figure_tex(fig_tex[i], payload[1]))
        elif k == "table":
            cap, lines = payload
            tex.append(table_tex(cap, lines, lambda c: [cell_breaks(colour_refs(x)) for x in md2tex(c)]))
        elif k == "back":
            tex.append(("BACK", colour_refs(plain_tex[i])))

    # Wrap consecutive back-matter paragraphs.
    final, back = [], []
    for t in tex:
        if isinstance(t, tuple):
            back.append(t[1])
            continue
        if back:
            final += [r"\begin{backmatter}"] + [b + "\n" for b in back] + [r"\end{backmatter}"]
            back = []
        final.append(t)
    if back:
        final += [r"\begin{backmatter}"] + [b + "\n" for b in back] + [r"\end{backmatter}"]

    ref_lines = [ln for ln in refs_md.strip().split("\n") if ln.strip()]
    final.append(references_tex(ref_lines, load_pmids()))
    final.append(r"\end{document}")

    BUILD.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    tex_path = BUILD / f"{out_name}.tex"
    tex_path.write_text(to_ascii("\n".join(final) + "\n"))
    shutil.copy2(HERE / "genes_layout.tex", BUILD / "genes_layout.tex")
    shutil.copytree(SRC / "figures", BUILD / "figures", dirs_exist_ok=True)
    # XeTeX (tectonic) has no \pdfoutput: compile a copy without that first line.
    local = BUILD / f"local_{out_name}.tex"
    local.write_text(tex_path.read_text().split("\n", 1)[1])
    r = subprocess.run(["tectonic", "-X", "compile", "--keep-logs", local.name],
                       cwd=BUILD, capture_output=True, text=True)
    log = r.stdout + r.stderr
    if r.returncode != 0:
        print(log[-4000:])
        sys.exit(f"tectonic failed for {key}")
    warn = [ln for ln in log.splitlines() if "warning" in ln.lower() or "Missing character" in ln]
    (BUILD / f"{out_name}.warnings.txt").write_text("\n".join(warn) + "\n")
    (BUILD / f"local_{out_name}.pdf").replace(OUT / f"{out_name}.pdf")
    print(f"{key}: out/{out_name}.pdf ({len(warn)} warning lines, see build/{out_name}.warnings.txt)")


if __name__ == "__main__":
    for key in (sys.argv[1:] or ["main", "supp"]):
        build(key)

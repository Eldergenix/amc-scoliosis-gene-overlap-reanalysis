"""LX full-text retrieval and conversion (identical to the v1 pilot conversion).
fetch_xml(pmcid, dest) downloads Europe PMC full-text XML (open-access papers only); jats_to_text(path) returns plain text with tables."""
import os, time, requests, xml.etree.ElementTree as ET
def fetch_xml(pmcid, dest, tries=3, timeout=120):
    if os.path.exists(dest) and os.path.getsize(dest) > 2000: return 'have'
    err = ''
    for _ in range(tries):
        try:
            x = requests.get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML', timeout=timeout)
            if x.status_code == 200 and len(x.content) > 2000:
                open(dest + '.part', 'wb').write(x.content); os.replace(dest + '.part', dest); return 'ok'
            if x.status_code == 404: return '404'
            err = f'HTTP {x.status_code}'
        except Exception as e: err = str(e)[:80]
        time.sleep(2)
    return 'fail ' + err
def cell_text(e): return ' '.join(''.join(e.itertext()).split())
def _table(e, out):
    lab = e.find('label'); cap = e.find('caption')
    out.append('\n[TABLE ' + (cell_text(lab) if lab is not None else '') + '] ' + (cell_text(cap) if cap is not None else ''))
    for tr in e.iter('tr'): out.append(' | '.join(cell_text(c) for c in tr if c.tag in ('td', 'th')))
    ft = e.find('table-wrap-foot')
    if ft is not None: out.append('[table footnote] ' + cell_text(ft))
    out.append('[END TABLE]')
def _body_text(root):
    out = []
    def walk(e):
        tag = e.tag.split('}')[-1]
        if tag in ('ref-list', 'back'): return
        if tag == 'title': out.append('\n## ' + cell_text(e)); return
        if tag == 'p': out.append(cell_text(e)); return
        if tag == 'table-wrap': _table(e, out); return
        if tag == 'fig':
            cap = e.find('caption')
            if cap is not None: out.append('[FIGURE] ' + cell_text(cap))
            return
        if tag == 'supplementary-material': out.append('[SUPPLEMENTARY FILE referenced] ' + cell_text(e)[:200]); return
        for c in e: walk(c)
    t = root.find('.//article-title'); out.append('# ' + (cell_text(t) if t is not None else ''))
    ab = root.find('.//abstract')
    if ab is not None: out.append('\n## Abstract'); walk(ab)
    body = root.find('.//body')
    if body is not None: walk(body)
    return '\n'.join(out)
def jats_to_text(fp):
    root = ET.parse(fp).getroot(); out = [_body_text(root)]
    fg = root.find('.//floats-group')
    if fg is not None:
        buf = []
        def walk(e):
            tag = e.tag.split('}')[-1]
            if tag == 'table-wrap': _table(e, buf); return
            if tag == 'fig':
                cap = e.find('caption')
                if cap is not None: buf.append('[FIGURE] ' + cell_text(cap))
                return
            for c in e: walk(c)
        walk(fg); out.append('\n## Tables and figures (floats)\n' + '\n'.join(buf))
    return '\n'.join(out)

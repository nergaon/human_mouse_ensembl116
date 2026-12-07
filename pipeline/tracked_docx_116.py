#!/usr/bin/env python3
"""
Run-level tracked changes in a .docx that may already hold tracked changes and comments (user, 2026-12-07).

Only the changed tokens are marked: replace(old, new) finds `old` (unique) in the visible text of one paragraph
(deleted text excluded, other authors' insertions included), diffs old and new by tokens (a number such as 2,435 is
one token) and wraps each changed token in w:del / w:ins. Existing w:ins / w:del / comments are kept: a deletion
inside another author's insertion is nested in it (allowed by OOXML), an insertion there splits that w:ins so that
insertions are never nested. Inserted runs copy the formatting of the neighbouring run, with Times New Roman and
an explicit size of 12 pt (sz 24).
"""
import copy
import difflib
import re
import shutil
import tempfile
import zipfile

from lxml import etree

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
XML = 'http://www.w3.org/XML/1998/namespace'
q = lambda t: f'{{{W}}}{t}'
TOKEN = re.compile(r'\d[\d,.]*\d|\d|[A-Za-z]+|\s+|.', re.S)
RPR_ORDER = ('rStyle rFonts b bCs i iCs caps smallCaps strike dstrike outline shadow emboss imprint noProof snapToGrid '
             'vanish webHidden color spacing w kern position sz szCs highlight u effect bdr shd fitText vertAlign rtl '
             'cs em lang eastAsianLayout specVanish oMath').split()
CONTENT = {q('t'): None, q('tab'): '\t', q('noBreakHyphen'): '-', q('br'): '\n'}


class Doc:
    def __init__(self, path, author, date='2026-12-07T00:00:00Z'):
        self.path, self.author, self.date = path, author, date
        self.z = zipfile.ZipFile(path)
        self.root = etree.fromstring(self.z.read('word/document.xml'))
        ids = [int(e.get(q('id'))) for e in self.root.iter(q('ins'), q('del')) if e.get(q('id'), '').isdigit()]
        self.next_id = max(ids + [0]) + 1000
        self.log = []

    # ---------------------------------------------------------------- text model
    def paragraphs(self):
        return list(self.root.iter(q('p')))

    @staticmethod
    def _visible_runs(p):
        out = []
        for r in p.iter(q('r')):
            a, ok = r.getparent(), True
            while a is not None and a is not p:
                if a.tag in (q('del'), q('moveFrom')):
                    ok = False
                a = a.getparent()
            if ok and _owner_p(r) is p:
                out.append(r)
        return out

    def _split_runs(self, p):
        """one content element (w:t, w:tab, ...) per run"""
        for r in self._visible_runs(p):
            kids = [c for c in r if c.tag != q('rPr')]
            if len(kids) <= 1:
                continue
            rpr = r.find(q('rPr'))
            parent, i = r.getparent(), r.getparent().index(r)
            parent.remove(r)
            for k, c in enumerate(kids):
                nr = etree.Element(q('r'), r.attrib)
                if rpr is not None:
                    nr.append(copy.deepcopy(rpr))
                nr.append(c)
                parent.insert(i + k, nr)

    def _pieces(self, p):
        self._split_runs(p)
        out = []
        for r in self._visible_runs(p):
            kids = [c for c in r if c.tag != q('rPr')]
            if not kids:
                continue
            c = kids[0]
            if c.tag == q('t'):
                txt = c.text or ''
            elif c.tag in CONTENT:
                txt = CONTENT[c.tag]
            else:
                txt = ''
            if txt:
                out.append((r, txt))
        return out

    def text(self, p):
        return ''.join(t for _, t in self._pieces(p))

    # ---------------------------------------------------------------- low-level edits
    def _id(self):
        self.next_id += 1
        return str(self.next_id)

    def _change(self, tag):
        return etree.Element(q(tag), {q('id'): self._id(), q('author'): self.author, q('date'): self.date})

    def _cut(self, p, offset):
        """make `offset` a run boundary in p"""
        pos = 0
        for r, txt in self._pieces(p):
            if pos < offset < pos + len(txt):
                t = r.find(q('t'))
                k = offset - pos
                r2 = copy.deepcopy(r)
                t.text, r2.find(q('t')).text = txt[:k], txt[k:]
                for e in (t, r2.find(q('t'))):
                    e.set(f'{{{XML}}}space', 'preserve')
                r.addnext(r2)
                return
            pos += len(txt)

    @staticmethod
    def _rpr(r):
        rpr = copy.deepcopy(r.find(q('rPr'))) if r is not None and r.find(q('rPr')) is not None else etree.Element(q('rPr'))
        for e in rpr.findall(q('rPrChange')):
            rpr.remove(e)
        f = rpr.find(q('rFonts'))
        if f is None:
            f = etree.Element(q('rFonts'))
            rpr.insert(1 if rpr.find(q('rStyle')) is not None else 0, f)
        for a in ('ascii', 'hAnsi', 'cs', 'eastAsia'):
            f.set(q(a), 'Times New Roman')
        for a in ('asciiTheme', 'hAnsiTheme', 'cstheme', 'eastAsiaTheme'):
            f.attrib.pop(q(a), None)
        for tag in ('sz', 'szCs'):
            e = rpr.find(q(tag))
            if e is None:
                e = etree.SubElement(rpr, q(tag))
            e.set(q('val'), '24')
        kids = sorted(rpr, key=lambda e: RPR_ORDER.index(etree.QName(e).localname)
                      if etree.QName(e).localname in RPR_ORDER else len(RPR_ORDER))
        for e in kids:
            rpr.append(e)
        return rpr

    def _delete_run(self, r):
        d = self._change('del')
        r.addprevious(d)
        d.append(r)
        for t in r.findall(q('t')):
            t.tag = q('delText')
            t.set(f'{{{XML}}}space', 'preserve')
        return d

    def _insert_after(self, anchor, text, fmt_run):
        """insert a tracked run after element `anchor` (a run or a w:del), never inside another w:ins"""
        ins = self._change('ins')
        r = etree.SubElement(ins, q('r'))
        r.append(self._rpr(fmt_run))
        t = etree.SubElement(r, q('t'))
        t.text = text
        t.set(f'{{{XML}}}space', 'preserve')
        parent = anchor.getparent()
        if parent.tag == q('ins'):
            tail = list(parent)[parent.index(anchor) + 1:]
            parent.addnext(ins)
            if tail:
                t_ins = etree.Element(q('ins'), dict(parent.attrib))
                t_ins.set(q('id'), self._id())
                for e in tail:
                    t_ins.append(e)
                ins.addnext(t_ins)
        else:
            anchor.addnext(ins)
        return ins

    def _insert_before(self, anchor, text, fmt_run):
        ins = self._change('ins')
        r = etree.SubElement(ins, q('r'))
        r.append(self._rpr(fmt_run))
        t = etree.SubElement(r, q('t'))
        t.text = text
        t.set(f'{{{XML}}}space', 'preserve')
        parent = anchor.getparent()
        if parent.tag == q('ins'):
            head = list(parent)[:parent.index(anchor)]
            parent.addprevious(ins)
            if head:
                h_ins = etree.Element(q('ins'), dict(parent.attrib))
                h_ins.set(q('id'), self._id())
                for e in head:
                    h_ins.append(e)
                ins.addprevious(h_ins)
        else:
            anchor.addprevious(ins)
        return ins

    def edit_span(self, p, start, end, new):
        """tracked replacement of visible characters [start, end) of paragraph p by `new`"""
        self._cut(p, end)
        self._cut(p, start)
        pos, inside, before, after = 0, [], None, None
        for r, txt in self._pieces(p):
            if pos >= start and pos + len(txt) <= end and end > start:
                inside.append(r)
            elif pos + len(txt) <= start:
                before = r
            elif after is None and pos >= end:
                after = r
            pos += len(txt)
        last = None
        for r in inside:
            last = self._delete_run(r)
        if new:
            fmt = inside[0] if inside else (before if before is not None else after)
            if last is not None:
                anchor = last
                self._insert_after(anchor if anchor.getparent().tag != q('ins') else anchor, new, fmt)
            elif before is not None:
                self._insert_after(_top_in(before, p), new, fmt)
            else:
                self._insert_before(_top_in(after, p), new, fmt)

    # ---------------------------------------------------------------- high-level edits
    def find(self, old, where=None):
        hits = []
        for p in (where if where is not None else self.paragraphs()):
            t = self.text(p)
            k = t.find(old)
            while k >= 0:
                hits.append((p, k))
                k = t.find(old, k + 1)
        return hits

    def replace(self, old, new, where=None, note='', span=False):
        """span=True: one change from the first to the last differing token (for long insertions)"""
        hits = self.find(old, where)
        if len(hits) != 1:
            raise ValueError(f'{len(hits)} occurrences of {old!r}')
        p, k = hits[0]
        self.replace_at(p, k, old, new, span)
        self.log.append((old, new, note))

    def replace_at(self, p, k, old, new, span=False):
        a, b = TOKEN.findall(old), TOKEN.findall(new)
        if span:
            i = 0
            while i < min(len(a), len(b)) and a[i] == b[i]:
                i += 1
            j = 0
            while j < min(len(a), len(b)) - i and a[-1 - j] == b[-1 - j]:
                j += 1
            ops = [('replace', i, len(a) - j, i, len(b) - j)]
        else:
            sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
            ops = [o for o in sm.get_opcodes() if o[0] != 'equal']
        offs = [0]
        for tok in a:
            offs.append(offs[-1] + len(tok))
        for tag, i1, i2, j1, j2 in reversed(ops):
            self.edit_span(p, k + offs[i1], k + offs[i2], ''.join(b[j1:j2]))

    def save(self, out):
        tmp = tempfile.mktemp(suffix='.docx')
        with zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED) as zo:
            for item in self.z.infolist():
                data = self.z.read(item.filename)
                if item.filename == 'word/document.xml':
                    data = etree.tostring(self.root, xml_declaration=True, encoding='UTF-8', standalone=True)
                zo.writestr(item, data)
        shutil.move(tmp, out)


def _owner_p(e):
    a = e.getparent()
    while a is not None and a.tag != q('p'):
        a = a.getparent()
    return a


def _top_in(r, p):
    """the run itself, or (if inside another author's w:ins) the run; insertion splits that w:ins"""
    return r


# ---------------------------------------------------------------- paragraph-level tracked changes
def _mark(doc, tag):
    return etree.Element(q(tag), {q('id'): doc._id(), q('author'): doc.author, q('date'): doc.date})


def _ppr_rpr(p):
    ppr = p.find(q('pPr'))
    if ppr is None:
        ppr = etree.Element(q('pPr'))
        p.insert(0, ppr)
    rpr = ppr.find(q('rPr'))
    if rpr is None:
        rpr = etree.Element(q('rPr'))
        after = [ppr.find(q(t)) for t in ('sectPr', 'pPrChange')]
        after = [a for a in after if a is not None]
        if after:
            after[0].addprevious(rpr)
        else:
            ppr.append(rpr)
    return rpr


def delete_paragraph(doc, p):
    """tracked deletion of the whole paragraph (text and paragraph mark)"""
    for r, _ in doc._pieces(p):
        doc._delete_run(r)
    _ppr_rpr(p).insert(0, _mark(doc, 'del'))


def new_paragraph(doc, template, text, bold=None):
    """a tracked inserted paragraph with the paragraph properties of `template` and the run format of its first run"""
    p = etree.Element(q('p'))
    ppr = copy.deepcopy(template.find(q('pPr'))) if template.find(q('pPr')) is not None else etree.Element(q('pPr'))
    for e in list(ppr):
        if e.tag in (q('pPrChange'), q('sectPr')):
            ppr.remove(e)
    if ppr.find(q('rPr')) is not None:
        ppr.remove(ppr.find(q('rPr')))
    if ppr.find(q('bidi')) is None:
        b = etree.Element(q('bidi'))
        b.set(q('val'), '0')
        keep = [ppr.find(q(t)) for t in ('pStyle', 'keepNext', 'keepLines', 'pageBreakBefore', 'framePr', 'widowControl',
                                         'numPr', 'suppressLineNumbers', 'pBdr', 'shd', 'tabs', 'suppressAutoHyphens',
                                         'kinsoku', 'wordWrap', 'overflowPunct', 'topLinePunct', 'autoSpaceDE',
                                         'autoSpaceDN')]
        keep = [k for k in keep if k is not None]
        if keep:
            keep[-1].addnext(b)
        else:
            ppr.insert(0, b)
    p.append(ppr)
    _ppr_rpr(p).insert(0, _mark(doc, 'ins'))
    runs = [r for r, _ in doc._pieces(template)]
    ins = _mark(doc, 'ins')
    r = etree.SubElement(ins, q('r'))
    rpr = Doc._rpr(runs[0] if runs else None)
    if bold is not None:
        for t in ('b', 'bCs'):
            e = rpr.find(q(t))
            if bold and e is None:
                e = etree.Element(q(t))
                rpr.insert(0, e)
            elif not bold and e is not None:
                rpr.remove(e)
        kids = sorted(rpr, key=lambda e: RPR_ORDER.index(etree.QName(e).localname)
                      if etree.QName(e).localname in RPR_ORDER else len(RPR_ORDER))
        for e in kids:
            rpr.append(e)
    r.append(rpr)
    t = etree.SubElement(r, q('t'))
    t.text = text
    t.set(f'{{{XML}}}space', 'preserve')
    p.append(ins)
    return p


def insert_paragraph_before(doc, ref, template, text, bold=None):
    p = new_paragraph(doc, template, text, bold)
    ref.addprevious(p)
    return p


def insert_paragraph_after(doc, ref, template, text, bold=None):
    p = new_paragraph(doc, template, text, bold)
    ref.addnext(p)
    return p

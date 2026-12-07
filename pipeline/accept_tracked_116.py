#!/usr/bin/env python3
"""
Accept all tracked changes in a word/document.xml string (no LibreOffice here): deleted and moved-from runs removed,
inserted and moved-to runs kept, formatting changes kept as current, deleted paragraph marks merged into the next
paragraph (body paragraphs; tables are handled by the caller).
"""
import re

CHANGE = r'(?:rPrChange|pPrChange|tblPrChange|tblGridChange|trPrChange|tcPrChange|sectPrChange|numberingChange)'


def accept(x):
    x = re.sub(rf'<w:{CHANGE}\b[^>]*/>', '', x)
    x = re.sub(rf'<w:({CHANGE})\b[^>]*>.*?</w:\1>', '', x, flags=re.S)
    x = re.sub(r'<w:(?:moveFrom|moveTo)Range(?:Start|End)\b[^>]*/>', '', x)
    x = re.sub(r'<w:(del|moveFrom)\b[^>]*/>', '', x.replace('<w:pPr>', '<w:pPr>'))  # empty markers (paragraph marks are handled below)
    x = re.sub(r'<w:(del|moveFrom)\b[^>]*>.*?</w:\1>', '', x, flags=re.S)
    x = re.sub(r'<w:(?:ins|moveTo)\b[^>]*/>', '', x)
    x = re.sub(r'<w:(?:ins|moveTo)\b[^>]*>', '', x)
    x = re.sub(r'</w:(?:ins|moveTo)>', '', x)
    return x


def accept_document(x):
    """Paragraph marks deleted in the tracked version: find them before the markers are stripped, then merge."""
    # mark paragraphs whose paragraph mark is deleted (a <w:del .../> or <w:moveFrom/> inside pPr/rPr)
    def tag(m):
        p = m.group(0)
        ppr = re.search(r'<w:pPr>.*?</w:pPr>', p, re.S)
        if ppr and re.search(r'<w:rPr>(?:(?!</w:rPr>).)*<w:(?:del|moveFrom) ', ppr.group(0), re.S):
            return p.replace('<w:p', '<w:p data-merge="1"', 1)
        return p
    x = re.sub(r'<w:p\b(?:(?!<w:p\b).)*?</w:p>', tag, x, flags=re.S)
    x = accept(x)
    # merge: content of a marked paragraph joins the following paragraph (which keeps its own properties)
    while True:
        m = re.search(r'<w:p data-merge="1"[^>]*>(?:<w:pPr>.*?</w:pPr>)?(.*?)</w:p>\s*(<w:p\b[^>]*>(?:<w:pPr>.*?</w:pPr>)?)', x, re.S)
        if not m:
            break
        x = x[:m.start()] + m.group(2) + m.group(1) + x[m.end():]
    return x

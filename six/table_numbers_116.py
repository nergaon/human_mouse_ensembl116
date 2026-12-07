"""Supplementary table numbers of the six-dataset version: the coverage table (internal S7) was removed, and the
others are numbered by first citation in the HN9 manuscript (OLD2NEW). Internal names are kept in the scripts; renum() converts text and file names
when they are written."""
import re

# HN9 (user, 2026-12-02): numbered by first citation in the manuscript. Internal -> published:
# S1-S5 unchanged; S8 (orthologous junctions) -> S6; S10 (human-mouse classification) -> S7; S11 (classification
# of each event) -> S8; S6 (sensitivity analyses) -> S9; S12 (enrichment) -> S10; S13 (sex, age, tissue) -> S11;
# S9 (single dataset pairs, cited only in the supplement) -> S12
# HN11 (user, 2026-12-07): numbered by first citation in the HN11 manuscript, in which the PI cites the dataset search
# (internal S3) before the samples (internal S2), and the supplement cites the single dataset pairs (internal S9,
# Supplementary Note 2) before the sex, age and tissue controls (internal S13, Supplementary Note 3)
OLD2NEW = {1: 1, 2: 3, 3: 2, 4: 4, 5: 5, 6: 9, 8: 6, 9: 11, 10: 7, 11: 8, 12: 10, 13: 12}
REMOVED = {7}


def new_number(n):
    n = int(n)
    if n in REMOVED:
        return None
    return OLD2NEW.get(n, n)


def name(table_name):
    """'Table_S8' -> 'Table_S7'; 'S8' -> 'S7'; None for the removed table."""
    m = re.fullmatch(r'(Table_)?S(\d+)', table_name)
    if not m:
        return table_name
    k = new_number(m.group(2))
    return None if k is None else f'{m.group(1) or ""}S{k}'


LIST = re.compile(r'(Tables? S\d+(?:(?:, | and |-|–)S\d+)*|Table_S\d+)')


def renum(text):
    if not isinstance(text, str):
        return text

    def fix(m):
        def one(k):
            v = new_number(k.group(1))
            if v is None:
                raise ValueError('reference to the removed Table S7: ' + text[max(0, m.start() - 80):m.end() + 20])
            return f'S{v}'
        return re.sub(r'S(\d+)', one, m.group(0))
    return LIST.sub(fix, text)

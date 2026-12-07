#!/usr/bin/env python3
"""Build a manuscript and figure set from the pooled merge_sample analysis."""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from docx import Document
from docx.shared import Pt


PROJECT = Path('/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116')
OUTPUT = PROJECT / 'merge_sample'
EVENTS = OUTPUT / 'events' / 'id50'
SOURCE_DOCX = PROJECT / 'revision_separation' / 'manuscript' / 'Human_Mouse_Splicing_revised_clean.docx'
SOURCE_FIGURES = PROJECT / 'revision_separation' / 'figures'
SOURCE_SUPPLEMENTARY = PROJECT / 'revision_separation' / 'supplementary'
MANUSCRIPT_DIR = OUTPUT / 'manuscript'
FIGURE_DIR = OUTPUT / 'figures'
SUPPLEMENTARY_DIR = OUTPUT / 'supplementary'
CELLS = ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']
CELL_LABELS = {'CD4T': 'CD4 T', 'CD8T': 'CD8 T', 'NveB': 'B', 'NK': 'NK', 'Mono': 'Mono'}
FIGURE_COLORS = {
    'divergent_high': '#238b45',
    'divergent_low': '#a1d99b',
    'conserved_high': '#2171b5',
    'conserved_low': '#9ecae1',
    'inconclusive': '#d9d9d9',
    'not_testable': '#f7f7f7',
}
plt.rcParams.update({
    'font.family': 'Liberation Sans',
    'font.size': 8,
    'pdf.fonttype': 42,
    'axes.spines.top': False,
    'axes.spines.right': False,
})


def load_results() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    effects = pd.read_csv(EVENTS / 'effects_merge' / 'event_effects.tsv', sep='\t')
    status = pd.read_csv(EVENTS / 'classification' / 'event_status_by_cell.tsv', sep='\t')
    summary = pd.read_csv(EVENTS / 'classification' / 'summary_by_cell.tsv', sep='\t').set_index('cell')
    matched = pd.read_csv(EVENTS / 'revision' / 'matched_merge.tsv', sep='\t')
    required = {'HM', 'matched_HM'}
    if not required.issubset(set(effects['comparison'])):
        raise ValueError(f'Merged event effects must contain {sorted(required)} comparisons')
    if set(status['cell']) != set(CELLS):
        raise ValueError('Merged event classification does not contain the expected five immune cell types')
    return effects, status, summary, matched


def save_figure(fig: plt.Figure, name: str) -> None:
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE_DIR / f'{name}.pdf', bbox_inches='tight')
    fig.savefig(FIGURE_DIR / f'{name}.tif', bbox_inches='tight', dpi=600,
                pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)


def figure1() -> None:
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    ax.axis('off')
    human_color, mouse_color = '#2c5f8e', '#b4541a'

    def box(x: float, y: float, w: float, h: float, text: str, color: str,
            fontsize: int = 9, face: str = 'white') -> None:
        ax.text(x + w / 2, y + h / 2, text, ha='center', va='center', fontsize=fontsize,
                color=color, bbox=dict(boxstyle='round,pad=0.45', fc=face, ec=color, lw=1.2))

    box(0.35, 4.55, 2.6, 0.62, 'Human datasets: H1 + H2 + H3', human_color, 10, '#dbe7f3')
    box(7.05, 4.55, 2.6, 0.62, 'Mouse datasets: M1 + M2', mouse_color, 10, '#fbe3d2')
    ax.annotate('', xy=(4.55, 3.85), xytext=(1.65, 4.45),
                arrowprops=dict(arrowstyle='->', color=human_color, lw=1.5))
    ax.annotate('', xy=(5.45, 3.85), xytext=(8.35, 4.45),
                arrowprops=dict(arrowstyle='->', color=mouse_color, lw=1.5))
    box(3.15, 3.05, 3.7, 0.8, 'Pooled LeafCutter comparison\nper immune cell type', '#333333', 11, '#f5f5f5')
    box(0.45, 1.45, 4.0, 0.85, 'Main contrast: all human samples vs all mouse samples\n4,570 orthologous events', '#333333', 9)
    box(5.55, 1.45, 4.0, 0.85, 'Nine mixed-species dataset splits\nestimate dataset-driven calls', '#333333', 9)
    ax.annotate('', xy=(2.45, 2.4), xytext=(4.1, 3.0),
                arrowprops=dict(arrowstyle='->', color='#666666', lw=1.2))
    ax.annotate('', xy=(7.55, 2.4), xytext=(5.9, 3.0),
                arrowprops=dict(arrowstyle='->', color='#666666', lw=1.2))
    ax.text(5, 0.58, 'Repeated for CD4 T cells, CD8 T cells, B cells, NK cells and monocytes',
            ha='center', va='center', fontsize=9, color='#333333')
    ax.text(5, 0.15, 'Event calls use adjusted P value ≤ 0.05; effect-size thresholds are |ΔPSI| ≥ 0.1 or 0.2',
            ha='center', va='center', fontsize=7.5, color='#555555')
    fig.suptitle('Pooled human–mouse splicing analysis', fontsize=13, y=0.98)
    save_figure(fig, 'Figure_1')


def figure2(status: pd.DataFrame) -> None:
    categories = [
        ('divergent_high', 'Differential, |ΔPSI| ≥ 0.2'),
        ('divergent_low', 'Differential, 0.1 ≤ |ΔPSI| < 0.2'),
        ('conserved_high', 'Equivalent, ±0.05'),
        ('conserved_low', 'Equivalent, 0.05–0.1'),
        ('inconclusive', 'Inconclusive'),
        ('not_testable', 'Not testable'),
    ]
    rows = []
    for cell in CELLS:
        data = status[status['cell'] == cell]
        high_div = data['status_high'].eq('divergent')
        low_div = data['status_high_low'].eq('divergent') & ~high_div
        high_eq = data['status_high'].eq('conserved')
        low_eq = data['status_high_low'].eq('conserved') & ~high_eq
        rows.append([
            int(high_div.sum()), int(low_div.sum()), int(high_eq.sum()), int(low_eq.sum()),
            int(data['status_high_low'].eq('inconclusive').sum()),
            int(data['status_high_low'].eq('not testable').sum()),
        ])
    counts = np.asarray(rows)
    total = counts.sum(axis=1)
    pct = counts / total[:, None] * 100

    fig, ax = plt.subplots(figsize=(8.0, 4.5))
    bottom = np.zeros(len(CELLS))
    for i, (key, label) in enumerate(categories):
        ax.bar([CELL_LABELS[c] for c in CELLS], pct[:, i], bottom=bottom,
               color=FIGURE_COLORS[key], edgecolor='white', linewidth=0.6, label=label)
        for j, (base, val, n) in enumerate(zip(bottom, pct[:, i], counts[:, i])):
            if val >= 6:
                ax.text(j, base + val / 2, f'{n:,}', ha='center', va='center', fontsize=6, color='#222222')
        bottom += pct[:, i]
    ax.set_ylim(0, 100)
    ax.set_ylabel('All 4,570 orthologous events (%)')
    ax.set_title('Pooled human–mouse event classification by immune cell type')
    ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3, fontsize=7)
    fig.text(0.02, 0.01, 'Counts are printed in segments; categories are mutually exclusive at the broader threshold.',
             fontsize=7, color='#555555')
    save_figure(fig, 'Figure_2')


def _ds_rate(frame: pd.DataFrame, threshold: float) -> pd.DataFrame:
    frame = frame[frame['testable'].astype(bool)].copy()
    ds = frame['lc_success'].astype(bool) & (frame['p.adjust'] <= 0.05) & (
        frame['max_abs_dpsi'] >= threshold)
    frame['called'] = ds
    return frame.groupby(['comparison', 'cell'], as_index=False).agg(
        testable=('testable', 'size'), called=('called', 'sum'))


def figure3(effects: pd.DataFrame) -> None:
    comps = ['HM'] + sorted(c for c in effects['comparison'].unique() if c.startswith('null_'))
    colors = {'HM': '#d95f02'}
    null_colors = '#bdbdbd'
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.2), sharey=True)
    for ax, threshold in zip(axes, (0.2, 0.1)):
        rates = _ds_rate(effects[effects['comparison'].isin(comps)], threshold)
        for i, cell in enumerate(CELLS):
            part = rates[rates['cell'] == cell]
            nulls = part[part['comparison'].str.startswith('null_')]
            values = 100 * nulls['called'].to_numpy() / nulls['testable'].to_numpy()
            jitter = np.linspace(-0.15, 0.15, len(values))
            ax.scatter(i + jitter, values, s=17, color=null_colors, edgecolor='white', linewidth=0.4,
                       zorder=2, label='Mixed-species null splits' if i == 0 else None)
            main = part[part['comparison'] == 'HM']
            main_rate = 100 * main['called'].iloc[0] / main['testable'].iloc[0]
            ax.scatter(i, main_rate, marker='D', s=39, color=colors['HM'], edgecolor='white', linewidth=0.5,
                       zorder=3, label='Pooled human–mouse' if i == 0 else None)
        ax.set_xticks(range(len(CELLS)), [CELL_LABELS[c] for c in CELLS], rotation=20, ha='right')
        ax.set_title(f'|ΔPSI| ≥ {threshold:.1f}')
        ax.set_ylim(0, 60)
        ax.grid(axis='y', color='#eeeeee', linewidth=0.6)
        ax.set_axisbelow(True)
        ax.set_ylabel('Significant events among testable events (%)')
    axes[0].legend(frameon=False, fontsize=7)
    fig.suptitle('Pooled species contrast compared with nine mixed-species dataset splits')
    fig.text(0.5, 0.01, 'Each point is a LeafCutter comparison; significant calls require adjusted P ≤ 0.05.',
             ha='center', fontsize=7, color='#555555')
    save_figure(fig, 'Figure_3')


def figure6(matched: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2), sharey=True)
    metrics = [
        ('DS_high_pct', 'Differential, |ΔPSI| ≥ 0.2'),
        ('DS_high_low_pct', 'Differential, |ΔPSI| ≥ 0.1'),
    ]
    colors = {'all': '#2c5f8e', 'matched': '#e8762c'}
    x = np.arange(len(CELLS))
    width = 0.34
    for ax, (metric, title) in zip(axes, metrics):
        for k, group in enumerate(('all', 'matched')):
            data = matched[matched['set'] == group].set_index('cell').reindex(CELLS)
            vals = data[metric].to_numpy(float)
            ax.bar(x + (k - 0.5) * width, vals, width, color=colors[group], label=group.capitalize(),
                   edgecolor='white', linewidth=0.5)
        ax.set_xticks(x, [CELL_LABELS[c] for c in CELLS], rotation=20, ha='right')
        ax.set_title(title)
        ax.set_ylim(0, max(65, float(matched[metric].max()) + 8))
        ax.grid(axis='y', color='#eeeeee', linewidth=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel('Testable events called differential (%)')
    axes[0].legend(frameon=False, fontsize=7)
    fig.suptitle('Sensitivity to matching the human and mouse sample sets')
    fig.text(0.5, 0.01, 'Matched results use the matched human and mouse samples defined in the merge analysis.',
             ha='center', fontsize=7, color='#555555')
    save_figure(fig, 'Figure_6')


def update_table(document: Document, summary: pd.DataFrame) -> None:
    if len(document.tables) != 1 or len(document.tables[0].columns) != 7:
        raise ValueError('Expected the source manuscript to contain one seven-column Table 1')
    table = document.tables[0]
    records: list[list[str]] = [
        ['Event classification', 'CD4 T', 'CD8 T', 'B', 'NK', 'Mono', 'Null-split FDR range']
    ]

    def percent(count: int, denom: int) -> str:
        return f'{count:,} ({100 * count / denom:.1f}%)'

    high_fdr: list[float] = []
    low_fdr: list[float] = []
    for cell in CELLS:
        row = summary.loc[cell]
        testable = int(row['high_low_divergent'] + row['high_low_conserved'] + row['high_low_inconclusive'])
        if testable == 0:
            raise ValueError(f'No testable events found for {cell}')
        high_fdr.append(100 * row['high_divergent_expected'] / row['high_divergent'])
        low_fdr.append(100 * row['high_low_divergent_expected'] / row['high_low_divergent'])
    records.extend([
        ['Testable events', *[f"{int(summary.loc[c, 'high_low_divergent'] + summary.loc[c, 'high_low_conserved'] + summary.loc[c, 'high_low_inconclusive']):,}" for c in CELLS], ''],
        ['Differential, |ΔPSI| ≥ 0.2; adjusted P ≤ 0.05',
         *[percent(int(summary.loc[c, 'high_divergent']), int(summary.loc[c, 'high_divergent'] + summary.loc[c, 'high_conserved'] + summary.loc[c, 'high_inconclusive'])) for c in CELLS],
         f'{min(high_fdr):.1f}–{max(high_fdr):.1f}%'],
        ['Differential, |ΔPSI| ≥ 0.1; adjusted P ≤ 0.05',
         *[percent(int(summary.loc[c, 'high_low_divergent']), int(summary.loc[c, 'high_low_divergent'] + summary.loc[c, 'high_low_conserved'] + summary.loc[c, 'high_low_inconclusive'])) for c in CELLS],
         f'{min(low_fdr):.1f}–{max(low_fdr):.1f}%'],
        ['Equivalent, 90% CI within ±0.05',
         *[percent(int(summary.loc[c, 'high_conserved']), int(summary.loc[c, 'high_divergent'] + summary.loc[c, 'high_conserved'] + summary.loc[c, 'high_inconclusive'])) for c in CELLS],
         ''],
        ['Equivalent, 90% CI within ±0.1',
         *[percent(int(summary.loc[c, 'high_low_conserved']), int(summary.loc[c, 'high_low_divergent'] + summary.loc[c, 'high_low_conserved'] + summary.loc[c, 'high_low_inconclusive'])) for c in CELLS],
         ''],
        ['Inconclusive at ±0.1 / |ΔPSI| ≥ 0.1',
         *[percent(int(summary.loc[c, 'high_low_inconclusive']), int(summary.loc[c, 'high_low_divergent'] + summary.loc[c, 'high_low_conserved'] + summary.loc[c, 'high_low_inconclusive'])) for c in CELLS],
         ''],
    ])
    for row in list(table.rows):
        table._tbl.remove(row._tr)
    for row_index, values in enumerate(records):
        cells = table.add_row().cells
        for cell, value in zip(cells, values):
            cell.text = value
            for paragraph in cell.paragraphs:
                paragraph.paragraph_format.space_after = Pt(0)
                for run in paragraph.runs:
                    run.font.size = Pt(7.5)
                    if row_index == 0:
                        run.bold = True
        if row_index == 0:
            for cell in cells:
                for paragraph in cell.paragraphs:
                    paragraph.alignment = 1


def _replace_paragraph(document: Document, needle: str, replacement: str) -> None:
    matches = [p for p in document.paragraphs if needle in p.text]
    if len(matches) != 1:
        raise ValueError(f'Expected one article paragraph containing {needle!r}; found {len(matches)}')
    paragraph = matches[0]
    paragraph.clear()
    paragraph.add_run(replacement)


def _replace_inline(document: Document, old: str, new: str) -> None:
    matches = [p for p in document.paragraphs if old in p.text]
    if not matches:
        raise ValueError(f'Expected at least one article paragraph containing {old!r}')
    for paragraph in matches:
        text = paragraph.text.replace(old, new)
        paragraph.clear()
        paragraph.add_run(text)


def _clear_paragraph(document: Document, needle: str) -> None:
    matches = [p for p in document.paragraphs if needle in p.text]
    if len(matches) != 1:
        raise ValueError(f'Expected one article paragraph containing {needle!r}; found {len(matches)}')
    matches[0].clear()


def update_manuscript(summary: pd.DataFrame) -> Path:
    if not SOURCE_DOCX.is_file():
        raise FileNotFoundError(f'Missing source manuscript: {SOURCE_DOCX}')
    MANUSCRIPT_DIR.mkdir(parents=True, exist_ok=True)
    document = Document(SOURCE_DOCX)
    replacements = [
        ('We mapped exons and alternative splicing events between human and mouse, and compared the use ratio',
         'We integrated Ensembl 116 exon-boundary orthology with LeafCutter quantification and compared all samples from three human and two mouse RNA-sequencing datasets across five immune-cell types, analyzing 4,570 orthologous alternative splicing events per cell type.'),
        ('To separate species differences from dataset differences, an event was classified',
         'Across the five immune-cell types, 3,002–3,536 of 4,570 events were testable. Among testable events, 47.1–54.2% met the pooled differential-splicing criterion at |ΔPSI| ≥ 0.1, and 22.7–31.9% met the larger-effect threshold of |ΔPSI| ≥ 0.2. Nine mixed-species dataset splits estimated that 22.9–42.8% of the larger-effect calls could arise from dataset composition alone. Equivalent usage within ±0.1 was supported for 12.8–26.6% of testable events.'),
        ('Our results show that, among sufficiently expressed orthologous alternative splicing events,',
         'Our results show that pooled human–mouse comparisons identify many orthologous splicing events with species-associated differences, while mixed-species dataset splits reveal substantial dataset-driven signal. These controls are essential for interpreting pooled comparisons and for evaluating the limits of mouse models.'),
        ('Based on the differential splicing analysis, in each comparison',
         'For each immune cell type, all human samples from datasets H1–H3 were compared with all mouse samples from datasets M1–M2 in a pooled LeafCutter analysis. We also tested nine mixed-species splits of the five datasets to estimate the number of differential-splicing calls attributable to dataset composition. An event was called differential when LeafCutter adjusted P ≤ 0.05 and the maximum absolute junction ΔPSI was at least 0.1; a larger-effect call required |ΔPSI| ≥ 0.2. Equivalence required every junction 90% confidence interval for ΔPSI to lie within ±0.1 (or ±0.05 for the narrower margin). The mean number of calls across the nine mixed-species splits was used as a null estimate, not as an event-level exclusion criterion.'),
        ('As there is a single fibroblast dataset in each species,',
         'The pooled merge_sample analysis described here covers the five immune cell types; fibroblast comparisons are not included in its results.'),
        ('Using the JSR expression table, differential splicing analysis was performed according to the workflow of LeafCutter',
         'Using the junction-count table, LeafCutter was run separately for each cell type in one pooled human–mouse contrast (H1–H3 versus M1–M2) and in nine mixed-species dataset splits. The adjusted P value and effect-size thresholds were applied as described in Section 2.5.'),
        ('Functional enrichment analyses were performed using gseapy enrich module',
         'The matched-sample sensitivity analysis used the matched sample sets from the merge_sample design. LeafCutter, event-level effect-size estimation and differential/equivalence thresholds were identical to the full pooled analysis.'),
        ('Functional Enrichment Analysis',
         '2.6 Matched-sample sensitivity analysis'),
        ('The alternative splicing events were tested in each immune cell type',
         'For each immune cell type, the primary test compared all available human samples with all available mouse samples in a single pooled contrast. Nine alternative assignments of the five datasets that mixed human and mouse datasets between groups served as null splits for estimating dataset-related calls.'),
        ('In the Human-Human comparisons of all immune cell types,',
         'Across cell types, 3,002–3,536 events were testable in the pooled human–mouse contrast. Differential-splicing calls at |ΔPSI| ≥ 0.1 ranged from 47.1% to 54.2% of testable events; at |ΔPSI| ≥ 0.2, they ranged from 22.7% to 31.9%. The nine mixed-species splits yielded an estimated null false-discovery fraction of 29.9–51.0% at the lower effect threshold and 22.9–42.8% at the larger threshold (Table 1; Figures 2 and 3).'),
        ('The relatively high fraction of within species differential splicing',
         'Equivalence within ±0.1 was supported for 12.8–26.6% of testable events, while 23.5–33.0% were inconclusive under the broader differential/equivalence criteria. Thus, the pooled analysis identifies a substantial set of species-associated differences, but the null splits show that dataset composition explains a material fraction of calls and should be considered when interpreting them.'),
        ('For about a fifth of the testable alternative splicing events',
         '3.2 Pooled human–mouse comparisons identify widespread differences while mixed-species splits quantify dataset-driven signal'),
        ('An equivalent use ratio is found mostly in events dominated by one isoform',
         '3.4 Equivalent usage occurs for a subset of pooled events'),
        ('Of the 626 events that are differentially spliced with high confidence',
         'Using the larger-effect threshold (|ΔPSI| ≥ 0.2), 1,767 events were differentially spliced in at least one immune cell type. Of these, 1,107 were differential in more than one cell type and 285 in all five (Figure 2; Table S10). The number shared across cell types indicates that pooled species-associated differences are not restricted to a single immune population.'),
        ('There are 308 alternative splicing events that display an equivalent use ratio',
         'Using the narrower equivalence margin (±0.05), 472 events were equivalent in at least one immune cell type; with the ±0.1 margin, 1,329 events were equivalent in at least one cell type. Ninety events met the narrower equivalence criterion in all five cell types.'),
        ('The list of genes containing equivalent events and no differentially spliced events',
         'Across event-by-cell classifications, the median minor-isoform usage was 2.5% among equivalent events and 17.3% among differential events, consistent with many equivalent calls involving events dominated by one isoform.'),
        ('Comparison of human-mouse splicing differences in immune cells and fibroblasts',
         '3.5 Sensitivity of the pooled results to matched sample sets'),
        ('Human-mouse differential splicing events can be due to a difference in splicing code',
         'The matched-sample sensitivity analysis gave similar large-effect differential-splicing fractions to the full pooled analysis. Across cell types, |ΔPSI| ≥ 0.2 calls were 24.8–31.9% of testable events in the matched set, compared with 22.7–31.9% in the full set; the corresponding |ΔPSI| ≥ 0.1 fractions were 47.8–54.2% and 47.1–54.2%, respectively (Figure 6; Table S5).'),
        ('To test whether differences in sex, age or tissue of origin between the human and mouse samples could explain the human-mouse differences, we compared, separately in human and in mouse',
         'The nine mixed-species splits produced appreciable differential-splicing rates even when species labels were mixed: the estimated null fraction was 22.9–42.8% for |ΔPSI| ≥ 0.2 calls and 29.9–51.0% for |ΔPSI| ≥ 0.1 calls across cell types. This comparison quantifies the extent to which differences among the source datasets can mimic a species-associated signal (Figure 3).'),
        ('Sex, age and tissue of origin cause much smaller splicing differences than species',
         '3.6 Mixed-species null splits reveal dataset-related signal'),
        ('Here, we performed a systematic, exon-level comparison of alternative splicing',
         'Here, we compared all samples from three human and two mouse datasets in pooled LeafCutter analyses of five immune cell types. Across the 4,570 orthologous events, 3,002–3,536 were testable in each cell type; 22.7–31.9% met the larger-effect differential-splicing threshold, and the nine mixed-species null splits estimated substantial dataset-related signal.'),
        ('The splicing differences between human and mouse datasets were larger,',
         'The pooled contrast makes efficient use of all available samples, but a significant difference is not by itself evidence that the effect is independent of dataset composition. The mixed-species null splits yielded estimated false-discovery fractions of 22.9–42.8% for larger-effect calls, emphasizing the need to interpret those calls alongside the null distribution.'),
        ('Fifty-four alternative splicing events were differentially spliced between human and mouse',
         'The larger-effect differential-splicing events were shared across immune cell types: 1,107 of the 1,767 events found in at least one cell type were found in more than one, and 285 were found in all five. By contrast, 90 events were equivalent within ±0.05 in all five cell types.'),
        ('As stated above, most within-species comparisons displayed a similar',
         'Equivalent usage was less frequent than differential usage under the pooled criteria: 12.8–26.6% of testable events were equivalent within ±0.1, compared with 47.1–54.2% called differential at the same minimum effect size. The equivalent set had lower median minor-isoform usage than the differential set.'),
        ('To test if the human-mouse conservation level of splicing ratio is similar',
         'The matched-sample analysis yielded similar differential-splicing fractions to the full pooled comparison, supporting the stability of the overall result to the matched sample selection (Figure 6).'),
        ('Out of the events equivalent in each immune cell type,',
         'The matched sensitivity analysis does not eliminate the dataset-related signal: estimates from the mixed-species splits remain an important uncertainty when attributing an event to species rather than dataset composition.'),
        ('Several alternative splicing events whose ratio is up-regulated in cancer',
         'The gene-level panels provide examples from the pooled event set: USP16 (Figure 4) shows a large human–mouse use-ratio difference in the testable cell types, whereas SRSF7 (Figure 5) illustrates an event with equivalent usage in multiple cell types.'),
        ('Though we have not explicitly studied differential splicing between immune cells,',
         'These examples are shown as junction-level read and PSI summaries across the contributing samples; the pooled statistical calls and their null-split context are reported in Figures 2 and 3.'),
        ('Whereas most human exons have mouse orthologs, and most human genes',
         'Of 4,570 orthologous alternative splicing events, 3,002–3,536 were testable per cell type (65.7–77.4%). This coverage requirement limits inference to events with sufficient junction reads, so conclusions apply to the adequately expressed subset.'),
        ('The ability to identify testable orthologous alternative splicing events',
         'Pooling increases the number of samples available to estimate each species-level use ratio, but heterogeneity among datasets remains visible in the mixed-species null splits. The latter therefore complement, rather than replace, the pooled comparison.'),
        ('To partially account for some of those sources of variability',
         'To account for dataset variability, we compared the pooled human–mouse results with nine mixed-species splits and with a matched-sample analysis. These controls provide an empirical estimate of dataset-driven calls and show why species-associated differential splicing should not be inferred from significance alone.'),
        ('Several technical and biological factors may have influenced both the number and identity',
         'Several limitations affect interpretation of the pooled results. Junction coverage determines which events are testable, and pooling can conceal variation among datasets or donors. The mixed-species splits measure part of this heterogeneity but cannot remove all technical or biological confounding. Accordingly, the conclusions apply to sufficiently expressed orthologous events and should be interpreted alongside the null-split estimates.'),
        ('Table 1: Classification of the orthologous alternative splicing events.',
         'Table 1: Pooled human–mouse event classification by immune-cell type. Values are n (% of testable events) for each class in the pooled LeafCutter contrast. Differential calls require adjusted P ≤ 0.05 and the stated |ΔPSI| threshold; equivalent calls require every junction 90% confidence interval to lie within the stated margin. The null-split FDR range is the mean number of calls in nine mixed-species dataset splits divided by pooled calls, summarized across cell types. Fibroblasts are not included in the merge_sample pooled analysis.'),
        ('Figure 1 - Outline of the human-mouse splicing ratio comparative analysis.',
         'Figure 1 - Overview of the pooled human–mouse splicing analysis. All samples from three human datasets (H1–H3) and two mouse datasets (M1–M2) are compared per immune cell type. Nine mixed-species dataset splits estimate dataset-driven calls. The analysis is repeated for CD4 T cells, CD8 T cells, B cells, NK cells and monocytes.'),
        ('Figure 2 - Classification of human-mouse orthologous alternative splicing events',
         'Figure 2 - Pooled human–mouse classification of 4,570 orthologous alternative splicing events by immune cell type. Stacked bars show event counts (labels) and percentages of all events, partitioned into larger-effect differential (|ΔPSI| ≥ 0.2), smaller-effect differential (0.1 ≤ |ΔPSI| < 0.2), equivalent (90% confidence interval within ±0.05 or ±0.1), inconclusive and not testable categories.'),
        ('Figure 3 - Human-mouse splicing differences are larger than within-species differences',
         'Figure 3 - Pooled human–mouse differential-splicing calls compared with nine mixed-species dataset splits. Each gray point is a null split and each orange diamond is the pooled human–mouse contrast; panels show the percentage of testable events called differential at |ΔPSI| ≥ 0.2 (left) or ≥0.1 (right). Calls require adjusted P ≤ 0.05.'),
        ("Figure 4 - The orthologous alternative 3' splice site event in USP16",
         "Figure 4 - The orthologous alternative 3' splice site event in USP16. In the pooled analysis it is differentially spliced at |ΔPSI| ≥ 0.2 in CD4 T cells, CD8 T cells, B cells and monocytes, and is not testable in NK cells. A. Orthologous event structure in human and mouse. B. Junction-spanning read counts per sample (top) and corresponding PSI (bottom), retaining the source-dataset labels to show sample-level variation."),
        ('Comparison of human-mouse splicing differences in the immune system and in fibroblasts.',
         'Figure 6 - Sensitivity of the pooled human–mouse comparison to matched sample sets. Bars show the percentage of testable events called differential in all available samples and in the matched sample set at |ΔPSI| ≥ 0.2 (left) or ≥0.1 (right); calls require adjusted P ≤ 0.05.'),
    ]
    for needle, replacement in replacements:
        _replace_paragraph(document, needle, replacement)
    for old, new in (
        ('(Table S7)', ''),
        ('(Figure 2; Table S10)', '(Figure 2)'),
        ('(Figure 6; Table S5)', '(Figure 6)'),
    ):
        _replace_inline(document, old, new)
    _clear_paragraph(
        document,
        'To test whether differences in sex, age or tissue of origin between the human and mouse samples could explain the human-mouse differences, we analyzed',
    )

    update_table(document, summary)
    output = MANUSCRIPT_DIR / 'Human_Mouse_Splicing_merge_sample.docx'
    document.save(output)
    return output


def copy_unchanged_figures() -> None:
    for name in ('Figure_4', 'Figure_5') + tuple(f'Figure_S{i}' for i in range(4, 11)):
        for ext in ('pdf', 'tif'):
            source = SOURCE_FIGURES / f'{name}.{ext}'
            target = FIGURE_DIR / f'{name}.{ext}'
            if not source.is_file():
                raise FileNotFoundError(f'Missing unchanged gene/example figure: {source}')
            shutil.copy2(source, target)
    for number in range(1, 4):
        for ext in ('pdf', 'tif'):
            shutil.copy2(FIGURE_DIR / f'Figure_{number}.{ext}',
                         FIGURE_DIR / f'Figure_S{number}.{ext}')
    SUPPLEMENTARY_DIR.mkdir(parents=True, exist_ok=True)
    for name in ('Table_S1.xlsx', 'Table_S2.xlsx'):
        source = SOURCE_SUPPLEMENTARY / name
        if not source.is_file():
            raise FileNotFoundError(f'Missing orthology or sample-metadata supplement: {source}')
        shutil.copy2(source, SUPPLEMENTARY_DIR / name)


def main() -> None:
    effects, status, summary, matched = load_results()
    MANUSCRIPT_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    figure1()
    figure2(status)
    figure3(effects)
    figure6(matched)
    manuscript = update_manuscript(summary)
    copy_unchanged_figures()
    print(f'Manuscript: {manuscript}')
    print(f'Figures: {FIGURE_DIR}')


if __name__ == '__main__':
    main()

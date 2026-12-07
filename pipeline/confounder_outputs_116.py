#!/usr/bin/env python3
"""
Figure S6 (Figure S7 before 2026-12-02) and Table S13: sex, age and tissue control comparisons vs the human-mouse and within-species
comparisons of the same cell type, on the same events (confounders_116.py summary).
Outputs: revision_6ds/HN7/figures/work/Figure_S6.pdf/.tif, revision_6ds/HN7/supplementary/Table_S13.xlsx
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from build_supp_tables_116 import times_new_roman

B = '/gpfs0/tals/projects/Analysis/human_mouse_exons/ensembl116/'
import os
ED = os.environ.get('ED', B + 'events/id50_6ds_anova/')
FIG = os.environ.get('FIG', B + 'revision_6ds/HN7/figures/work/')
SUP = os.environ.get('SUP', B + 'revision_6ds/HN7/supplementary/')
matplotlib.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 7, 'pdf.fonttype': 42,
                            'axes.spines.top': False, 'axes.spines.right': False})
CELL_LABEL = {'CD4T': 'T4', 'CD8T': 'T8', 'NveB': 'B', 'NK': 'NK', 'Mono': 'Mo'}
CONTROLS = [  # (comparison, label, dataset)
    ('human_sex', 'Human sex', 'GSE107011'), ('human_age', 'Human age', 'GSE143213'),
    ('human_tissue', 'Human tissue', 'GSE133383'), ('mouse_sex', 'Mouse sex', 'ENCODE'),
    ('mouse_age', 'Mouse age', 'GSE184496'), ('mouse_tissue', 'Mouse tissue', 'GSE233347'),
    ('mouse_tissue_m1', 'Mouse tissue', 'GSE116177'), ('mouse_tissue_mono', 'Mouse tissue', 'PRJNA797236')]
GROUPS = {'human_sex': 'male vs female', 'human_age': 'young vs old', 'human_tissue': 'blood vs spleen',
          'mouse_sex': 'male vs female', 'mouse_age': 'young vs old', 'mouse_tissue': 'spleen vs liver',
          'mouse_tissue_m1': 'bone marrow vs blood', 'mouse_tissue_mono': 'blood vs spleen'}
COLORS = {'control': '#7b3294', 'HH': '#2a78d6', 'MM': '#1baf7a', 'cross': '#eb6834'}
LABELS = {'control': 'Control (sex / age / tissue): two sample groups, same species and same dataset', 'HH': 'Human-Human dataset pairs',
          'MM': 'Mouse-Mouse dataset pairs', 'cross': 'Human-Mouse dataset pairs'}


def main():
    s = pd.read_csv(ED + 'revision/confounders_summary.tsv', sep='\t')
    ctrl = pd.read_csv(ED + 'effects_confounders/event_effects.tsv', sep='\t')
    spec = pd.read_csv(B + 'metadata/confounder_comparisons.tsv', sep='\t')

    # ---------- Table S13
    tests = s[s['kind'] == 'test'].set_index(['control', 'cell'])['wilcoxon_p_cross_gt_control']
    rows = []
    for comp, label, ds in CONTROLS:
        for cell, g in s[(s['control'] == comp) & (s['kind'] != 'test')].groupby('cell'):
            c = ctrl[(ctrl['comparison'] == comp) & (ctrl['cell'] == cell)]
            grp = spec[(spec['comparison'] == comp) & (spec['cell'] == cell)].groupby('group')['sample'] \
                .apply(lambda x: ', '.join(v.rsplit('_', 1)[0] for v in x))
            row = dict(comparison=f'{label} ({GROUPS[comp]})', dataset=ds, cell_type=cell,
                       group_samples='; '.join(f'{k}: {v}' for k, v in grp.items()),
                       testable_events=int((c['status_m0.05'] != 'not_testable').sum()),
                       DS_events=int((c['status_m0.05'] == 'DS').sum()),
                       common_events=int(g['common_events'].iloc[0]))
            for k in ('control', 'cross', 'HH', 'MM'):
                r = g[g['kind'] == k]
                if len(r):
                    row[f'pct_DS_{k}'] = round(r['pct_DS_mean'].iloc[0], 2)
                    row[f'mean_abs_dpsi_{k}'] = round(r['mean_mean_max_abs_dpsi'].iloc[0], 3)
                    row[f'pearson_{k}'] = round(r['pearson_mean'].iloc[0], 3)
                    row[f'median_abs_dpsi_{k}'] = round(r['median_max_abs_dpsi'].iloc[0], 3)   # median over pairs of the median
                    row[f'pearson_median_{k}'] = round(r['pearson_median'].iloc[0], 3)
            row['wilcoxon_p_human_mouse_gt_control'] = tests.get((comp, cell))
            rows.append(row)
    t = pd.DataFrame(rows)
    import table_numbers_116 as tn
    T = tn.name('Table_S13')   # published number
    with pd.ExcelWriter(SUP + f'{T}.xlsx', engine='openpyxl') as xw:
        t.to_excel(xw, sheet_name='controls', index=False, startrow=2)
        ws = xw.sheets['controls']
        ws['A1'] = tn.renum('Supplementary Table S13: Sex, age and tissue control comparisons')
        ws['A2'] = ('Each control varies one factor within a species (same cell type, laboratory and protocol). '
                    'Comparisons with human-mouse (cross), human-human (HH) and mouse-mouse (MM) dataset pairs use '
                    'the events comparable in the control and in every human-mouse pair of the cell type (common '
                    'events); mean_abs_dpsi = mean event max|dPSI| (values for HH, MM and cross: means over the dataset '
                    'pairs); median_abs_dpsi = median event max|dPSI| and pearson_median (HH, MM and cross: medians over '
                    'the dataset pairs). DS: p.adjust <= 0.05 and '
                    'max|dPSI| >= 0.1. Wilcoxon: paired test that the mean human-mouse max|dPSI| is larger than in '
                    'the control.')
        ws.freeze_panes = 'A4'
    times_new_roman(SUP + f'{T}.xlsx')
    print('wrote', T)

    # ---------- Figure S7 (PI, 2026-11-30: one group of bars per cell type, then the sex / age / tissue controls of that
    # cell type; medians, not means)
    # dataset pairs: all events comparable in each pair; value per cell type = median over the pairs of the kind
    ev = pd.read_csv(ED + 'effects/event_effects.tsv', sep='\t')
    ev = ev[(ev['status_m0.1'] != 'not_testable') & ~ev['comparison'].str.startswith('matched_') & (ev['comparison'] != 'FH_FM')]
    a, b = ev['comparison'].str[0], ev['comparison'].str.split('_').str[1].str[0]
    ev['kind'] = np.where(a != b, 'cross', np.where(a == 'H', 'HH', 'MM'))
    jn = pd.read_csv(ED + 'effects/junction_effects.tsv', sep='\t', usecols=['comparison', 'cell', 'cluster', 'psi1', 'psi2', 'testable'])
    jn = jn[jn['testable'] & jn['comparison'].isin(set(ev['comparison']))]
    jn = jn.merge(ev[['comparison', 'cell', 'cluster']], on=['comparison', 'cell', 'cluster'])
    from scipy import stats as st
    per = ev.groupby(['kind', 'cell', 'comparison']).agg(pct=('status_m0.1', lambda x: 100 * (x == 'DS').mean()),
                                                          med=('max_abs_dpsi', 'median'))
    per['r'] = jn.groupby(['cell', 'comparison']).apply(lambda x: st.pearsonr(x['psi1'], x['psi2'])[0]) \
        .reindex(per.index.droplevel(0)).values
    base = per.groupby(['kind', 'cell']).median()
    # controls: the events comparable in the control and in all nine human-mouse pairs of the cell type
    cs = s[s['kind'] == 'control'].set_index(['control', 'cell'])
    FACTOR = {'sex': '#7b3294', 'age': '#e7a1d0', 'tissue': '#8c6d31'}
    PAIRS = {'HH': ('#2a78d6', 'Human-human'), 'MM': ('#1baf7a', 'Mouse-mouse'), 'cross': ('#eb6834', 'Human-mouse')}
    bars = []   # (cell, label, color, hatch, (pct, median, r))
    for cell in ['CD4T', 'CD8T', 'NveB', 'NK', 'Mono']:
        for k, (col, _) in PAIRS.items():
            v = base.loc[(k, cell)]
            bars.append((cell, {'HH': 'HH', 'MM': 'MM', 'cross': 'HM'}[k], col, '', (v['pct'], v['med'], v['r'])))
        for factor in ('sex', 'age', 'tissue'):
            for comp, label, ds in CONTROLS:
                sp, fac = label.split()
                if fac != factor or (comp, cell) not in cs.index:
                    continue
                r = cs.loc[(comp, cell)]
                bars.append((cell, f"{sp[0]} {factor}", FACTOR[factor], '////' if sp == 'Mouse' else '',
                             (r['pct_DS_median'], r['median_max_abs_dpsi'], r['pearson_median'])))
    x, xt, gap, pos = [], [], 0.8, 0.0
    centers = {}
    for i, bb in enumerate(bars):
        if i and bb[0] != bars[i - 1][0]:
            pos += gap
        x.append(pos); centers.setdefault(bb[0], []).append(pos); pos += 1
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.6), sharex=True, gridspec_kw={'hspace': 0.12})
    for j, ylab in enumerate(['% differentially spliced', 'median event max |ΔPSI|', 'Pearson r of junction PSI']):
        ax = axes[j]
        for xi, (cell, lab, col, hatch, v) in zip(x, bars):
            ax.bar(xi, v[j], width=0.8, color=col, hatch=hatch, edgecolor='white' if hatch else col, linewidth=0)
            if j == 0 and lab not in ('HH', 'MM', 'HM'):   # control values are close to 0: written above the bar
                ax.text(xi, v[j] + 0.8, f'{v[j]:.1f}' if v[j] else '0', ha='center', va='bottom', fontsize=5, rotation=90)
        ax.set_ylabel(ylab)
        if j == 2:
            ax.set_ylim(0.75, 1.0)
        ax.text(-0.08, 1.02, 'ABC'[j], transform=ax.transAxes, fontsize=10, fontweight='bold')
    axes[-1].set_xticks(x)
    axes[-1].set_xticklabels([bb[1] for bb in bars], rotation=90, fontsize=6)
    for cell, xs in centers.items():
        axes[-1].text(np.mean(xs), -0.42, CELL_LABEL[cell], transform=axes[-1].get_xaxis_transform(), ha='center',
                      va='top', fontsize=8, fontweight='bold')
    from matplotlib.patches import Patch
    handles = [Patch(color=c, label=f'{n} dataset pairs') for c, n in PAIRS.values()] + \
              [Patch(facecolor=c, label=f'{f.capitalize()} control') for f, c in FACTOR.items()] + \
              [Patch(facecolor='#bdbdbd', hatch='////', edgecolor='white', label='Mouse control (hatched)')]
    axes[0].legend(handles=handles, frameon=False, ncol=4, loc='lower center', bbox_to_anchor=(0.5, 1.05), fontsize=6.5)
    fig.text(0.02, -0.02, 'Figure S6', fontsize=8)
    fig.savefig(FIG + 'Figure_S6.pdf', bbox_inches='tight')
    fig.savefig(FIG + 'Figure_S6.tif', bbox_inches='tight', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
    pd.DataFrame([dict(cell=b_[0], bar=b_[1], pct_DS=b_[4][0], median_max_abs_dpsi=b_[4][1], pearson=b_[4][2])
                  for b_ in bars]).to_csv(FIG + 'Figure_S6_values.tsv', sep='\t', index=False)
    print('wrote Figure_S6')


if __name__ == '__main__':
    main()

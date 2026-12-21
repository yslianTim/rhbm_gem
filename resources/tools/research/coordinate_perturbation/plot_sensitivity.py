"""Render the study figures from verified per-seed tables."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, PercentFormatter
import numpy as np
import pandas as pd

from run_sensitivity_study import OUT, STUDY, directory

COLORS = ['#19658b', '#c46220', '#068576', '#624998', '#a04363', '#987500']
GROUPS = ['all', 'main_chain', 'side_chain']
SIGMAS = [0] + STUDY['sigma_angstrom']
plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False,
                     'text.color': '#172e40', 'axes.labelcolor': '#172e40',
                     'axes.edgecolor': '#acbbc5', 'font.size': 10})


def curves(table, name, panels, series, percent=True):
    fig, axes = plt.subplots((len(panels)+1)//2, 2, figsize=(11, 3.5*((len(panels)+1)//2)),
                             layout='constrained', squeeze=False)
    scope = {'features': 'Selected features and diagnostics', 'effects': 'Qualified runs'}.get(name, 'End-to-end')
    fig.suptitle(f'9KAY  /  Chain A      •      {scope}      •      Mean ± sample SD', fontsize=13)
    for ax, (metric, title) in zip(axes.flat, panels):
        for color, key in zip(COLORS, series):
            values = table[table.group == key].sort_values('sigma')
            if values[metric + '_mean'].isna().all() or (metric == 'unknown_false_acceptance' and key != 'all'):
                continue
            ax.errorbar(values.sigma, values[metric + '_mean'], yerr=values[metric + '_std'].fillna(0),
                        color=color, marker='o', ms=4, capsize=3, label='all = side chain (6 S)' if metric == 'unknown_false_acceptance' else key.replace('_', ' '))
        ax.set(title=title, xlabel='Per-axis σ (Å)', xticks=SIGMAS)
        ax.set_xticks(SIGMAS, [f'{s:g}' for s in SIGMAS], fontsize=8, rotation=45)
        ax.grid(axis='y', alpha=.2)
        if name == 'effects':
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{100*v:g} pp'))
        elif percent:
            ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(OUT / (name + '.png'), dpi=170)
    plt.close(fig)


def rejection(runs):
    fig, ax = plt.subplots(figsize=(9, 4.5), layout='constrained')
    colors = plt.get_cmap('viridis')(np.linspace(0, .9, len(SIGMAS)))
    for color, sigma in zip(colors, SIGMAS, strict=True):
        values = []
        for r in runs[(runs.sigma == sigma) & runs.available].itertuples():
            path = directory(r.seed, r.sigma) / 'atoms.csv.gz'
            values.append(pd.read_csv(path, usecols=['ratio']).ratio.dropna().to_numpy())
        if values:
            x = np.sort(np.concatenate(values))
            ax.step(x, np.arange(1, len(x)+1)/len(x), where='post', color=color,
                    label=f'{sigma:.2f} Å  (n={len(values)})')
    ax.axvline(1, color='#394353', ls='--', lw=1)
    ax.set(xscale='log', xlim=(.01, 100), ylim=(0, 1.01), title='9KAY · Chain A', xlabel='True-class score / cutoff')
    ax.legend(loc='center left', bbox_to_anchor=(1, .5), frameon=False, fontsize=8)
    ax.grid(axis='y', alpha=.2)
    ax.set_ylabel('Empirical CDF of available CNO scores')
    fig.savefig(OUT / 'rejection.png', dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    perf = pd.read_csv(OUT / 'performance_summary.csv')
    actual = perf[(perf.scope == 'end_to_end') & perf.arm.isin(['P00', 'P11'])]
    curves(actual, 'performance', [('closed_accuracy', 'Closed-set accuracy'),
           ('known_effective_accuracy', 'Known effective accuracy'),
           ('known_false_rejection', 'Known false rejection'),
           ('unknown_false_acceptance', 'Unknown false acceptance')], GROUPS)
    curves(actual, 'elements', [(e + '_' + m, e + ' ' + m) for e in 'CNO'
                                   for m in ('recall', 'precision')], GROUPS)
    curves(actual, 'chains',
           [('known_effective_accuracy', 'Known effective accuracy'), ('known_false_rejection', 'Known false rejection'),
            ('C_recall', 'Carbon recall'), ('C_kfr', 'Carbon false rejection')],
           ['main_chain', 'side_chain'])
    stability = pd.read_csv(OUT / 'stability_summary.csv')
    curves(stability, 'features',
           [('sum2_rmse', 'Normalized distance sum · RMSE'), ('distance_rmse', 'Nearest distance (diagnostic) · RMSE (Å)'),
            ('magnitude_rmse', 'Relative magnitude · RMSE'), ('relative_width_rmse', 'Relative width · RMSE'),
            ('fraction_rmse', 'Signed charge fraction · RMSE'), ('shell_contrast_rmse', 'Robust shell contrast · RMSE'),
            ('angular_dispersion_rmse', 'Weighted angular cosine dispersion · RMSE'),
            ('top15_jaccard', 'Global top-15 · Jaccard')],
           GROUPS, percent=False)
    effects = pd.read_csv(OUT / 'effects_summary.csv')
    curves(effects[effects.scope == 'conditional'], 'effects',
           [(k, k.capitalize() + ' · change in KEA') for k in ['geometry', 'signal', 'interaction', 'total']], GROUPS)
    rejection(pd.read_csv(OUT / 'runs.csv'))

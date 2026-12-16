"""Figures for the paired 9KAY study."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from compare_knn import CNO, DEST, KEA, STUDY

COLORS = {'v8': '#235483', 'global': '#B54719'}
LABELS = {'v8': 'v8  ·  30 → 15', 'global': 'Global-15'}
SIGMA = [0] + STUDY['sigma_angstrom']
plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False,
                     'axes.edgecolor': '#b0bbc5', 'text.color': '#182f43', 'axes.labelcolor': '#182f43',
                     'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'axes.titlepad': 12,
                     'ytick.major.size': 0, 'axes.axisbelow': True, 'font.size': 10})


def curves(ax, table, key, title):
    for method, color in COLORS.items():
        rows = table[table.method == method].sort_values('sigma')
        ax.errorbar(rows.sigma, 100*rows[key + '_mean'], yerr=100*rows[key + '_std'].fillna(0),
                    color=color, marker='o' if method == 'v8' else 's', capsize=3, lw=2, ms=5,
                    label=LABELS[method])
    ax.set_xticks(SIGMA, [f'{s:g}' for s in SIGMA], fontsize=9, rotation=45)
    ax.set(title=title, xlabel='Per-axis σ (Å)')
    ax.yaxis.set_major_formatter(PercentFormatter(100, 0))
    ax.grid(axis='y', color='#e3e9ee')


def save(fig, name):
    fig.savefig(DEST / (name + '.png'), dpi=180, bbox_inches='tight', pad_inches=.22)
    plt.close(fig)


def crossover_figure(paired):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.4), layout='constrained')
    close = paired[paired.sigma <= .05]
    all_atoms = close[close.group == 'all']
    key = 'delta_' + KEA
    for seed, rows in all_atoms[all_atoms.seed != 0].groupby('seed'):
        series = rows.set_index('sigma')[key].sort_index()
        series.loc[0] = all_atoms.loc[all_atoms.sigma == 0, key].item()
        series = series.reindex(sorted(close.sigma.unique()))
        left.plot(series.index, series * 100, marker='o', ms=3, lw=1, alpha=.72, label=str(seed))
    means = close.groupby(['sigma', 'group'])[key].mean().unstack() * 100
    left.plot(means.index, means['all'], marker='o', lw=2.5, color='#182f43', label='Mean')
    for col, name, color in [('main_chain', 'Main chain', '#18745c'), ('side_chain', 'Side chain', '#85468c')]:
        right.plot(means.index, means[col], marker='o', lw=2, color=color, label=name)
    for ax, title in [(left, 'All CNO by seed'), (right, 'Mean by chain group')]:
        ax.axhline(0, color='#526578', ls='--', lw=1)
        ax.set_xticks(means.index, [f'{s:g}' for s in means.index])
        ax.set(title=title, xlabel='Per-axis σ (Å)', ylabel='Global-15 − v8  ·  KEA (pp)')
        ax.grid(axis='y', color='#e3e9ee')
        ax.legend(frameon=False, ncol=2, fontsize=9, loc='upper left')
    save(fig, 'crossover')


if __name__ == '__main__':
    scores = pd.read_csv(DEST / 'performance_conditional_summary.csv')
    actual = scores[scores.arm.isin(['P00', 'P11'])]
    all_atoms = actual[actual.group == 'all']
    paired = pd.read_csv(DEST / 'paired.csv')
    paired = paired[paired.available & paired.arm.isin(['P00', 'P11'])]
    crossover_figure(paired)
    paired = paired[paired.group == 'all']
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.4), layout='constrained')
    curves(left, all_atoms, KEA, 'KEA on qualified runs')
    left.legend(frameon=False, loc='lower left')
    right.axhline(0, color='#62768a', lw=1)
    for i, sigma in enumerate(SIGMA):
        values = 100*paired.loc[paired.sigma == sigma, 'delta_' + KEA].to_numpy()
        color = COLORS['global' if values.mean() > 0 else 'v8']
        right.bar(i, values.mean(), width=.58, color=color, alpha=.17)
        right.scatter(i + np.linspace(-.16, .16, len(values)) if sigma else [i], values, s=23, color=color)
        right.text(i, values.max()+.6 if values.mean() > 0 else values.min()-.95,
                   f'{values.mean():+.2f}', ha='center', weight='bold', color=color)
    right.set_xticks(range(len(SIGMA)), [f'{s:g}' for s in SIGMA])
    right.set(ylim=(-4.4, 10.7), xlabel='Per-axis σ (Å)   •   One dot per qualified run',
              title='Paired KEA difference  ·  Global-15 − v8 (pp)')
    right.grid(axis='y', color='#e3e9ee')
    save(fig, 'comparison')

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
    curves(axes[0, 0], all_atoms, 'closed_accuracy', 'Closed-set accuracy')
    curves(axes[0, 1], all_atoms, 'known_coverage', 'Known coverage')
    for ax, group, title in zip(axes[1], ['main_chain', 'side_chain'], ['Main-chain KEA', 'Side-chain KEA']):
        curves(ax, actual[actual.group == group], KEA, title)
    axes[0, 0].legend(frameon=False)
    save(fig, 'chains')

    fig, axes = plt.subplots(3, 2, figsize=(11, 10), layout='constrained', sharey=True)
    for row, element in zip(axes, CNO):
        for ax, key in zip(row, ['recall', 'precision']):
            curves(ax, all_atoms, element + '_' + key, element + '  ·  ' + key.capitalize())
            ax.set_ylim(0, 104)
    axes[0, 0].legend(frameon=False, loc='lower left')
    save(fig, 'elements')

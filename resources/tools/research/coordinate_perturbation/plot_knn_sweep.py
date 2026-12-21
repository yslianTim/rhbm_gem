"""Plot paired 9KAY sensitivity for the four pooled-calibration candidates."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

from analyze_knn_sweep import DEST, KEA, KS


def plot():
    data = pd.read_csv(DEST / 'curves.csv')
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    for ax, metric, label in zip(axes.flat, [KEA, 'closed_accuracy', 'N_recall', 'loss'],
                                 ['Known effective accuracy (%)', 'Closed-set accuracy (%)',
                                  'Nitrogen recall (%)', 'KEA loss from baseline (pp)']):
        for k, color, marker in zip(KS, ['#005c80', '#c75117', '#168571', '#8651a7'], 'os^D'):
            rows = data[(data.scope == 'conditional') & (data.variant == k)]
            ax.plot(rows.sigma, rows[metric] * 100, marker=marker, markersize=5,
                    color=color, label=f'K = {k}', linewidth=2)
        ax.set_title(label, loc='left', fontsize=12, weight='bold', pad=10)
        ax.grid(axis='y', color='#dae2e8')
        ax.spines[['top', 'right', 'left']].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.set_xticks(rows.sigma)
        ax.tick_params(axis='x', labelsize=8)
    for ax in axes[1]:
        ax.set_xlabel('Coordinate noise σ (Å)', labelpad=10)
    fig.subplots_adjust(top=.82, bottom=.14, hspace=.27, wspace=.18, left=.07, right=.97)
    fig.suptitle('9KAY  /  Chain A     •     v13 sensitivity to coordinate noise',
                 x=.055, y=.97, ha='left', weight='bold', fontsize=17)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='upper left',
               bbox_to_anchor=(.05, .93), ncols=4, frameon=False)
    fig.text(.055, .028, 'Qualified runs per σ  •  ' + ' / '.join(map(str, rows.n)) +
             '     |     Paired seeds, pooled LORO calibration', color='#45596d')
    fig.savefig(DEST / 'sensitivity.png', dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    plot()

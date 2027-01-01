"""Shared dark-theme plotting helpers for radar figures."""

from pathlib import Path

import matplotlib.pyplot as plt

BACKGROUND = "#0d0d0d"
PANEL = "#1a1a1a"
CMAP = "inferno"
DPI = 150


def dark_figure(figsize=(14, 6)):
    """Create a figure and axes styled for high-contrast radar plots."""
    fig, ax = plt.subplots(figsize=figsize)
    fig.patch.set_facecolor(BACKGROUND)
    ax.set_facecolor(BACKGROUND)
    ax.tick_params(colors="white")
    for spine in ax.spines.values():
        spine.set_edgecolor("white")
    return fig, ax


def label(ax, title, xlabel, ylabel):
    ax.set_title(title, color="white", fontsize=13, pad=12)
    ax.set_xlabel(xlabel, color="white", fontsize=11)
    ax.set_ylabel(ylabel, color="white", fontsize=11)


def legend(ax, fontsize=9, **kwargs):
    ax.legend(facecolor=PANEL, edgecolor="white", labelcolor="white",
              fontsize=fontsize, **kwargs)


def colorbar(fig, mappable, ax, text="Power (dB)", pad=0.01):
    cbar = fig.colorbar(mappable, ax=ax, pad=pad)
    cbar.set_label(text, color="white", fontsize=11)
    cbar.ax.yaxis.set_tick_params(color="white")
    plt.setp(cbar.ax.yaxis.get_ticklabels(), color="white")
    return cbar


def save(fig, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=DPI, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"    Saved -> {path}")


def waterfall(ax, power_db, freqs_hz, duration_s, freq_scale=1000.0,
              vmin=None, vmax=None):
    """Draw a time-frequency waterfall and return the image handle.

    When vmin/vmax are omitted the scale is set to +/-2.5 sigma about the mean,
    which keeps the target visible after mean removal has centred the data
    near zero.
    """
    if vmin is None:
        mean, std = power_db.mean(), power_db.std()
        vmin, vmax = mean - 2.5 * std, mean + 2.5 * std

    return ax.imshow(
        power_db.T, aspect="auto", origin="lower",
        extent=[0, duration_s,
                freqs_hz[0] / freq_scale, freqs_hz[-1] / freq_scale],
        vmin=vmin, vmax=vmax, cmap=CMAP, interpolation="nearest",
    )

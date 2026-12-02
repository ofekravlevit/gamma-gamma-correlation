"""Shared helpers: data loading, plotting style and fit models."""
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figures")
RES = os.path.join(ROOT, "results")

FWHM_PER_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))  # 2.3548


def load_mca(path):
    """Read an Amptek .mca file and return (counts per channel, real time in s)."""
    with open(path, encoding="latin1") as f:
        lines = [l.strip() for l in f]
    i, j = lines.index("<<DATA>>"), lines.index("<<END>>")
    counts = np.array([int(x) for x in lines[i + 1:j]], dtype=float)
    real = next((float(l.split(":")[1]) for l in lines if l.startswith("Real Time:")), np.nan)
    return counts, real


def load_csv(name):
    """Load a measurement table from data/measurements as a structured array."""
    with open(os.path.join(DATA, "measurements", name)) as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    return np.genfromtxt(lines, delimiter=",", names=True, dtype=None, encoding=None)


def setup_style():
    plt.rcParams.update({
        "font.size": 11, "axes.labelsize": 12, "axes.titlesize": 12,
        "legend.fontsize": 10, "xtick.labelsize": 10, "ytick.labelsize": 10,
        "figure.dpi": 150, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "axes.grid": True, "grid.alpha": 0.3,
    })


def savefig(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".pdf"))
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=200)
    plt.close(fig)


def gauss_lin(x, A, mu, s, c0, c1):
    """Gaussian photopeak on a linear background."""
    return A * np.exp(-(x - mu) ** 2 / (2 * s ** 2)) + c0 + c1 * (x - mu)


def two_gauss_lin(x, A1, mu1, s1, A2, mu2, s2, c0, c1):
    """Two Gaussian photopeaks on a common linear background."""
    xm = 0.5 * (mu1 + mu2)
    return (A1 * np.exp(-(x - mu1) ** 2 / (2 * s1 ** 2))
            + A2 * np.exp(-(x - mu2) ** 2 / (2 * s2 ** 2)) + c0 + c1 * (x - xm))


def rebin(x, y, n):
    m = len(x) // n * n
    return x[:m].reshape(-1, n).mean(1), y[:m].reshape(-1, n).sum(1)


def flat_top(x, h, x1, x2, w):
    """Plateau of height h between x1 and x2 with error-function edges of width w."""
    from scipy.special import erf
    return h * 0.25 * (1 + erf((x - x1) / w)) * (1 + erf((x2 - x) / w))


def disk_overlap(theta, R0, theta0, alpha):
    """Coincidence rate for back-to-back photons and two circular detectors of
    angular radius alpha [deg]: normalized overlap area of two disks whose centres
    are |theta - theta0| apart."""
    d = np.abs(np.asarray(theta, float) - theta0)
    out = np.zeros_like(d)
    m = d < 2 * alpha
    out[m] = (2 * alpha ** 2 * np.arccos(d[m] / (2 * alpha))
              - 0.5 * d[m] * np.sqrt(4 * alpha ** 2 - d[m] ** 2))
    return R0 * out / (np.pi * alpha ** 2)

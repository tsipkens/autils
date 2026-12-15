
import numpy as np

from scipy.sparse import diags, csr_array
from numpy.random import default_rng
from scipy.stats import norm

import matplotlib.pyplot as plt


from tqdm import tqdm

# ------ CUSTOM TQDM WITH COLOR ------
# ANSI color codes
GREEN = "\033[92m"
BLUE = "\033[96m"
YELLOW = "\033[93m"
GRAY = "\033[30m"  # alt. 90m
RESET = "\033[0m"

class tqdm2(tqdm):
    def format_meter(self, n, total, elapsed, colour=None, **kwargs):
        if total:
            frac = n / total
            bar_length = 25

            filled_len = int(bar_length * frac)
            empty_len = bar_length - filled_len

            if frac >= 1 or colour == 'green':
                bar = (
                    GREEN + "█" * filled_len + RESET +
                    GRAY + "█" * empty_len + RESET
                )
            elif colour == 'yellow':
                bar = (
                    YELLOW + "█" * filled_len + RESET +
                    GRAY + "█" * empty_len + RESET
                )
            else:
                bar = (
                    BLUE + "█" * filled_len + RESET +
                    GRAY + "█" * empty_len + RESET
                )

            # Percentage
            percentage = f"{100 * frac:3.0f}%"

            # Timing
            rate = n / elapsed if elapsed > 0 else 0
            remaining = (total - n) / rate if rate > 0 else 0

            elapsed_str = self.format_interval(elapsed)
            remaining_str = self.format_interval(remaining) if rate > 0 else "??:??"

            return (
                f"{percentage}|{bar}| "
                f"[{n}/{total}] "
                f"[{elapsed_str}<{remaining_str}]"
            )
        else:
            return super().format_meter(n, total, elapsed, **kwargs)


# ------ NOISE MODEL ------
# Poisson-Gaussian model, with the signal b0 normalized such that b0 * n_tot is
# the expected number of counts. The noisy data is
#     b = [Poisson(b0 * n_tot) + n_tot * gam * N(0, 1)] / n_tot,
# with variance sig^2 = b0 / n_tot + gam^2 (Poisson + additive background).

def noise_std(b0, n_tot=1, gam=0., floor=1e-6):
    """
    Standard deviation of Poisson-Gaussian noise.

    Parameters:
    b0      : array-like
              Signal, normalized such that b0 * n_tot is the expected counts.
    n_tot   : float, optional
              Count scaling. Default 1 (b0 in counts).
    gam     : float or array-like, optional
              Standard deviation of additive Gaussian background, in the
              same units as b0 (absolute, not relative). Default 0.
    floor   : float, optional
              Lower bound on sig, relative to max(sig), so that elements with
              b0 = 0 and gam = 0 do not have zero variance (infinite weight).
              Default 1e-6.

    Returns:
    sig     : np.ndarray
              Noise standard deviation for each element of b0.
    """
    b0 = np.asarray(b0, dtype=float).ravel()
    sig = np.sqrt(np.maximum(b0, 0) / n_tot + np.asarray(gam, dtype=float) ** 2)
    sig = np.broadcast_to(sig, b0.shape).copy()
    if sig.max() > 0:
        sig = np.maximum(sig, floor * sig.max())
    return sig


def noise_Lb(sig):
    """
    Cholesky factor of the inverse covariance, Lb = diag(1 / sig), so that
    Lb @ (b - A @ x) is a vector of unit-variance residuals.
    """
    sig = np.asarray(sig, dtype=float).ravel()
    return diags(1.0 / sig, offsets=0, shape=(len(sig), len(sig)), format='csr')


def add_noise(b0, n_tot=1, gam=0., model='poisson', clip=False, seed=0):
    """
    Draw a noisy realization of the signal b0 under a Poisson-Gaussian model.

    Parameters:
    b0      : array-like
              Noiseless signal, normalized such that b0 * n_tot is the expected counts.
    n_tot   : float, optional
              Count scaling. Default 1 (b0 in counts).
    gam     : float or array-like, optional
              Standard deviation of additive Gaussian background (same units
              as b0). Default 0 (pure Poisson).
    model   : str, optional
              'poisson' (default): exact Poisson counts plus Gaussian background.
              'gaussian': Gaussian approximation, b = b0 + sig * N(0, 1), which
              is continuous (no rounding to counts).
    clip    : bool, optional
              Set negative values to zero. Default False. Only use this if the
              downstream method requires b >= 0: clipping biases the data
              upwards where the signal is small relative to the background, and
              Lb (from noise_std) no longer describes the noise there.
    seed    : int, np.random.Generator, or None, optional
              Random seed or generator. Default 0 (reproducible). Use None for
              a fresh realization, or pass a shared Generator (or different
              seeds) when generating several datasets that should have
              independent noise.

    Returns:
    b       : np.ndarray
              Noisy data.
    """
    b0 = np.asarray(b0, dtype=float)
    rng = seed if isinstance(seed, np.random.Generator) else default_rng(seed)
    gam = np.asarray(gam, dtype=float)

    if model == 'poisson':
        b = rng.poisson(np.maximum(b0, 0) * n_tot) / n_tot
        b = b + gam * rng.standard_normal(size=b0.shape)  # background is continuous, not counted
    elif model == 'gaussian':
        sig = noise_std(b0, n_tot, gam, floor=0).reshape(b0.shape)
        b = b0 + sig * rng.standard_normal(size=b0.shape)
    else:
        raise ValueError(f"Unknown noise model: '{model}'.")

    if clip:
        b = np.maximum(b, 0)

    return b


def gen_noise(b0, n_tot=1, gam=0., model='poisson', clip=False, seed=0, Lb_from='true'):
    """
    Corrupt a signal with Poisson-Gaussian noise and return the corresponding Lb.

    Parameters:
    b0, n_tot, gam, model, clip, seed :
              See add_noise.
    Lb_from : str, optional
              'true' (default): Lb from the noiseless signal b0 (oracle noise level).
              'data': Lb estimated from the noisy data (as one would in practice),
              using max(b, 0) in place of b0.

    Returns:
    b       : np.ndarray
              Noisy data.
    Lb      : scipy.sparse matrix
              Cholesky factor of the inverse covariance, diag(1 / sig).
    """
    b = add_noise(b0, n_tot, gam, model=model, clip=clip, seed=seed)

    if Lb_from == 'true':
        sig = noise_std(b0, n_tot, gam)
    elif Lb_from == 'data':
        sig = noise_std(b, n_tot, gam)
    else:
        raise ValueError(f"Unknown Lb_from: '{Lb_from}'.")

    return b, noise_Lb(sig)


def get_noise(b0, n_tot=1, gam0=1e-6, f_apx=1, **kwargs):
    """
    Legacy interface to gen_noise, kept for existing scripts. Prefer gen_noise.

    Parameters:
    b0      : array-like
              Signal, normalized such that b0 * n_tot is the expected counts.
    n_tot   : float, optional
              Count scaling. Default 1 (b0 in counts).
    gam0    : float, optional
              Gaussian background, relative to the maximum Poisson standard
              deviation, i.e., gam = gam0 * sqrt(max(b0) / n_tot). Default 1e-6.
    f_apx   : bool, optional
              Use Gaussian approximation for Poisson noise (model='gaussian').
              Default 1.
    **kwargs
              Passed to gen_noise (e.g., seed, clip, Lb_from).

    Returns:
    b       : np.ndarray
              Noisy data.
    Lb      : scipy.sparse matrix
              Cholesky factor of the inverse covariance.
    """
    b0 = np.asarray(b0, dtype=float).ravel()
    gam = gam0 * np.sqrt(np.max(b0) / n_tot)
    model = 'gaussian' if f_apx else 'poisson'
    return gen_noise(b0, n_tot, gam, model=model, **kwargs)


def gen_data(A, d, mu, s, w=None, d_star=None, N=1e3):
    """
    Generates data based on a multimodal normal distribution and adds noise.

    Parameters:
    A : array
        The matrix used for reconstruction.
    d : array
        Particle mobility diameters.
    mu : array
        Mean diameters for the distribution.
    s : array
        Standard deviations for the distribution.
    w : array, optional
        Weighting for each mode. Defaults to equal weights.
    d_star : array, optional
        Setpoints for plotting. If None, no plot is generated.
    N : int, optional
        Number of particles to simulate noise. Default is 1000.

    Returns:
    b : array
        Data with noise.
    Lb : array
        Noise covariance matrix.
    x0 : array
        The true underlying distribution.
    """

    # Determine whether to plot or not
    f_plot = d_star is not None

    # If N is not provided, set a default
    N = int(N)

    if not type(mu) == list and not isinstance(mu, np.ndarray):
        mu = [mu]
        s = [s]
        w = None if w is None else [w]

    # Weighting for multiple modes
    if w is None:
        w = np.ones(len(mu))

    # Initialize the true distribution x0
    x0 = np.zeros_like(d)

    # Sum over multiple modes (unimodal or multimodal distributions)
    for ii in range(len(mu)):
        x0 += w[ii] * norm.pdf(np.log(d), np.log(mu[ii]), np.log(s[ii])) * (np.sqrt(2 * np.pi) * np.log(s[ii]))

    # Calculate the noiseless signal b0
    b0 = A @ x0

    # Add noise to the data
    b, Lb = get_noise(b0, N)

    # Plot the data and distribution if d_star is provided
    if f_plot:
        d_star2 = np.exp(np.log(d_star) - (np.log(d_star[1]) - np.log(d_star[0])) / 2)  # Shift setpoints by half
        d_star2 = np.concatenate((d_star2, [np.exp(np.log(d_star[-1]) + (np.log(d_star[1]) - np.log(d_star[0])) / 2)]))

        plt.figure()
        plt.errorbar(d_star, b, 2 / Lb.diagonal(), fmt='none', ecolor=[0.8, 0.8, 0.8])

        plt.plot(d_star, b0, '-b', label='Real distribution')
        plt.stairs(b, d_star2, color=[0.8, 0.8, 0.8], label='Noisy data')
        plt.plot(d_star, b, 'b.', markersize=3)

        plt.xscale('log')
        plt.title('Real distribution and data')

        plt.ylim(bottom=0)
        plt.legend()
        plt.show()

    return b, Lb, x0

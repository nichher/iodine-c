"""Amplitude of a circular orbit at fixed period, with a linear trend."""
import numpy as np


def kfit(t, rv, err, P=14.6516, trend=1, jitter=0.0):
    e = np.hypot(err, jitter); x = (t - np.median(t)) / 365.25
    X = np.stack([np.sin(2 * np.pi * t / P), np.cos(2 * np.pi * t / P)] + [x ** k for k in range(trend + 1)], 1)
    A = X / e[:, None]; cov = np.linalg.inv(A.T @ A); c = cov @ A.T @ (rv / e); r = rv - X @ c; dof = len(t) - X.shape[1]
    chi = ((r / e) ** 2).sum(); K = np.hypot(*c[:2]); J = c[:2] / K
    return dict(K=float(K), err=float(np.sqrt(J @ cov[:2, :2] @ J) * max(1, np.sqrt(chi / dof))), rms=float(np.std(r)), chi2r=float(chi / dof))


def kfit_multi(t, rv, err, periods=(14.6516, 44.3989, 5574.2)):
    """Circular orbits at fixed periods plus a constant; returns K and error of each, errors scaled by the residual scatter."""
    X = np.stack([f(2 * np.pi * t / P) for P in periods for f in (np.sin, np.cos)] + [np.ones_like(t)], 1); A = X / err[:, None]
    cov = np.linalg.inv(A.T @ A); c = cov @ A.T @ (rv / err); r = rv - X @ c; s2 = ((r / err) ** 2).sum() / (len(t) - X.shape[1]); out = []
    for i in range(len(periods)):
        q = c[2 * i:2 * i + 2]; K = np.hypot(*q); J = q / K; out.append((float(K), float(np.sqrt(J @ cov[2 * i:2 * i + 2, 2 * i:2 * i + 2] @ J * s2))))
    return dict(K=out, rms=float(np.std(r)))

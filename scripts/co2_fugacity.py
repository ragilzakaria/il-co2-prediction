"""Fugacity of pure CO2 from the Peng-Robinson equation of state (Peng and Robinson, Ind. Eng. Chem.
Fundam. 1976), with CO2 constants Tc = 304.13 K, Pc = 7.3773 MPa, omega = 0.22394 (Span and Wagner,
J. Phys. Chem. Ref. Data 1996).

Where the cubic has three real roots (below Tc, near the saturation pressure), the root with the lower
fugacity (the stable phase) is taken.

    phi, f_kPa = fugacity(T_K, P_kPa)      # arrays
"""
import numpy as np

TC, PC, OMEGA, R = 304.13, 7377.3, 0.22394, 8.314462618   # K, kPa, -, J/(mol K)


def fugacity(T, P):
    T, P = np.broadcast_arrays(np.asarray(T, float), np.asarray(P, float))
    kappa = 0.37464 + 1.54226 * OMEGA - 0.26992 * OMEGA ** 2
    alpha = (1 + kappa * (1 - np.sqrt(T / TC))) ** 2
    a = 0.45724 * R ** 2 * TC ** 2 / (PC * 1e3) * alpha
    b = 0.07780 * R * TC / (PC * 1e3)
    A = a * P * 1e3 / (R * T) ** 2
    B = b * P * 1e3 / (R * T)
    phi = np.empty(T.shape)
    for i in np.ndindex(T.shape):
        Ai, Bi = A[i], B[i]
        roots = np.roots([1, -(1 - Bi), Ai - 3 * Bi ** 2 - 2 * Bi, -(Ai * Bi - Bi ** 2 - Bi ** 3)])
        Z = roots[np.abs(roots.imag) < 1e-9].real
        Z = Z[Z > Bi]
        lnphi = (Z - 1 - np.log(Z - Bi)
                 - Ai / (2 * np.sqrt(2) * Bi) * np.log((Z + (1 + np.sqrt(2)) * Bi) / (Z + (1 - np.sqrt(2)) * Bi)))
        phi[i] = np.exp(lnphi.min())
    return phi, phi * P

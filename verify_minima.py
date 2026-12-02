#!/usr/bin/env python3
"""Standalone check of the cluster minima in this dataset (needs only Python 3 and numpy).

For every xyz file listed in minima.csv it
  1. recomputes the energy from the coordinates with the potentials defined below,
  2. computes the analytic gradient and reports its maximum component and Euclidean norm,
  3. checks the recomputed energy against the energy in the xyz comment line and in minima.csv,
     and checks that it lies below the Cambridge Cluster Database (CCD) energy E_CCD,
  4. optionally (--hessian) diagonalises the Hessian and counts zero and negative eigenvalues.

usage:  python3 verify_minima.py [--hessian] [--dir DIR]
Exit status 0 only if every structure passes.

Potentials (reduced units of the CCD tables):
  modified Dzugutov (Doye & Wales, PRL 86, 5719 (2001)):
    V(r) = A (r^-m - B) exp(c/(r-a)) H(a-r) + B exp(d/(r-b)) H(b-r)
    A=3.00, m=4, c=0.52, a=1.65, B=2.109, d=0.55, b=1.94
  Z1, Z2 (Doye, Wales, Zetterling & Dzugutov, JCP 118, 2792 (2003)):
    V(r) = a exp(alpha r) cos(2 kF r) / r^3 + b (sigma/r)^n + V0   for r < rc, else 0
    Z1: a=1.58, alpha=-0.22, kF=4.120, b=4.2e8, sigma=0.331, n=18
    Z2: a=1.04, alpha=0.33,  kF=4.139, b=4.2e6, sigma=0.348, n=14.5
    rc = the third minimum of the unshifted potential (found here by Newton's method from
    2.649 / 2.645) and V0 = -V_unshifted(rc), so that V(rc) = 0.
"""
import argparse, csv, os, sys
import numpy as np

MDZ = dict(A=3.00, m=4.0, c=0.52, a=1.65, B=2.109, d=0.55, b=1.94)
ZPAR = {'Z1': dict(a=1.58, al=-0.22, kF=4.120, b=4.2e8, s=0.331, n=18.0, r0=2.649),
        'Z2': dict(a=1.04, al=0.33, kF=4.139, b=4.2e6, s=0.348, n=14.5, r0=2.645)}


def z_unshifted(r, p):
    """value and first derivative of the unshifted Z potential."""
    e = np.exp(p['al'] * r); k2 = 2.0 * p['kF']
    c, s = np.cos(k2 * r), np.sin(k2 * r)
    rep = p['b'] * (p['s'] / r) ** p['n']
    v = p['a'] * e * c / r ** 3 + rep
    dv = p['a'] * e * ((p['al'] * c - k2 * s) / r ** 3 - 3.0 * c / r ** 4) - p['n'] * rep / r
    return v, dv


def z_cutoff(p):
    """third minimum of the unshifted potential: Newton on V'(r) = 0 with a numerical V''."""
    r, h = p['r0'], 1e-6
    for _ in range(100):
        _, g = z_unshifted(r, p)
        _, gp = z_unshifted(r + h, p)
        _, gm = z_unshifted(r - h, p)
        step = g / ((gp - gm) / (2 * h))
        r -= step
        if abs(step) < 1e-14:
            break
    v, _ = z_unshifted(r, p)
    return r, -v


class Potential:
    def __init__(self, name):
        self.name = name
        if name == 'mDzugutov':
            self.rc = max(MDZ['a'], MDZ['b'])
        else:
            self.p = ZPAR[name]
            self.rc, self.V0 = z_cutoff(self.p)

    def pair(self, r):
        """v(r) and dv/dr for an array of distances r."""
        v = np.zeros_like(r); dv = np.zeros_like(r)
        if self.name == 'mDzugutov':
            P = MDZ
            k = r < P['a']; x = r[k]
            q = 1.0 / (x - P['a']); e1 = np.exp(P['c'] * q); h = x ** -P['m'] - P['B']
            v[k] += P['A'] * h * e1
            dv[k] += P['A'] * e1 * (-P['m'] * x ** (-P['m'] - 1) - h * P['c'] * q * q)
            k = r < P['b']; x = r[k]
            q = 1.0 / (x - P['b']); e2 = np.exp(P['d'] * q)
            v[k] += P['B'] * e2
            dv[k] += -P['B'] * e2 * P['d'] * q * q
        else:
            k = r < self.rc
            vv, dd = z_unshifted(r[k], self.p)
            v[k] = vv + self.V0
            dv[k] = dd
        return v, dv

    def energy_gradient(self, X):
        n = len(X)
        i, j = np.triu_indices(n, 1)
        d = X[i] - X[j]
        r = np.sqrt((d * d).sum(1))
        v, dv = self.pair(r)
        f = (dv / r)[:, None] * d
        G = np.zeros_like(X)
        np.add.at(G, i, f)
        np.add.at(G, j, -f)
        return v.sum(), G

    def hessian(self, X, h=1e-5):
        """central finite differences of the analytic gradient (numpy only)."""
        x0 = X.ravel().copy(); m = len(x0)
        H = np.zeros((m, m))
        for k in range(m):
            xp = x0.copy(); xp[k] += h
            xm = x0.copy(); xm[k] -= h
            H[:, k] = (self.energy_gradient(xp.reshape(-1, 3))[1].ravel()
                       - self.energy_gradient(xm.reshape(-1, 3))[1].ravel()) / (2 * h)
        return 0.5 * (H + H.T)


def read_xyz(path):
    with open(path) as fh:
        n = int(fh.readline())
        comment = fh.readline()
        X = np.array([[float(t) for t in fh.readline().split()[1:4]] for _ in range(n)])
    meta = dict(t.split('=', 1) for t in comment.split() if '=' in t)
    return X, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument('--hessian', action='store_true', help='also count zero/negative Hessian eigenvalues')
    a = ap.parse_args()
    pots = {}
    rows = list(csv.DictReader(open(os.path.join(a.dir, 'minima.csv'))))
    rows = [r for r in rows if r['xyz_file']]
    nfail = 0
    print('%-10s %4s %18s %14s %12s %9s %9s %s' % ('system', 'N', 'E_recomputed', 'E_CCD', 'dE', 'max|g|', '|g|', 'status'
                                                    + ('  zero/neg' if a.hessian else '')))
    for r in rows:
        sysn = r['system']
        pot = pots.setdefault(sysn, Potential(sysn))
        X, meta = read_xyz(os.path.join(a.dir, r['xyz_file']))
        N = int(r['N'])
        E, G = pot.energy_gradient(X)
        gmax, gnorm = np.abs(G).max(), np.linalg.norm(G)
        Ecsv, Ecom, Eccd = float(r['E_ours']), float(meta['E']), float(r['E_CCD'])
        ok = (len(X) == N and abs(E - Ecsv) < 1e-8 and abs(E - Ecom) < 1e-8 and gmax < 1e-6 and E < Eccd - 1e-6
              and meta.get('potential') == sysn)
        extra = ''
        if a.hessian:
            w = np.linalg.eigvalsh(pot.hessian(X))
            nz, nn = int((np.abs(w) < 1e-4).sum()), int((w < -1e-4).sum())
            ok = ok and nz == 6 and nn == 0
            extra = '  %d/%d' % (nz, nn)
        nfail += not ok
        print('%-10s %4d %18.10f %14.6f %+12.6f %9.1e %9.1e %s%s' % (sysn, N, E, Eccd, E - Eccd, gmax, gnorm,
                                                                     'ok' if ok else 'FAIL', extra))
    for name, pot in pots.items():
        if name != 'mDzugutov':
            print('%s: rc = %.12f  V0 = %.12f' % (name, pot.rc, pot.V0))
    print('checked %d structures: %d passed, %d failed' % (len(rows), len(rows) - nfail, nfail))
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()

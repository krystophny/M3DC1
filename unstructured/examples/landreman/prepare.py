"""Generate an exact family-1 VMEC-format container and signed heating table.

This is analytic data, not a VMEC solve. No equilibrium convergence is inferred
from a wout filename. Geometry is full-mesh; contravariant B is half-mesh.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
from family1 import (EPS, PA, DELTA, CHI, GAMMA, surface, cylinder_B,
                     xyz, source, references)


def coefficients(values, modes):
    f = np.fft.fft2(values)/values.size
    return np.array([(1 if m == n == 0 else 2)*f[m, -n]
                     for m, n in modes])


def make_wout(path):
    ns, M, N = 129, 8, 8
    modes = [(m, n) for m in range(M+1) for n in range(-N, N+1)
             if m or n >= 0]
    theta, phi = np.meshgrid(2*np.pi*np.arange(64)/64,
                             np.pi*np.arange(64)/64, indexing='ij')
    arrays = {k: np.zeros((ns, len(modes))) for k in
              ('rmnc', 'zmns', 'bsupumnc', 'bsupvmnc')}
    for i in range(ns):
        R, Z = surface(i/(ns-1), theta, phi)
        arrays['rmnc'][i] = coefficients(R, modes).real
        arrays['zmns'][i] = -coefficients(Z, modes).imag
        if not i:
            continue
        sh = (i-0.5)/(ns-1)
        R, Z = surface(sh, theta, phi)
        B = cylinder_B(R, Z, phi)
        # The parameter theta need not be straight-field-line theta. The
        # reader needs actual contravariant components in this geometry.
        h = 2e-5
        Rp, Zp = surface(sh, theta+h, phi)
        Rm, Zm = surface(sh, theta-h, phi)
        Rt, Zt = (Rp-Rm)/(2*h), (Zp-Zm)/(2*h)
        Rp, Zp = surface(sh, theta, phi+h)
        Rm, Zm = surface(sh, theta, phi-h)
        Rf, Zf = (Rp-Rm)/(2*h), (Zp-Zm)/(2*h)
        bv = B[..., 1]/R
        bu = ((B[..., 0]-bv*Rf)*Rt+(B[..., 2]-bv*Zf)*Zt)/(Rt*Rt+Zt*Zt)
        arrays['bsupumnc'][i] = coefficients(bu, modes).real
        arrays['bsupvmnc'][i] = coefficients(bv, modes).real
    with netcdf_file(path, 'w') as nc:
        nc.createDimension('radius', ns)
        nc.createDimension('mn_mode', len(modes))
        nc.createDimension('mn_mode_nyq', len(modes))
        for name, value in dict(ns=ns, ntor=N, mpol=M+1, nfp=2,
                                lasym__logical__=0).items():
            nc.createVariable(name, 'i', ())[...] = value
        for name, vals, dim in (
            ('xm', [m for m, n in modes], 'mn_mode'),
            ('xn', [2*n for m, n in modes], 'mn_mode'),
            ('xm_nyq', [m for m, n in modes], 'mn_mode_nyq'),
            ('xn_nyq', [2*n for m, n in modes], 'mn_mode_nyq')):
            nc.createVariable(name, 'd', (dim,))[:] = vals
        # M3D-C1 multiplies presf [Pa] by mu0 for B0=1 T.
        nc.createVariable('presf', 'd', ('radius',))[:] = (
            PA-2*DELTA*np.linspace(0, 1, ns))/(4e-7*np.pi)
        for name, data in arrays.items():
            dim = 'mn_mode_nyq' if name.startswith('bsup') else 'mn_mode'
            nc.createVariable(name, 'd', ('radius', dim))[:] = data
        nc.description = 'Exact Landreman family 1, analytic container; NOT VMEC output'


def make_heat(path):
    R = np.linspace(0.55, 1.4, 171)
    Z = np.linspace(-0.35, 0.35, 141)
    phis = 2*np.pi*np.arange(64)/64
    rr, zz = np.meshgrid(R, Z, indexing='ij')
    with open(path, 'w') as f:
        f.write(f'{len(R)} {len(Z)} {len(phis)}\n')
        f.write(f'{R[0]} {R[1]-R[0]} {Z[0]} {Z[1]-Z[0]} {2*np.pi}\n')
        for phi in phis:
            x = xyz(rr, zz, phi)
            s = x[..., 0]**2/(1+EPS)+x[..., 1]**2/(1-EPS)
            valid = s*(2-s)-4*zz**2 > 0.03
            q = np.zeros_like(rr)
            # The excluded rectangular corners are outside the flux domain.
            # They must never be sampled by plasma quadrature.
            q[valid] = source(x[valid])
            np.savetxt(f, q.T, fmt='%.15e')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('case', type=Path)
    args = p.parse_args()
    args.case.mkdir(parents=True, exist_ok=True)
    make_wout(args.case/'vmec_out.nc')
    make_heat(args.case/'profile_heatsource_3d')
    points = []
    for s in (0.02, 0.1, 0.4, 0.8, 1.0):
        for theta, phi in zip(np.linspace(.17, 6, 7), np.linspace(.13, 5.8, 7)):
            R, Z = surface(s, theta, phi)
            B = cylinder_B(R, Z, phi)
            Q = source(xyz(R, Z, phi))
            points.append([s, theta, phi, R, Z, *B, Q])
    np.savetxt(args.case/'oracle.dat', points, fmt='%.16e')
    info = dict(eps=EPS, pa=PA, delta=DELTA, chi_perp=CHI, gamma=GAMMA,
                references=references(), domain='exact psi=delta wall, not NN2 disk',
                nplanes=16, ratios=[1, 1000], final_time=1500)
    (args.case/'case.json').write_text(json.dumps(info, indent=2)+'\n')
    print(json.dumps(info, indent=2))


if __name__ == '__main__':
    main()

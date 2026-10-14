"""Family 1 in mu0=1 units; the same closed B/J/p as NN2's Landreman test."""
import numpy as np

EPS = 0.02
PA = 0.25
DELTA = 0.09
CHI = 1e-3
GAMMA = 5 / 3


def bj(x, eps=EPS):
    x = np.asarray(x)
    a, b = np.sqrt(1 + eps), np.sqrt(1 - eps)
    xx, yy, z = x[..., 0] / a, x[..., 1] / b, x[..., 2]
    s = xx**2 + yy**2
    f = np.sqrt(s * (2 - s) - 4 * z**2)
    d = xx**2 - yy**2
    B = np.stack([a * (2*z*xx - f*yy)/s,
                  b * (2*z*yy + f*xx)/s, 1-s], axis=-1)
    J = np.stack([-2*yy*(s+1-eps)/(b*s) + 4*b*xx*z/(f*s),
                  2*xx*(s+1+eps)/(a*s) + 4*a*yy*z/(f*s),
                  -2*(s**3-s**2-eps*s*d+4*eps*z**2*d
                      -4*f*xx*yy*eps*z)/(f*a*b*s**2)], axis=-1)
    return B, J


def pressure(x, eps=EPS):
    x = np.asarray(x)
    B, _ = bj(x, eps)
    return PA - (x[..., 0]**2 + x[..., 1]**2 + 4*x[..., 2]**2
                 + np.sum(B*B, axis=-1) - 2 + eps**2)/2


def source(x, eps=EPS):
    """Q=-chi div(J cross B); diffusion and Q share Gamma-1 in M3D-C1."""
    x = np.asarray(x)
    div = np.zeros(x.shape[:-1])
    for j in range(3):
        xc = x.astype(complex)
        xc[..., j] += 1e-30j
        B, J = bj(xc, eps)
        div += np.cross(J, B)[..., j].imag / 1e-30
    return -CHI * div


def position(u, v, zeta):
    q2 = u*u + v*v
    L = np.sqrt((1 + np.sqrt(1-4*q2))/2)
    c, s = np.cos(zeta), np.sin(zeta)
    return (np.sqrt(1+EPS)*(L*c+(u*c+v*s)/L),
            np.sqrt(1-EPS)*(L*s+(v*c-u*s)/L),
            v*np.cos(2*zeta)-u*np.sin(2*zeta))


def surface(s, theta, phi):
    s, theta, phi = np.broadcast_arrays(s, theta, phi)
    # Counterclockwise meridian theta, as in the existing iter_tc24 Uniform.
    u = -EPS/2 + np.sqrt(s*DELTA)*np.cos(theta)
    v = -np.sqrt(s*DELTA)*np.sin(theta)
    zeta = phi.copy()
    for _ in range(30):
        x, y, _ = position(u, v, zeta)
        xp, yp, _ = position(u, v, zeta+1e-6)
        wrap = lambda q: (q+np.pi) % (2*np.pi)-np.pi
        step = wrap(np.arctan2(y, x)-phi) / (
            wrap(np.arctan2(yp, xp)-np.arctan2(y, x))/1e-6)
        zeta -= step
        if np.max(np.abs(step)) < 1e-14:
            break
    else:
        raise ValueError('surface angle inversion failed')
    x, y, z = position(u, v, zeta)
    return np.hypot(x, y), z


def xyz(R, Z, phi):
    return np.stack([R*np.cos(phi), R*np.sin(phi), Z], axis=-1)


def cylinder_B(R, Z, phi):
    B, _ = bj(xyz(R, Z, phi))
    c, s = np.cos(phi), np.sin(phi)
    return np.stack([c*B[..., 0]+s*B[..., 1],
                     -s*B[..., 0]+c*B[..., 1], B[..., 2]], axis=-1)


def references():
    volume = 2*np.pi**2*np.sqrt(1-EPS**2)*DELTA
    xr, wr = np.polynomial.legendre.leggauss(32)
    radius = np.sqrt(DELTA)*(xr+1)/2
    angle = 2*np.pi*np.arange(64)/64
    r, theta, zeta = np.meshgrid(radius, angle, angle, indexing='ij')
    x = np.stack(position(-EPS/2+r*np.cos(theta), r*np.sin(theta), zeta), axis=-1)
    weights = (wr[:, None, None]*np.sqrt(DELTA)/2*r
               *np.sqrt(1-EPS**2)*(2*np.pi/64)**2)
    return dict(volume=volume, pressure_integral=volume*(PA-DELTA),
                magnetic_energy=volume*(1-EPS**2/2+DELTA)/2,
                wall_pressure=PA-2*DELTA,
                power_injected=float(np.sum(weights*source(x))))

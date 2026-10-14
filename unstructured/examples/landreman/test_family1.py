import unittest
import numpy as np
from family1 import bj, pressure, source, surface, xyz, CHI, PA, DELTA, references


class Family1Physics(unittest.TestCase):
    def test_positive_meridian_jacobian_and_volume(self):
        # Integrate the signed cylindrical measure, independently of the
        # analytic volume formula. M3D-C1 does not take abs(J) in assembly.
        nodes, weights = np.polynomial.legendre.leggauss(20)
        s, theta, phi = np.meshgrid((nodes+1)/2,
                                   2*np.pi*np.arange(64)/64,
                                   2*np.pi*np.arange(32)/32, indexing='ij')
        h = 1e-6
        rp, zp = surface(s+h, theta, phi)
        rm, zm = surface(s-h, theta, phi)
        rs, zs = (rp-rm)/(2*h), (zp-zm)/(2*h)
        rp, zp = surface(s, theta+h, phi)
        rm, zm = surface(s, theta-h, phi)
        rt, zt = (rp-rm)/(2*h), (zp-zm)/(2*h)
        jacobian = rs*zt-rt*zs
        self.assertGreater(float(np.min(jacobian)), 0)
        r, _ = surface(s, theta, phi)
        volume = np.sum(r*jacobian*weights[:, None, None]/2) * (
            2*np.pi/64)*(2*np.pi/32)
        self.assertAlmostEqual(volume/references()['volume'], 1, places=7)

    def test_axisymmetric_source(self):
        x = np.array([[0.8, 0.2, 0.1], [1.1, 0.1, -0.12]])
        np.testing.assert_allclose(source(x, eps=0),
                                   8*CHI*np.sum(x[:, :2]**2, axis=1), rtol=1e-13)

    def test_force_balance_and_heat_source(self):
        phi = np.array([0.7, 1.2, 2.5])
        R, Z = surface(np.array([0.1, 0.4, 0.8]),
                       np.array([0.2, 1.3, 3.1]), phi)
        x = xyz(R, Z, phi)
        h = 3e-4
        grad = np.zeros_like(x)
        lap = np.zeros(3)
        curl_jac = np.zeros((3, 3, 3))
        for i in range(3):
            e = np.zeros(3)
            e[i] = h
            f0 = pressure(x)
            fp, fm = pressure(x+e), pressure(x-e)
            fpp, fmm = pressure(x+2*e), pressure(x-2*e)
            grad[:, i] = (-fpp+8*fp-8*fm+fmm)/(12*h)
            lap += (-fpp+16*fp-30*f0+16*fm-fmm)/(12*h*h)
            curl_jac[:, :, i] = (-bj(x+2*e)[0]+8*bj(x+e)[0]
                                 -8*bj(x-e)[0]+bj(x-2*e)[0])/(12*h)
        B, J = bj(x)
        curl = np.stack([curl_jac[:, 2, 1]-curl_jac[:, 1, 2],
                         curl_jac[:, 0, 2]-curl_jac[:, 2, 0],
                         curl_jac[:, 1, 0]-curl_jac[:, 0, 1]], axis=-1)
        np.testing.assert_allclose(J, curl, rtol=2e-8, atol=2e-9)
        np.testing.assert_allclose(np.cross(J, B), grad, rtol=2e-8, atol=2e-9)
        np.testing.assert_allclose(source(x), -CHI*lap, rtol=2e-6, atol=1e-10)
        np.testing.assert_allclose(np.sum(B*grad, axis=-1), 0, atol=1e-9)

    def test_surface_pressure(self):
        s = np.array([0, 0.2, 0.7, 1.0])
        phi = np.array([0.3, 0.5, 1.3, 2.1])
        R, Z = surface(s, np.array([0.1, 2, 4, 6]), phi)
        np.testing.assert_allclose(pressure(xyz(R, Z, phi)), PA-2*DELTA*s,
                                   atol=2e-14)


if __name__ == '__main__':
    unittest.main()

import unittest
import numpy as np
from analyze import assess


class VerdictBehaviour(unittest.TestCase):
    def signals(self):
        t = np.arange(0, 1501, 5, dtype=float)
        return dict(time=t, E_P=np.full_like(t, 3.), E_MP=np.full_like(t, 2.),
                    E_MT=np.full_like(t, 1.), E_KP=np.zeros_like(t),
                    E_KT=np.zeros_like(t), E_K3=np.zeros_like(t),
                    volume=np.ones_like(t), power_injected=np.full_like(t, .2))

    def run_verdict(self, data, source=True):
        return assess(data, dict(volume=1, pressure_integral=2,
                                 magnetic_energy=3, power_injected=.2), 5/3, source)['verdict']

    def test_steady_and_decaying_oracles(self):
        s = self.signals()
        self.assertEqual(self.run_verdict(s), 'PASS')
        s['E_P'] *= 1-.2*(1-np.exp(-s['time']/100))
        self.assertEqual(self.run_verdict(s), 'FAIL')
        s['power_injected'][:] = 0
        self.assertEqual(self.run_verdict(s, False), 'PASS')

    def test_wrong_source_and_truncated_run(self):
        s = self.signals()
        s['power_injected'] *= 1.5  # erroneous Gamma-1 conversion
        self.assertEqual(self.run_verdict(s), 'FAIL')
        s = {k: v[:-1] for k, v in self.signals().items()}
        self.assertEqual(self.run_verdict(s), 'INVALID')


if __name__ == '__main__':
    unittest.main()

import unittest
import numpy as np
import tomography as t


class Tests(unittest.TestCase):
    def test_design(self):
        np.testing.assert_allclose(t.P.sum(axis=1),np.tile(np.eye(3),(4,1,1)),atol=1e-12)
        self.assertEqual(np.linalg.matrix_rank(t.P.reshape(12,9)),9)
        for i in range(4):
            for j in range(i):
                np.testing.assert_allclose(np.einsum('kab,lba->kl',t.P[i],t.P[j]),1/3)

    def test_exact_inverse(self):
        rng = np.random.default_rng(7)
        for e in [0,.08,.3]:
            a = rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
            rho = a @ a.conj().T
            rho /= np.trace(rho)
            np.testing.assert_allclose(t.inverse(t.probabilities(rho,e),e),rho,atol=1e-12)

    def test_projection(self):
        a = t.physical(np.diag([.9,.3,-.2]))
        np.testing.assert_allclose(a,np.diag([.8,.2,0]),atol=1e-12)
        np.testing.assert_allclose(t.physical(a),a)

    def test_bad_data(self):
        with self.assertRaises(ValueError):
            t.channel(2/3)
        with self.assertRaises(ValueError):
            t.inverse(np.zeros((4,3)))

    def test_distance(self):
        self.assertAlmostEqual(t.distance(t.P[0,0],t.P[0,1]),1)
        self.assertAlmostEqual(t.distance(t.target(),t.target()),0)

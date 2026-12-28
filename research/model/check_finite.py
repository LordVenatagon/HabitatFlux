import unittest
import numpy as np
from finite_modes import Layer,CASES,onset,matrix,NU,ALPHA,D,parcel,T,P,h,ratio
from saturated import S,DS,CL,state,jacobian,transport,operator
from habitat import CP_DA,CP_V,H_FG_0


class Checks(unittest.TestCase):
    def test_threshold(self):
        for case,terms in CASES.items():
            mode,limit = onset(*terms)
            self.assertEqual(case,mode)
            self.assertTrue(np.isinf(onset(*terms,ALPHA)[1]))
            for factor in (.99,1.01):
                lam = Layer(case,limit*factor,18).lam
                self.assertEqual(lam.real>0,factor>1)
                self.assertEqual(abs(lam.imag)>1e-6,case=='wave')
            for m in range(1,8):
                for n in range(1,8):
                    k2 = (m*m+n*n)*(np.pi/limit)**2
                    a = matrix(*terms,NU,ALPHA,D,k2,m*m/(m*m+n*n))
                    self.assertLessEqual(np.linalg.eigvals(a).real.max(),1e-10)

    def test_growth(self):
        for case,H in [('wave',.30),('steady',.15)]:
            b = Layer(case,H,18)
            y = b.initial(1e-9)
            old = b.norm(y)[0]
            for _ in range(40):
                y = b.advance(y,.5)
            self.assertAlmostEqual(np.log(b.norm(y)[0]/old)/20,b.lam.real,places=10)
            u,w = b.velocity(y)
            self.assertLess(abs(b.dx*u+b.dz*w).max(),1e-12)
            self.assertLess(abs(np.fft.ifft2(y)[:,:,[0,9]]).max(),1e-13)

    def test_phase_balance(self):
        t,w,l,r = parcel(T,S+.001)
        self.assertAlmostEqual(w+l,S+.001)
        self.assertAlmostEqual(w,ratio(t,1,P))
        self.assertAlmostEqual(h(t,w)+CL*t*l,h(T,S+.001),places=7)
        self.assertGreater(t,T)

    def test_tangent(self):
        q = S+.001
        deriv = np.column_stack([(state(T+dt,q+dq)-state(T-dt,q-dq))/(2*(dt+dq))
                                 for dt,dq in [(1e-4,0),(0,1e-7)]])
        np.testing.assert_allclose(deriv,jacobian(.001),rtol=1e-7)
        with self.assertRaises(ValueError):
            state(T,S)

    def test_flux_identity(self):
        for dl in (0.,1e-6,D):
            mass = np.array([[*jacobian(.001)[1]],[0,1]])
            heat = ALPHA*(CP_DA+CP_V*S+CL*.001)
            flux = [[heat+(H_FG_0+CP_V*T)*D*DS-CL*T*dl*DS,CL*T*dl],
                    [(D-dl)*DS,dl]]
            np.testing.assert_allclose(mass@transport(.001,dl),flux,atol=1e-14)
            for case,H in [('wave',.30),('steady',.15)]:
                ev = np.linalg.eigvals(operator(case,H,.001,dl))
                self.assertEqual(ev.real.max()>0,case=='steady')


if __name__=='__main__':
    unittest.main()

"""Independent controls for exact_ratio.py. Run with python -I -B test_exact.py."""
from fractions import Fraction as F
from pathlib import Path
import importlib.util
import unittest

spec = importlib.util.spec_from_file_location("exact_ratio",Path(__file__).with_name("exact_ratio.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

class Verify(unittest.TestCase):
    def test_integer_four(self):
        # Direct finite products. At order 4 the derivative has one extra term.
        for c in (F(0), F(1,8), F(1,4), F(1,2), F(1)):
            z = 1+6*c+6*c*c+c**3
            a = F(7,2)*c+F(17,2)*c*c+F(35,12)*c**3+c**4/20
            for (low,high),expected in zip(m.moment_bound(F(4),c,16),(z,a)):
                self.assertLessEqual(low, expected)
                self.assertLessEqual(expected, high)
                self.assertLess(high-low, F(1,10**41))
    def test_analytic_profile_at_four(self):
        # c=1, t=0. The hypergeometric formula gives G'=0 and G''=1/49.
        c=F(1)
        z,a=F(14),F(7,2)+F(17,2)+F(35,12)+F(1,20)
        u=F(6+12+3)
        v=F(7,2)+F(17)+F(35,4)+F(1,5)
        w=F(6+24+9)
        x=F(7,2)+F(34)+F(105,4)+F(4,5)
        f,g,z2,z3=m.numerator(z,a,u,v,w,x,F(4),c)
        self.assertEqual(f/z2,0)
        self.assertEqual(4*g/z3,F(1,49))
        # Omitting the fourth coefficient in the derivative must break this.
        bad=m.numerator(z,a-F(1,20),u,v-F(1,5),w,x-F(4,5),F(4),c)
        self.assertNotEqual(bad[0],0)
    def test_sign_and_log(self):
        # exp(0)=1. An independent short sum and geometric bound enclose log(2).
        self.assertEqual(m.log_bounds(F(1)),(0,0))
        lo,hi=m.log_bounds(F(2))
        self.assertGreater(lo,F("0.6931471805599453094172321214581765680755"))
        self.assertLess(hi,F("0.6931471805599453094172321214581765680756"))
        self.assertGreater(m.ratio_defect(F(4),32)[0],F(3,1000))
        self.assertLess(m.ratio_defect(F(21,5),128)[1],F(-1,10000))
    def test_bernstein_transform(self):
        poly = 5*m.p - 3*m.c + 7
        self.assertEqual(m.lower_bound(poly,1,2,8,1),5*F(37,10)-F(3,4)+7)
        self.assertEqual(m.lower_bound(-poly,1,2,8,1),-5*F(21,5)+F(3,8)-7)
        self.assertEqual(m.lower_bound((m.p-4)*(m.p-4),1,1,4,1),F(-6,100))
        self.assertLess(m.lower_bound(m.c*4-1,0,1,2,1),0)
    def test_reject_inadequate_input(self):
        for n,order,ratio in [(11,4,1),(15,3,1),(15,4,-1),(15,5,0),(15,4,2)]:
            with self.assertRaises(ArithmeticError):
                m.moment_bound(F(order),F(ratio),n)
        with self.assertRaises(ArithmeticError):
            m.log_bounds(F(3))
    def test_extended_bracket(self):
        # Independent check of the balanced companion's 30-place bracket.
        p=F("4.188812110056125841991849652147")
        low,high=m.ratio_defect(p,20000)
        left,right=m.ratio_defect(p+F(1,10**30),20000)
        self.assertGreater(2*low*10**33,F("6.97169"))
        self.assertLess(2*high*10**33,F("6.97170"))
        self.assertGreater(2*left*10**33,F("-31.03438"))
        self.assertLess(2*right*10**33,F("-31.03437"))
    def test_second_cutoff(self):
        self.assertGreater(min(m.polynomial_bounds(14)),1)
        for order, is_positive in [("4.188812110056",True),("4.188812110057",False)]:
            lo,hi=m.ratio_defect(F(order),384)
            self.assertTrue(lo>0 if is_positive else hi<0)
            self.assertLess(hi-lo,F(1,10**22))

if __name__=="__main__":
    unittest.main(verbosity=2)

"""Numerical regression tests for the equivalence screen."""
import unittest
import random
from decimal import Decimal as D, localcontext
from ldbound.decision import decide
from ldbound.screen import Profile, marginal_floor
from ldbound._student import critical_decimal


class Precision(unittest.TestCase):
    def test_false_advance(self):
        # Independent 85-digit inversion, joint df 5,499,999.
        m=D('1.95996459404087539327228')
        M=D('1.96983853358024991624866')
        for scale in map(D, ('0.001','1','1e5')):
            variants=[dict(id=k,beta=0,se=scale) for k in ('a','b')]
            for d,state in [(m-D('.000001'),'X'),(m,'F'),(m+D('.000001'),'Q'),
                            (M-D('.000001'),'Q'),(M,'F'),(M+D('.000001'),'A')]:
                obj=decide(dict(pair='large',model='common_ols',df=5500000,alpha='.05',
                                bounds=['-.1','.1'],variants=variants,margin=d*scale))
                self.assertEqual([v['state'] for v in obj['directions']],[state]*2)
                self.assertEqual(obj['requests'],None if state=='F' else int(state=='Q'))
        obj=decide(dict(pair='large',model='common_ols',df=5500000,alpha='.05',
                        bounds=[-.1,.1],variants=[dict(id=k,beta=0,se=1) for k in 'xy'],
                        margin='1.969838532'))
        self.assertEqual(obj['requests'],1)
        self.assertEqual(obj['ask_for'],['x','y'])
        self.assertAlmostEqual(obj['directions'][0]['sup_d'],float(M),14)

    def test_reversal(self):
        rows=[dict(id='x',beta=.01,se=1),dict(id='y',beta=-.04,se=.4)]
        def result(v):
            r=decide(dict(pair='asym',model='common_ols',df=10000000,alpha='1e-12',
                          variants=v,bounds=[-.5,.3],margin='7.5'))
            return {x['target']:x for x in r['directions']}
        self.assertEqual(result(rows),result(rows[::-1]))

    def test_cutoffs(self):
        self.assertLess(abs(critical_decimal('.05',5499999)-D('1.9599644158622678')),D('1e-15'))
        for df in (1,2,629,9999999):
            t=[critical_decimal(a,df) for a in ('1e-12','.001','.05','.999999999999')]
            self.assertTrue(all(a>b>0 for a,b in zip(t,t[1:])))

    def test_closed_form(self):
        rng=random.Random(12063)
        with localcontext() as ctx:
            ctx.prec=50
            for i in range(120):
                n=(2,10,630,10000000)[i%4]
                alpha=('.05','.001','.9')[(i//4)%3]
                bt,bo=[D(rng.randrange(-900,901))/100 for j in range(2)]
                if i%9==0: bo=D(0)
                if i%7==0: bt=D(0)
                x=(bt,D('.7'),bo,D('.04'),n,alpha)
                p=Profile(*x)
                floor=marginal_floor(*x)
                old=p.s*min(1,p.tau)*(1-p.b*p.b).sqrt()
                self.assertLessEqual(old,floor+D('1e-35'))
                self.assertLessEqual(floor,p.m+D('1e-35'))
                for j in range(-49,50):
                    r=p.center+p.w*j/50
                    det=(1-p.b*p.b)*(1-r*r)-(p.a-r*p.b)**2
                    actual=p.s*(abs(p.a-r*p.b)+p.tau*det.sqrt())/(1-r*r)
                    self.assertLessEqual(floor,actual+D('1e-35'))

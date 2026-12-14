"""Run from package folder with python -m unittest discover -s tests."""
import json
import math
from pathlib import Path
import unittest
import tempfile
import subprocess
import sys
from ldbound.decision import decide
from ldbound.screen import Profile
from ldbound._student import critical


def example(name='bounds'):
    return json.loads((Path(__file__).resolve().parents[1]/'examples'/(name+'.json')).read_text())[0]


class ScreenTests(unittest.TestCase):
    def test_323(self):
        for file,states in [('marginals',('XX','QQ')),('bounds',('XX','AQ'))]:
            for margin,state in zip([.25,.5],states):
                obj=decide(dict(example(file),margin=margin))
                self.assertEqual(''.join(v['state'] for v in obj['directions']),state)
                self.assertEqual(obj['requests'],int('Q' in state))
        self.assertEqual(obj['ask_for'],['72'])
        z=obj['directions'][1]['support'][0]
        self.assertAlmostEqual(z['lo'],-.1786212464319784,places=10)
        self.assertAlmostEqual(z['hi'],.1107421091037228,places=10)
        self.assertFalse(z['include_lo'] or z['include_hi'])
        self.assertEqual(decide(dict(example(),margin=.47))['requests'],0)

    def test_incompatible(self):
        for change in (dict(df=1),dict(bounds=[.9,.1]),dict(model='mixed'),
                       dict(alpha=0),dict(margin=-1),dict(matched_r=.01)):
            with self.assertRaises(ValueError):
                decide(dict(example(),**change))
        x=example()
        x['variants'][0]['se']=0
        with self.assertRaises(ValueError):
            decide(x)

    def test_tie_and_contact(self):
        p=Profile(0,1,0,1,98,.025)
        self.assertFalse(p.M_at)
        self.assertTrue(p.M.is_infinite())
        self.assertEqual(p.support(p.m)[0],'F')
        self.assertEqual(p.support(5)[0],'Q')
        self.assertEqual(Profile(1,.2,2,.4,50,.05,-.5,.4).right,True)
        self.assertAlmostEqual(critical(.025,97),2.277,places=3)

    def test_shared_design(self):
        variants=[dict(id=k,beta=b,se=e,counts=c,u=[0]) for k,b,e,c in
                  [('A',2/3,math.sqrt((1/.09-(2/3)**2)/98),[90,10,0]),
                   ('B',.2,math.sqrt((1/.25-.2**2)/98),[50,50,0])]]
        rec=dict(variants=variants,model='common_ols',pair='toy',df=98,alpha=.025,margin=0,claim='above')
        z=decide(rec)
        self.assertEqual(z['information'],'LU')
        j=z['directions'][0]['support']
        self.assertEqual(len(j),1)
        self.assertTrue(j[0]['include_lo'])
        self.assertLess(-3/15,j[0]['hi'])
        self.assertLess(j[0]['hi'],-2/15)
        variants[1]['counts']=[49,50,0]
        with self.assertRaises(ValueError):
            decide(rec)

    def test_intervals(self):
        # Check a previously unlisted design against direct evaluation on a grid.
        v=[dict(id='A',beta=-.21,se=.084),dict(id='B',beta=.36,se=.091)]
        for claim,margin in [('above',.05),('below',0),('equivalence',.45)]:
            z=decide(dict(pair='new',variants=v,model='common_ols',df=128,alpha=.025,
                          claim=claim,margin=margin,bounds=[-.8,.7]))
            for i,item in enumerate(z['directions']):
                r1,r2=v[i],v[1-i]
                s1,s2=[math.hypot(r['beta'],math.sqrt(128)*r['se']) for r in [r1,r2]]
                a,b=r1['beta']/s1,r2['beta']/s2
                for k in range(-799,700):
                    r=k/1000
                    det=1-r*r-a*a-b*b+2*a*b*r
                    if det<=0: continue
                    beta=s1*(a-r*b)/(1-r*r)
                    width=critical(.025,127)*s1*math.sqrt(det/127)/(1-r*r)
                    truth={'above':beta-width>margin,'below':beta+width< -margin,
                           'equivalence':abs(beta)+width<margin}[claim]
                    self.assertEqual(truth,any(u['lo']<r<u['hi'] for u in item['support']))

    def test_review_exit(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'invalid.json'
            bad=example()
            bad['variants'][0]['se']=-1
            path.write_text(json.dumps([bad]))
            p=subprocess.run([sys.executable,'-m','ldbound','screen','-i',str(path)],
                             capture_output=True,text=True)
            self.assertEqual(p.returncode,2)
            self.assertEqual(json.loads(p.stdout)['review_pairs'],['323'])

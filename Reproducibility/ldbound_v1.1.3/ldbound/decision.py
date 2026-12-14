"""Public, file-independent interface for a specified OLS claim."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import json
from .screen import Profile, number


def _outer(rows,df):
    if not any("counts" in row or "u" in row for row in rows):
        return "L0", -1, 1
    if not all("counts" in r and "u" in r for r in rows):
        raise ValueError("Provide counts and projections for both variants, or omit both.")
    def moments(row):
        counts=row["counts"]
        if len(counts)!=3 or any(type(x)!=int or x<0 for x in counts) or sum(counts)==0:
            raise ValueError("Use nonnegative integer counts in dosage order 0,1,2.")
        n=sum(counts)
        u=[number(x) for x in row["u"]]
        if len(u)<1 or n-len(u)-1!=df:
            raise ValueError("Counts, projection dimension and marginal df disagree.")
        mu=D(counts[1]+2*counts[2])/n
        raw=D(counts[1]+4*counts[2])/n-mu**2
        residual=raw-sum(x*x for x in u)
        if residual<=0 or (len(u)==1 and u[0]!=0):
            raise ValueError("Incompatible projection or nonpositive residual variance.")
        vy=residual*(number(row["beta"])**2+df*number(row["se"])**2)
        return n,u,mu,residual,vy
    n,u,m,v,y=moments(rows[0])
    n2,w,m2,v2,y2=moments(rows[1])
    if n!=n2 or abs(y-y2)>D("1e-10")*max(y,y2):
        raise ValueError("Both inputs must imply the same sample size and residual trait variance.")
    adjustment=sum(a*b for a,b in zip(u,w))
    def bound(order):
        first=rows[0]["counts"][:]
        second=rows[1]["counts"][:]
        product=0
        for i in range(3):
            for j in order:
                take=min(first[i],second[j])
                product+=take*i*j
                first[i]-=take
                second[j]-=take
        return (D(product)/n-m*m2-adjustment)/(v*v2).sqrt()
    return "LU",max(-1,bound((2,1,0))),min(1,bound((0,1,2)))


def _f(x):
    return float(x) if x.is_finite() else None


def decide(record):
    """One record is one unique fixed pair. A shared numerical r can serve both targets."""
    with localcontext() as ctx:
        ctx.prec=50
        if not isinstance(record.get("pair"),str) or not record["pair"].strip():
            raise ValueError("Provide a nonempty string pair ID.")
        if record.get('model')!='common_ols':
            raise ValueError("Confirm common-sample, common-covariate OLS and ordinary model SEs.")
        if set(record)-set("pair variants model df alpha margin claim bounds".split()):
            raise ValueError("Unknown record field. Do not supply matched outcomes.")
        rows=record['variants']
        if not isinstance(rows,list) or len(rows)!=2 or any(not isinstance(r,dict) or set(r)-{'id','beta','se','u','counts'} for r in rows):
            raise ValueError("Supply two variants with id, beta and se, optionally counts and u.")
        if not all(isinstance(r['id'],str) and r['id'].strip() for r in rows) or rows[0]['id']==rows[1]['id']:
            raise ValueError("Use two distinct nonempty variant IDs.")
        df=number(record['df'])
        alpha=number(record['alpha'])
        delta=number(record['margin'])
        claim=record.get('claim','equivalence')
        if claim not in ('equivalence','above','below') or delta<0 or (claim=='equivalence' and delta==0):
            raise ValueError("Use equivalence with positive margin or above/below with nonnegative margin.")
        layer,l,h=_outer(rows,df)
        if 'bounds' in record:
            if not isinstance(record['bounds'],list) or len(record['bounds'])!=2:
                raise ValueError('Use a two-element bounds array.')
            if layer!='L0':
                raise ValueError("Do not mix supplied bounds with projection data.")
            l,h=map(number,record['bounds'])
            layer='supplied'
        answers=[]
        for target,other in (rows,rows[::-1]):
            p=Profile(target['beta'],target['se'],other['beta'],other['se'],df,alpha,l,h,
                      {'equivalence':0,'above':1,'below':-1}[claim])
            state,support=p.support(delta if claim=='equivalence' else -delta)
            intervals=[dict(lo=float(x),hi=float(y),include_lo=a,include_hi=b) for x,y,a,b in support]
            result=dict(target=target['id'],state=state,support=intervals,
                        action={'X':'No regular value in the outer range establishes this claim.',
                                'A':'Claim supported throughout the regular range.',
                                'Q':'Ask whether the adjusted correlation belongs to the support set.',
                                'F':'Numerical contact. Check precision or request the direct fit.'}[state])
            if claim=='equivalence':
                result.update(inf_d=_f(p.m),sup_d=_f(p.M),sup_attained=p.M_at)
            answers.append(result)
        targets=[r['target'] for r in answers if r['state']=='Q']
        review=any(r['state']=='F' for r in answers)
        return dict(pair=record['pair'],claim=claim,margin=float(delta),alpha=float(alpha),df=int(df),
                    information=layer,regular_domain=dict(lo=float(p.lo),hi=float(p.hi),
                    include_lo=p.left,include_hi=p.right),directions=answers,
                    ask_for=targets,requests=None if review else int(bool(targets)),review=review)


def run(args):
    src=Path(args.input)
    if args.output and Path(args.output).resolve()==src.resolve():
        raise ValueError("Output must differ from the input.")
    items=json.loads(src.read_text(encoding='utf-8-sig'),parse_float=D)
    if not isinstance(items,list) or not items:
        raise ValueError("Input must be a nonempty JSON array.")
    seen=set()
    out=[]
    for obj in items:
        pair=obj.get("pair") if isinstance(obj,dict) else None
        if not isinstance(pair,str) or not pair.strip() or pair in seen:
            raise ValueError("Use one row per pair with a unique string pair ID.")
        seen.add(pair)
        try:
            out.append(decide(obj))
        except (ValueError,TypeError,ArithmeticError,KeyError) as exc:
            out.append(dict(pair=pair,review=True,requests=None,error=str(exc)))
    obj=dict(pairs=out,request_pairs=[r['pair'] for r in out if r['requests']==1],
             review_pairs=[r['pair'] for r in out if r['review']])
    text=json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2)
    if args.output:
        Path(args.output).write_text(text+'\n',encoding='utf8')
    else:
        print(text)
    if obj['review_pairs']:
        raise SystemExit(2)


def command(args):
    try:
        run(args)
    except (OSError,ValueError) as e:
        raise SystemExit('Cannot screen input: '+str(e))

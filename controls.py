"""Rejection and invariance checks. Run with assertions enabled."""
from pathlib import Path
import json
import mpmath as mp
from flint import arb,ctx
import verify as v
from compare import bounds,refutes,average,Q,dist2


def bad(action):
    try:
        action()
    except (ValueError,AssertionError):
        return
    raise AssertionError('accepted a bad control')


def main():
    s=json.loads(Path('sample.json').read_text())
    a,l,u=bounds(s)
    assert l>0 and not refutes(s)
    rect=s['vertices']
    for update in (dict(vertices=rect[::-1]),dict(vertices=rect+[rect[-1]]),
                   dict(vertices=[rect[i] for i in (0,2,1,3)]),dict(mesh=True),
                   dict(k='0'),dict(mesh=0),dict(disk=[]),dict(bits=10),
                   dict(plate=[['0','4','0','1/10000','1']]),
                   dict(disk=[['0','1','0','0','1']]),
                   dict(disk=[['0','1/4','0','1/4','-1']])):
        bad(lambda:bounds(dict(s,**update)))
    print('eleven input corruptions rejected and false reversal not certified')
    outside=dict(s,disk=[['0','1','0','1','1']])
    _,L,U=bounds(outside)
    assert L<0 and U>0
    print('one-sided handling of external disk charges checked')
    # Simultaneous dilation by 3, inverse dilation of k and changed total trial mass.
    t={**s,'k':'1/60','bits':192,
       'vertices':[[str(3*Q(x)) for x in p] for p in rect]}
    for key in ('plate','disk'):
        t[key]=[[str(3*Q(x)) for x in s[key][0][:4]]+['7']]
    b,L,U=bounds(t)
    assert abs(a-b)<arb('1e-30') and abs(l-L)<arb('1e-30') and abs(u-U)<arb('1e-30')
    print('rescaling and charge mass invariance within 1e-30')
    bad(lambda:v.verify(v.cutoffs[:-1]))
    bad(lambda:v.verify([(140,13)]+v.cutoffs[1:]))
    bad(lambda:v.verify([(140,15),(130,15)]+v.cutoffs[2:]))
    bad(lambda:v.verify([(2200,220)]))
    bad(lambda:v.verify(threshold=arb('0.2'),quiet=True))
    bad(lambda:v.trial(23))
    print('six invalid or insufficient numerical proofs rejected')
    # Integrate a symmetric rectangle at its singular center via polar sectors.
    mp.mp.dps=65
    for B in [1,3,100]:
        x=mp.atan2(1,B)
        near=mp.quad(lambda a:B/mp.cos(a),[0,x])
        far=mp.quad(lambda a:1/mp.sin(a),[x,mp.pi/2])
        exact=average(tuple(map(Q,[-B,B,-1,1])),Q(0),Q(0))
        assert abs(exact-arb(str((near+far)/B)))<arb('1e-29')
    print('three singular Coulomb averages by polar sectors')
    # Validate projection moment coefficients by the distance density of a projected chord.
    for i,value in enumerate(v.trial()):
        m=mp.quad(lambda x:x**i*mp.acosh(2/x)/2,[0,1,2])/mp.factorial(i)
        assert abs(value-arb(str(m)))<arb('1e-29')
    print('all 25 moment coefficients by direct integration')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    main()

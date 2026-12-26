"""Strict derivative gap for thin convex plates. Run with assertions enabled."""
from math import factorial
from flint import arb, ctx

ctx.prec = 112
pi = arb.pi()
cutoffs = [(140,15),(240,30),(305,50),(360,70),(410,100),
           (450,135),(485,180),(530,240),(1000,360),(2200,580)]


def trial(n=24):
    # Moments of distance between projections of two uniform sphere points.
    assert n >= 2 and n % 2 == 0
    vals = [pi/2, arb(1)]
    integral = [arb(1),pi/4]
    for j in range(1,n):
        if j>1:
            integral.append(integral[-2]*j/(j+1))
        moment = 2**(j+1)*integral[j]/(j+2)
        vals.append(moment/factorial(j+1))
    return vals


def disk(x,y,coeff):
    energy = arb(0)
    for entry in coeff[::-1]:
        energy = entry-x*energy
    assert energy > 0
    m=4/pi
    v=12/pi**2-1
    assert v>0 and v*m*y<1
    lb = 4*pi*((-m*y).exp()+v*m*m*x*x*(-2*y).exp()/2)/energy**2
    if x>0:
        return lb.max(2*pi-4/x)
    return lb


def upper(x,y,d,w,r):
    assert d>w>0 and r>=y
    a=2/(d-w)*((r+2/w)/(r+2/d)).log()
    b=x*((1+2/(y*w))/(1+2/(r*w))).log()
    assert a>0 and (b>0 or b.is_zero())
    if a>b:
        return 4*pi/(a+b)**2
    assert b>0
    return pi/(a*b)


def verify(schedule=cutoffs, ns=25, denominator=1000, threshold=None, quiet=False):
    if threshold is None:
        threshold=arb(1)/20
    assert type(ns)==int and ns>=1 and denominator==1000
    assert all(type(t)==int and type(r)==int for t,r in schedule)
    assert schedule[-1][0]==2200
    assert pi<arb(315)/100 and pi>arb('2.9')+arb(2)/3/arb('2.9')
    assert pi>3
    assert 4*pi>0
    k=arb(22)/10
    high=2*pi-4/k-2*arb(1)/3-2*pi/k-pi/k**2
    assert high>threshold
    coeff=trial()
    cells=[]
    for j in range(ns):
        dl=arb(29)/10+arb(j)/(4*ns)
        du=arb(29)/10+arb(j+1)/(4*ns)
        cells.append((du,arb(2)/(3*dl)))
    least=arb(100)
    start=0
    for stop,t in schedule:
        assert start<stop<=2200 and 10*t>=stop
        r=arb(t)/100
        local=arb(100)
        for i in range(start,stop):
            x=arb(i)/denominator
            y=arb(i+1)/denominator
            lb=disk(x,y,coeff)
            for d,w in cells:
                gap=lb-upper(x,y,d,w,r)
                assert gap>threshold, (i,d,w,r,gap)
                local=local.min(gap)
        if not quiet:
            print(start,stop,'switch',t,'floor in millionths',int((local*10**6).lower().floor().unique_fmpz()))
        least=least.min(local)
        start=stop
    return least,high


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    print('compact and large-screening margins',*verify())

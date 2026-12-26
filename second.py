"""Second enclosure. Expand at the diameter, integrate projected kernels in reciprocal t."""
from flint import arb,ctx
from math import factorial,comb
ctx.prec=224
P=arb.pi()


def coeffs(n):
    # M_j = E[R^(j-1)], R a projected chord. Use a direct beta product.
    M=[]
    for j in range(n+1):
        m=j-1
        angle=P.sqrt()*((arb(m)+2)/2).gamma()/(2*((arb(m)+3)/2).gamma())
        M.append(2**j*angle/(j+1))
    return [sum(comb(l,j)*2**(l-j)*(-1)**j*M[j] for j in range(l+1))/factorial(l) for l in range(n+1)]


def check():
    n=32
    M=coeffs(n)
    assert all(x>0 for x in M)
    switches=[(135,17),(245,31),(300,48),(361,69),(413,105),(453,140),
              (490,189),(555,243),(985,358),(2200,575)]
    least=arb(100)
    # Interleave a second grid of 4400 intervals, using the
    # diameter-sum bound at each interval's upper endpoint.
    for j in range(4400):
        a=arb(j)/2000
        b=arb(j+1)/2000
        t=next(t for high,t in switches if 2*high>=j+1)
        assert 20*t>j+1
        R=arb(100)/t
        # Uniform Lagrange remainder for exp(-v) at v=0, v=k*(r-2).
        X=(-2*a).exp()*sum(c*a**i for i,c in enumerate(M))
        X+=P/2*(2*a)**(n+1)/factorial(n+1)
        mu=4/P
        vd=192/P**4-16/P**2
        bound=4*P*((-mu*b).exp()+vd*a*a/2*(-2*b).exp())/X**2
        if j:
            bound=bound.max(2*P-4/a)
        for i in range(16):
            left=(P-arb('0.25'))+arb(i)/64
            d=left+arb(1)/64
            w=2/(3*left)
            # For t>r, use effective side lengths d and 2/(3d)
            # by bounding the denominator via D*w_D and D+w_D.
            z=2/(3*d)
            A=2/(d-z)*((2*R+z)*d/((2*R+d)*z)).log()
            B=a*((2+b*w)/(b*(2*R+w))).log()
            assert A>0 and (B>0 or j==0)
            den=4*A*B+(A-B).max(arb(0))**2
            assert den>0
            gap=bound-4*P/den
            assert gap>arb(1)/20,(j,i,gap)
            least=least.min(gap)
    assert P-arb('0.25')<arb('2.9')
    return least


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    print('second grid of 70400 cells, minimum',check())

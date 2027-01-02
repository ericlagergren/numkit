"""Reference beta, Student t and F probabilities from 160-digit mpmath."""

from mpmath import mp


def generate():
    mp.dps = 160
    half = mp.mpf('0.5')
    for law, data in [
        ('beta', [('0.2', '2', '3'), ('0.825', '0.6', '1.75'), ('1e-8','0.75','1.25')]),
        ('t', [('-1.2', '7', '1'), ('2', '1', '1'), ('0.0625','4.5','1'), ('1e10','3','1')]),
        ('f', [('0.05','4','7'), ('2.5','12.25','0.5'), ('1e12','3','4'), ('1e-12','2','1')]),
    ]:
        for xs, ds, es in data:
            x, d, e = map(mp.mpf, (xs, ds, es))
            if law == 'beta':
                pdf = x**(d-1)*(1-x)**(e-1)/mp.beta(d,e)
                cdf = mp.betainc(d,e,0,x,regularized=True)
                sf = mp.betainc(d,e,x,1,regularized=True)
            if law == 't':
                pdf = (1+x*x/d)**(-(d+1)/2)/(mp.sqrt(d)*mp.beta(half,d/2))
                tail = mp.betainc(d/2,half,0,d/(d+x*x),regularized=True)/2
                cdf, sf = (tail,1-tail) if x < 0 else (1-tail,tail)
            if law == 'f':
                pdf = (d/e)**(d/2)*x**(d/2-1)/(1+d*x/e)**((d+e)/2)/mp.beta(d/2,e/2)
                cdf = mp.betainc(d/2,e/2,0,d*x/(d*x+e),regularized=True)
                sf = mp.betainc(e/2,d/2,0,e/(e+d*x),regularized=True)
            assert mp.almosteq(cdf+sf, 1)
            yield law, xs, ds, es, *(mp.nstr(y, 100) for y in (pdf, cdf, sf))


if __name__ == "__main__":
    for row in generate():
        print(*row)

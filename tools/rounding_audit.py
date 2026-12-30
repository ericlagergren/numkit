"""Prove the three input grids in crates/numkit/tests/rounding_audit.rs with exact rational arithmetic."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

def log_interval(q, n=120):
    # ln((q+1)/(q-1)) = 2 atanh(1/q). The next-term ratio is below 1/q^2.
    total = sum(Q(2, (2*k+1)*q**(2*k+1)) for k in range(n))
    tail = Q(2, (2*n+1)*q**(2*n+1)) / (1-Q(1, q*q))
    return total, total+tail

def probability(n=100):
    # Alternating series for 1 - exp(-1/8), with an even number of terms.
    total = sum(Q((-1)**(k+1), 8**k * factorial(k)) for k in range(1, n+1))
    return total, total + Q(1, 8**(n+1)*factorial(n+1))

source = Path(__file__).resolve().parents[1].joinpath('crates/numkit/tests/rounding_audit.rs').read_text()
for name, scale, (lo, hi) in [
    ('ln(5/4)', 2**512, log_interval(9)),
    ('1-exp(-1/8)', 10**110, probability()),
    ('ln(8/7)', 10**110, log_interval(15)),
]:
    m = int(lo*scale)
    assert m < lo*scale < hi*scale < m+1
    assert str(m) in source
    print(name, 'strictly between adjacent grid points, constants match')

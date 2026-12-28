"""Complete beta at z = 1 from Acb in python-flint 0.9."""

from flint import acb, arb, ctx


def boxes():
    yield "0.125", "0.75", "0.25", "0.5"
    yield "0.5", "0.5", "0.5", "0.5"
    yield "0.875", "1.0625", "0.875", "1.125"
    yield "1.125", "1.75", "1.25", "3.5"
    yield "127.5", "200.25", "35.125", "42"
    yield "1.25e-120", "1.5e-100", "999999.25", "1000000"
    yield "0.5", "0.625", "999999", "1000000"
    yield "1000000", "1000000", "1000000", "1000000"
    yield "1.25e-180", "1.25e-180", "1.25e-175", "1.5e-175"
    # A sum extremely close to the stationary point of log gamma.
    yield (
        "0.4616321449683623412626595423257213284681962040064463512959"
        "8840859878644035380181024307499273372559275055679336",
        "0.625",
        "1." + "0" * 111 + "1",
        "1.5",
    )


def bounds(a, b, c, d):
    lo = acb(1).beta_lower(acb(b), acb(d))
    hi = acb(1).beta_lower(acb(a), acb(c))
    assert lo.imag.contains(0) and hi.imag.contains(0)
    assert lo.real > 0 and hi.real > 0
    for f in (lambda x: x, arb.log):
        for value, lower in ((f(lo.real), True), (f(hi.real), False)):
            e = int(abs(value).log_base(10).floor().unique_fmpz()) - 130
            z = value / arb(10)**e
            integer = z.lower().floor() if lower else z.upper().ceil()
            yield f"{int(integer.unique_fmpz())}e{e}"


if __name__ == "__main__":
    ctx.dps = 440
    for args in boxes():
        print(*args, *bounds(*args))

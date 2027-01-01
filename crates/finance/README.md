# numkit-finance

Currency-tagged money, Gregorian civil dates, day-count conventions, effective and nominal annual rates, level annuities, periodic and dated cash flows, and fixed-coupon bond calculations built on `numkit`.

The default build uses only `core` (no allocator) and provides `Money`, `MoneyError`, `CivilDate`, and `DayCount`. Enable the `apd` feature to add rates, annuities, `npv`/`irr`/`xnpv`/`xirr`, and `FixedCouponBond`.

# Set precision at runtime

To use `Decimal` and `Context`, enable `apd` in your dependency entry (it
enables `alloc` automatically). Enable `apr` for `Rational`. This works in
`no_std` programs with an allocator.

```toml
numkit = { git = "https://github.com/ericlagergren/numkit", features = ["apd"] }
```

A context controls how many significant digits to keep in each result.
Here the division produces a repeating decimal, so the context records
that the result is inexact.

```rust
use numkit::{Context, Decimal, Status};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut cx = Context::new(6)?;
    let amount: Decimal = "10.00".parse()?;
    let share = cx.div(&amount, &Decimal::from(3));
    assert_eq!(share.to_string(), "3.33333");
    assert!(cx.status().contains(Status::INEXACT));
    Ok(())
}
```

Without a context, `Decimal` division uses 16 significant digits.
Exact operations such as `+` can expand large exponent gaps into millions
of digits. [Set limits on untrusted inputs](../../SUPPORT.md#arbitrary-precision-and-context).

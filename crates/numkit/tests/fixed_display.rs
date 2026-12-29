//! Fixed-scale fields that exceed the formatter's short buffers.
use core::fmt::{self, Write};

use numkit::{Fixed64, Fixed128, Fixed256, Numeric};

#[test]
fn zero_runs_preserve_point_sign_and_implicit_integer_zeros() {
    for p in [47, 48, 63, 64, 65, 127, 128, 129, 200] {
        let x = Fixed128::<0>::from_raw(-123);
        assert_eq!(format!("{x:#.p$}"), format!("-123.{}", "0".repeat(p)));
        let z = Numeric::<1, -200>::ZERO;
        assert_eq!(format!("{z:+.p$}"), format!("+0.{}", "0".repeat(p)));
    }
    type Tiny = Fixed128<32767>;
    assert_eq!(
        Tiny::from_raw(-1).to_string(),
        format!("-0.{}1", "0".repeat(32766))
    );
    type Huge = Fixed256<-32768>;
    assert_eq!(Huge::ZERO.to_string(), "0");
    assert_eq!(
        Huge::MIN.to_string(),
        Fixed256::<0>::MIN.to_string() + &"0".repeat(32768)
    );
}

#[test]
fn wide_fraction_ties_round_before_padding() {
    for (raw, rounded) in [(1245, "124"), (-1255, "126"), (9995, "1000"), (-5, "0")] {
        let x = Fixed64::<203>::from_raw(raw);
        let sign = if raw < 0 { '-' } else { '+' };
        let body = format!("0.{}{rounded}", "0".repeat(202 - rounded.len()));
        assert_eq!(
            format!("{x:+#0216.202}"),
            format!("{sign}{}{body}", "0".repeat(11))
        );
        let stars = "☆".repeat(7);
        assert_eq!(
            format!("{x:☆^+#219.202}"),
            format!("{stars}{sign}{body}{stars}")
        );
        assert_eq!(
            format!("{x:0>+#270.202}"),
            format!("{}{sign}{body}", "0".repeat(65))
        );
    }
    let x = Fixed64::<200>::from_raw(-125);
    assert_eq!(
        format!("{x:+#.130E}"),
        format!("-1.25{}E-198", "0".repeat(128))
    );
}

#[test]
fn long_implicit_zeros_use_bounded_writes() {
    #[derive(Default)]
    struct Count {
        calls: usize,
        bytes: usize,
    }
    impl Write for Count {
        fn write_str(&mut self, s: &str) -> fmt::Result {
            self.calls += 1;
            self.bytes += s.len();
            Ok(())
        }
    }
    let mut sink = Count::default();
    write!(&mut sink, "{}", Fixed64::<32767>::from_raw(1)).unwrap();
    assert_eq!(sink.bytes, 32769);
    // Allow separate writes for punctuation, the coefficient and empty slices.
    assert!(sink.calls <= 32766usize.div_ceil(64) + 8);
}

#[test]
fn a_failed_write_stops_the_stream() {
    struct Sink {
        capacity: usize,
        bytes: String,
        failed: bool,
    }
    impl Write for Sink {
        fn write_str(&mut self, s: &str) -> fmt::Result {
            assert!(!self.failed, "write after error");
            if self.bytes.len() + s.len() > self.capacity {
                self.failed = true;
                return Err(fmt::Error);
            }
            self.bytes.push_str(s);
            Ok(())
        }
    }
    let x = Fixed256::<200>::MIN;
    let text = x.to_string();
    for capacity in [0, 1, 2, 3, 63, 64, 65, 127, 128, text.len() - 1, text.len()] {
        let mut dst = Sink {
            capacity,
            bytes: String::new(),
            failed: false,
        };
        let result = write!(&mut dst, "{x}");
        assert_eq!(result.is_err(), capacity < text.len());
        assert_eq!(dst.failed, result.is_err());
        assert!(dst.bytes.len() <= capacity);
        assert!(text.starts_with(&dst.bytes));
        if result.is_ok() {
            assert_eq!(dst.bytes, text);
        }
    }
}

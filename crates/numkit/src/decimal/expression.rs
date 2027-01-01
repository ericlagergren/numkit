//! Scoped arithmetic with a single checked result.

use alloc::borrow::Cow;
use core::{cell::Cell, marker::PhantomData, mem, ops};

#[cfg(feature = "apb")]
use crate::binary::{Context as Binary, Float};
use crate::{Context, Decimal, FloatContext, Operand, Status};

/// An operand of [`Context::eval`]. Operations run immediately in the
/// enclosing context. Borrowed inputs keep their original coefficients
/// until an operation needs to produce a result.
#[derive(Clone, Debug)]
#[must_use]
pub struct Expression<'scope, C: FloatContext = Context> {
    /// The local context is copied out only while running one operation.
    context: &'scope Cell<C>,
    /// An input or the owned result of a previous operation.
    value: Cow<'scope, C::Value>,
    /// Keep the lifetime invariant. Nested evaluations cannot exchange
    /// operands, even when the two contexts have the same precision.
    scope: PhantomData<fn(&'scope ()) -> &'scope ()>,
}

impl Context {
    /// Select which conditions turn an evaluation into an error.
    #[must_use]
    pub const fn with_traps(mut self, traps: Status) -> Self {
        self.traps = traps;
        self
    }

    /// Run a sequence of context operations and check its traps once.
    /// Changes to settings inside the closure stay local. The parent
    /// retains all uncleared conditions, even on error.
    ///
    /// # Errors
    ///
    /// Reports conditions from this block selected by the parent trap mask.
    pub fn checked<T>(&mut self, f: impl FnOnce(&mut Self) -> T) -> Result<T, Status> {
        let mut child = Self {
            flags: Status::EMPTY,
            ..*self
        };
        let value = f(&mut child);
        self.raise(child.flags);
        child.flags.check_traps(self.traps)?;
        Ok(value)
    }

    /// Evaluate an expression with this precision, rounding mode and trap mask.
    /// Each operator rounds at the point where it appears. Use
    /// [`Expression::mul_add`] for a fused operation. All conditions from
    /// this expression are merged into the caller's sticky flags.
    ///
    /// # Errors
    ///
    /// Returns all trapped conditions raised during this evaluation. Old
    /// flags alone never cause a new error. [`Context::new`] starts with
    /// an empty trap mask. Use [`Self::with_traps`] to select errors.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Fixed64, Status};
    ///
    /// let mut cx = Context::new(50)?.with_traps(!(Status::INEXACT | Status::ROUNDED));
    /// let par = Decimal::from(100);
    /// let rate = Fixed64::<2>::from_raw(425);
    /// let days = 91;
    /// let price = cx.eval(|d| (d(&par) - d(&rate) * days / 360).quantize(6))?;
    /// assert_eq!(price.to_string(), "98.925694");
    /// assert_eq!(cx.eval(|d| d(&par) / 0), Err(Status::DIVISION_BY_ZERO));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn eval<'a>(
        &mut self,
        f: impl for<'s> FnOnce(&'s dyn Fn(&'a dyn Operand) -> Expression<'s>) -> Expression<'s>,
    ) -> Result<Decimal, Status> {
        let local = Cell::new(Self {
            flags: Status::EMPTY,
            ..*self
        });
        let bind = |x: &'a dyn Operand| Expression {
            context: &local,
            value: x.as_decimal(),
            scope: PhantomData,
        };
        let result = f(&bind);
        let cx = local.get();
        self.raise(cx.flags);
        cx.check()?;
        Ok(result.value.into_owned())
    }
}

#[cfg(feature = "apb")]
impl Binary {
    /// Evaluate operators at the selected binary precision. Inputs remain
    /// exact until used by an operator. Each operator rounds once.
    ///
    /// # Errors
    ///
    /// Reports trapped conditions from this expression.
    pub fn eval<'a>(
        &mut self,
        f: impl for<'s> FnOnce(&'s dyn Fn(&'a Float) -> Expression<'s, Self>) -> Expression<'s, Self>,
    ) -> Result<Float, Status> {
        self.checked(|cx| {
            let local = Cell::new(*cx);
            let bind = |x: &'a Float| Expression {
                context: &local,
                value: Cow::Borrowed(x),
                scope: PhantomData,
            };
            let result = f(&bind);
            *cx = local.get();
            result.value.into_owned()
        })
    }

    /// Bind an array or tuple of borrowed binary inputs to one evaluation.
    ///
    /// # Errors
    ///
    /// Reports trapped conditions as in [`Self::eval`].
    pub fn eval_with<I: EvalInputs<F, Self>, F>(
        &mut self,
        inputs: I,
        f: F,
    ) -> Result<Float, Status> {
        inputs.run(self, f)
    }
}

impl<C: FloatContext> Expression<'_, C> {
    /// Make the mutable borrow local to a single operation so two branches
    /// of an expression can independently use the same rounding policy.
    fn apply(mut self, f: impl FnOnce(&mut C, &C::Value) -> C::Value) -> Self {
        let mut cx = self.context.get();
        self.value = Cow::Owned(f(&mut cx, &self.value));
        self.context.set(cx);
        self
    }

    /// Round to the requested number of fractional places.
    pub fn quantize(self, scale: i64) -> Self {
        self.apply(|cx, x| cx.quantize(x, scale))
    }

    /// Square this value without cloning its coefficient.
    pub fn square(&self) -> Self {
        let mut cx = self.context.get();
        let x = self.value.as_ref();
        let value = Cow::Owned(cx.mul(x, x));
        self.context.set(cx);
        Self {
            value,
            context: self.context,
            scope: PhantomData,
        }
    }

    /// Compute the principal square root with the context's square root rules.
    pub fn sqrt(self) -> Self {
        self.apply(|cx, x| cx.sqrt(x))
    }

    /// Compute `self * b + c` with one final rounding.
    pub fn mul_add(self, b: &Self, c: &Self) -> Self {
        self.apply(|cx, x| cx.fma(x, b.value.as_ref(), c.value.as_ref()))
    }
}

impl<C: FloatContext> ops::Neg for Expression<'_, C> {
    type Output = Self;

    fn neg(self) -> Self {
        self.apply(C::minus)
    }
}

/// Let the left operand supply the evaluation context for every operation.
macro_rules! binary {
    ($trait:ident, $op:ident) => {
        binary!(@ops $trait, $op, Context, Decimal);
        #[cfg(feature = "apb")]
        binary!(@ops $trait, $op, Binary, Float);

        impl<T: Operand> ops::$trait<&T> for Expression<'_> {
            type Output = Self;

            fn $op(self, rhs: &T) -> Self {
                self.apply(|cx, x| cx.$op(x, rhs))
            }
        }
        #[cfg(feature = "apb")]
        impl ops::$trait<&Float> for Expression<'_, Binary> {
            type Output = Self;

            fn $op(self, rhs: &Float) -> Self {
                self.apply(|cx, x| cx.$op(x, rhs))
            }
        }
    };
    (@ops $trait:ident, $op:ident, $cx:ty, $value:ty) => {
        impl ops::$trait for Expression<'_, $cx> {
            type Output = Self;

            fn $op(self, rhs: Self) -> Self {
                self.$op(&rhs)
            }
        }

        impl<'s> ops::$trait<&Expression<'s, $cx>> for Expression<'s, $cx> {
            type Output = Self;

            fn $op(self, rhs: &Self) -> Self {
                self.$op(rhs.value.as_ref())
            }
        }

        impl ops::$trait<i32> for Expression<'_, $cx> {
            type Output = Self;

            fn $op(self, rhs: i32) -> Self {
                self.$op(&<$value>::from(rhs))
            }
        }
    };
}

binary!(Add, add);
binary!(Sub, sub);
binary!(Mul, mul);
binary!(Div, div);
binary!(Rem, rem);

/// Assign the result of the same operator for each kind of operand.
macro_rules! assign {
    ($trait:ident, $op:ident, $assign:ident, $method:ident) => {
        impl<R> ops::$assign<R> for Expression<'_>
        where
            Self: ops::$trait<R, Output = Self>,
        {
            fn $method(&mut self, rhs: R) {
                let value = mem::replace(&mut self.value, Cow::Owned(Decimal::ZERO));
                *self = ops::$trait::$op(Self { value, ..*self }, rhs);
            }
        }
    };
}
assign!(Add, add, AddAssign, add_assign);
assign!(Sub, sub, SubAssign, sub_assign);
assign!(Mul, mul, MulAssign, mul_assign);
assign!(Div, div, DivAssign, div_assign);
assign!(Rem, rem, RemAssign, rem_assign);

impl Context {
    /// Bind the inputs to one [`Self::eval`] scope before calling `f`.
    ///
    /// Pass a tuple of one to twelve borrowed operands, an array of
    /// references of any length, or a type implementing [`EvalInputs`].
    /// A tuple can mix operand types.
    ///
    /// # Errors
    ///
    /// Reports trapped conditions raised during the evaluation, as in [`Self::eval`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Fixed64};
    ///
    /// let mut cx = Context::new(8)?;
    /// let price = Fixed64::<2>::from_raw(125);
    /// let count = Decimal::from(3);
    /// let total = cx.eval_with((&price, &count), |(p, n)| p * n)?;
    /// assert_eq!(total.to_string(), "3.75");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn eval_with<I: EvalInputs<F>, F>(&mut self, inputs: I, f: F) -> Result<Decimal, Status> {
        inputs.run(self, f)
    }
}

/// A group of operands for [`Context::eval_with`].
///
/// Implement this trait on a borrowed struct to retain field names inside
/// the closure. Bind each field in the same [`Context::eval`] scope.
///
/// ```
/// use numkit::{Context, Decimal, EvalInputs, Expression, Status};
///
/// struct Quote<T = Decimal> { price: T, quantity: T }
///
/// impl<F> EvalInputs<F> for &Quote
/// where
///     F: for<'s> FnOnce(Quote<Expression<'s>>) -> Expression<'s>,
/// {
///     fn run(self, cx: &mut Context, f: F) -> Result<Decimal, Status> {
///         cx.eval(|d| f(Quote {
///             price: d(&self.price),
///             quantity: d(&self.quantity),
///         }))
///     }
/// }
///
/// let quote = Quote { price: Decimal::from(5), quantity: Decimal::from(4) };
/// let mut cx = Context::default();
/// let total = cx.eval_with(&quote, |q| q.price * q.quantity)?;
/// assert_eq!(total, Decimal::from(20));
/// # Ok::<(), Status>(())
/// ```
pub trait EvalInputs<F, C: FloatContext = Context> {
    /// Bind the operands and pass them to `f` using [`Context::eval`].
    ///
    /// # Errors
    ///
    /// Returns the trapped conditions from the evaluation.
    fn run(self, cx: &mut C, f: F) -> Result<C::Value, Status>;
}

impl<T: Operand, const N: usize, F> EvalInputs<F> for [&T; N]
where
    F: for<'s> FnOnce([Expression<'s>; N]) -> Expression<'s>,
{
    fn run(self, cx: &mut Context, f: F) -> Result<Decimal, Status> {
        cx.eval(|d| f(self.map(|x| d(x))))
    }
}

#[cfg(feature = "apb")]
impl<const N: usize, F> EvalInputs<F, Binary> for [&Float; N]
where
    F: for<'s> FnOnce([Expression<'s, Binary>; N]) -> Expression<'s, Binary>,
{
    fn run(self, cx: &mut Binary, f: F) -> Result<Float, Status> {
        cx.eval(|d| f(self.map(d)))
    }
}

/// Generate each tuple arity by dropping the first field on each expansion.
macro_rules! tuple_inputs {
    () => {};
    (@float $ty:ident) => { &Float };
    (@binary $ty:ident $scope:lifetime) => { Expression<$scope, Binary> };
    (@bound $ty:ident $scope:lifetime) => { Expression<$scope> };
    ($first:ident $head:ident $(, $ty:ident $name:ident)*) => {
        impl<Callback, $first: Operand, $($ty: Operand,)*>
            EvalInputs<Callback> for (&$first, $(&$ty,)*)
        where
            Callback: for<'s> FnOnce((Expression<'s>, $(tuple_inputs!(@bound $ty 's),)*)) -> Expression<'s>,
        {
            fn run(self, cx: &mut Context, f: Callback) -> Result<Decimal, Status> {
                let ($head, $($name,)*) = self;
                cx.eval(|bind| f((bind($head), $(bind($name),)*)))
            }
        }

        #[cfg(feature = "apb")]
        impl<Callback> EvalInputs<Callback, Binary> for (&Float, $(tuple_inputs!(@float $ty),)*)
        where
            Callback: for<'s> FnOnce((Expression<'s, Binary>, $(tuple_inputs!(@binary $ty 's),)*)) -> Expression<'s, Binary>,
        {
            fn run(self, cx: &mut Binary, f: Callback) -> Result<Float, Status> {
                let ($head, $($name,)*) = self;
                cx.eval(|bind| f((bind($head), $(bind($name),)*)))
            }
        }

        tuple_inputs!($($ty $name),*);
    };
}

tuple_inputs!(A a, B b, C c, D d, E e, F factor, G g, H h, I i, J j, K k, L l);

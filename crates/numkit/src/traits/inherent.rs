//! Concrete entry points for the shared elementary function traits.

use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rounding,
    Scaled96, Scaled128, Scaled256, Status, elementary,
    traits::{decompose::formats, number::radians},
};

/// Keep one inventory for concrete methods on every representation.
#[cfg(feature = "alloc")]
macro_rules! forward {
    ($group:ident; $($name:ident $(($arg:ident:$ty:ty))?;)+) => {$(
        #[doc=concat!("Evaluate [`",stringify!($group),"::",stringify!($name),"`] with the 16 significant digits of [`crate::Context::DEFAULT`].")]
        /// Use a mutable [`crate::Context`] to choose the precision or inspect flags.
        ///
        /// # Errors
        ///
        /// The default context reports arithmetic exceptions in the
        /// returned value, including infinities and NaNs inside `Ok`.
        #[inline]
        pub fn $name(&self,$($arg:$ty)?) -> Result<Self,ConversionError>{
            <Self as $group>::$name(self,$($arg)?)
        }
    )+};
}

/// Concrete powers share the directed kernel and use nearest-even by default.
macro_rules! powers {
    ($($name:ident($arg:ident:$ty:ty) => $round:ident;)+) => {$(
        #[doc=concat!("Evaluate [`crate::DecimalExp::",stringify!($name),"`] with nearest-even rounding.")]
        #[doc=concat!("Use [`Self::",stringify!($round),"`] to choose the rounding direction.")]
        ///
        /// # Errors
        ///
        /// Rejects nonfinite or out-of-range fixed-point results.
        pub const fn $name(&self,$arg:$ty)->Result<Self,ConversionError>{
            self.$round($arg,Rounding::HalfEven)
        }
    )+};
}

/// IEEE methods report unresolved interval rounding as a range error.
/// Fixed-point methods already use the checked result type.
macro_rules! checked {
    (@call ieee, $x:ident, $method:ident, $fixed:ident $(,$arg:ident)?) => {{
        let (v,flags)=$x.$method($(*$arg,)? Rounding::HalfEven);
        if flags.contains(Status::INSUFFICIENT_STORAGE) {Err(ConversionError::Range)} else {Ok(v)}
    }};
    (@call $kind:ident, $x:ident, $ieee:ident, $method:ident $(,$arg:ident)?) => {
        $x.$method($($arg,)? Rounding::HalfEven)
    };
    ($kind:ident, $group:ident; $($(#[$doc:meta])+ $name:ident $(($arg:ident))? => $ieee:ident, $fixed:ident;)+) => {$(
        $(#[$doc])+
        #[doc=concat!("Uses nearest-even rounding. See [`crate::",stringify!($group),"::",stringify!($name),"`] for an example.")]
        ///
        /// # Errors
        ///
        /// Rejects unresolved rounding and unrepresentable fixed-point results.
        pub const fn $name(&self,$($arg:&Self)?)->Result<Self,ConversionError>{
            checked!(@call $kind,self,$ieee,$fixed $(,$arg)?)
        }
    )+};
}

/// Bind the radian calls to the same directed methods as generic code.
macro_rules! concrete {
    ([$($q:ident)?] $trig:ident,$pair:ident,$kind:ident) => {
        /// Return the sine of an angle in radians, rounded to nearest with
        /// ties to even. See [`crate::DecimalTrig::try_sin`] for an example.
        ///
        /// # Errors
        ///
        /// Rejects unresolved or unrepresentable results.
        pub $($q)? fn try_sin(&self)->Result<Self,ConversionError>{checked!(@call $kind,self,sin_round,try_sin_round)}
        /// Return the cosine of an angle in radians, rounded to nearest with
        /// ties to even. See [`crate::DecimalTrig::try_cos`] for an example.
        ///
        /// # Errors
        ///
        /// Rejects unresolved or unrepresentable results.
        pub $($q)? fn try_cos(&self)->Result<Self,ConversionError>{checked!(@call $kind,self,cos_round,try_cos_round)}
        /// Return the tangent of an angle in radians, rounded to nearest with
        /// ties to even. See [`crate::DecimalTrig::try_tan`] for an example.
        ///
        /// # Errors
        ///
        /// Rejects unresolved or unrepresentable results.
        pub $($q)? fn try_tan(&self)->Result<Self,ConversionError>{checked!(@call $kind,self,tan_round,try_tan_round)}
        /// Return `(sin(self), cos(self))` after one argument reduction in
        /// radians. See [`crate::DecimalTrig::try_sin_cos`] for an example.
        ///
        /// # Errors
        ///
        /// Rejects unresolved or unrepresentable results.
        pub $($q)? fn try_sin_cos(&self)->Result<(Self,Self),ConversionError>{concrete!(@pair $kind,self)}
    };
    (@pair ieee,$x:ident)=>{{
        let ((s,sf),(c,cf))=$x.sin_cos_round(Rounding::HalfEven);
        if sf.contains(Status::INSUFFICIENT_STORAGE)||cf.contains(Status::INSUFFICIENT_STORAGE){
            Err(ConversionError::Range)
        }else{Ok((s,c))}
    }};
    (@pair $kind:ident,$x:ident)=>{$x.try_sin_cos_round(Rounding::HalfEven)};
}

/// Special functions use the common guarded approximation on bounded types.
macro_rules! special {
    ($($name:ident => $kernel:ident, $const_name:ident => $const_kernel:ident;)+)=>{$(
        #[doc=concat!("See [`crate::DecimalSpecial::",stringify!($name),"`]. For constant evaluation use [`Self::",stringify!($const_name),"`].")]
        ///
        /// # Errors
        ///
        /// Rejects nonfinite and out-of-range fixed-point results.
        pub fn $name(&self)->Result<Self,ConversionError>{
            Self::finish_math(elementary::$kernel(self.fields().elementary()),Rounding::HalfEven)
        }
        special!(@constant $const_name => $const_kernel, $name);
    )+};
    (@constant $entry:ident => $kernel:ident, $name:ident)=>{
        #[doc=concat!("See [`crate::DecimalSpecial::",stringify!($name),"`].")]
        /// The result uses guard digits without a correct-rounding guarantee.
        ///
        /// # Errors
        ///
        /// Rejects nonfinite and out-of-range fixed-point results.
        pub const fn $entry(&self)->Result<Self,ConversionError>{
            Self::finish_math(elementary::$kernel(self.fields().elementary()),Rounding::HalfEven)
        }
    };
}

/// Inherent entry points for bounded and arbitrary precision.
macro_rules! elementary_methods {
    (context) => {
        forward!(DecimalExp; try_pow(exponent:&Self); try_powi(exponent:i32); try_log(base:&Self);
            try_exp; try_exp2; try_exp_m1; try_ln; try_ln_1p; try_log2; try_log10;);
        forward!(DecimalHyperbolic; try_sinh; try_cosh; try_tanh; try_asinh; try_acosh; try_atanh;);
        forward!(DecimalTrig; try_asin; try_acos; try_atan; try_atan2(x:&Self););
        elementary_methods!(@other);
    };
    (bounded $t:ident $kind:ident) => {
        special!(
            try_erf => erf, const_try_erf => const_erf;
            try_erfc => erfc, const_try_erfc => const_erfc;
        );
        special!(@constant try_gamma => gamma, try_gamma);
        powers!(try_pow(exponent:&Self)=>try_pow_round; try_powi(exponent:i32)=>try_powi_round; try_log(base:&Self)=>try_log_round;);
        checked!($kind, DecimalExp;
            /// Raise e to this power.
            try_exp => exp_round, try_exp_round;
            /// Raise two to this power.
            try_exp2 => exp2_round, try_exp2_round;
            /// Compute `exp(self) - 1` without losing small changes near zero.
            try_exp_m1 => exp_m1_round, try_exp_m1_round;
            /// Return the natural logarithm of a positive number.
            try_ln => ln_round, try_ln_round;
            /// Compute `ln(1 + self)` without rounding the sum to one first.
            try_ln_1p => ln_1p_round, try_ln_1p_round;
            /// Return the base-two logarithm of a positive number.
            try_log2 => log2_round, try_log2_round;
            /// Return the base-ten logarithm of a positive number.
            try_log10 => log10_round, try_log10_round;
        );
        checked!($kind, DecimalTrig;
            /// Return the inverse sine in radians between −π/2 and π/2.
            try_asin => asin_round, try_asin_round;
            /// Return the inverse cosine in radians between zero and π.
            try_acos => acos_round, try_acos_round;
            /// Return the inverse tangent of this slope in radians.
            try_atan => atan_round, try_atan_round;
            /// Compute the sine of π times this number of half-turns.
            try_sin_pi => sin_pi_round, try_sin_pi_round;
            /// Compute the cosine of π times this number of half-turns.
            try_cos_pi => cos_pi_round, try_cos_pi_round;
            /// Return the polar angle of `(x, self)` in radians from −π to π.
            try_atan2(x) => polar_round, try_atan2_round;
        );
        checked!($kind, DecimalHyperbolic;
            /// Return the hyperbolic sine, `(exp(x) - exp(-x)) / 2`.
            try_sinh => sinh_round, try_sinh_round;
            /// Return the hyperbolic cosine, `(exp(x) + exp(-x)) / 2`.
            try_cosh => cosh_round, try_cosh_round;
            /// Return the hyperbolic tangent, `sinh(x) / cosh(x)`.
            try_tanh => tanh_round, try_tanh_round;
            /// Return the real inverse hyperbolic sine.
            try_asinh => asinh_round, try_asinh_round;
            /// Return the nonnegative inverse hyperbolic cosine for `self >= 1`.
            try_acosh => acosh_round, try_acosh_round;
            /// Return the inverse hyperbolic tangent for `-1 < self < 1`.
            try_atanh => atanh_round, try_atanh_round;
        );
        radians!($t,concrete,$kind);
    };
    (@other) => {
        forward!(DecimalTrig; try_sin; try_cos; try_tan; try_sin_pi; try_cos_pi;);
        /// Sine and cosine of the same angle in radians.
        ///
        /// # Errors
        ///
        /// Returns the first error if either result cannot be represented.
        #[inline]
        pub fn try_sin_cos(&self) -> Result<(Self,Self),ConversionError>{
            <Self as DecimalTrig>::try_sin_cos(self)
        }
    };
}

/// Keep the unrounded constant until the destination scale is known.
macro_rules! constant {
    (ieee,$name:ident,$round:ident,$checked:ident,$directed:ident,$kernel:ident,$doc:literal) => {
        #[doc=$doc]
        pub const $name: Self = Self::$round(Rounding::HalfEven).0;
        #[doc=$doc]
        /// Returns the value and the IEEE rounding conditions.
        pub const fn $round(mode: Rounding) -> (Self, Status) {
            Self::reduction_round(elementary::$kernel(), mode)
        }
        #[doc=$doc]
        ///
        /// # Errors
        ///
        /// Always succeeds for IEEE formats.
        pub const fn $checked() -> Result<Self, ConversionError> {
            Ok(Self::$name)
        }
    };
    ($kind:ident,$name:ident,$round:ident,$checked:ident,$directed:ident,$kernel:ident,$doc:literal) => {
        #[doc=$doc]
        ///
        /// # Errors
        ///
        /// Rejects a constant outside the destination range.
        pub const fn $checked() -> Result<Self, ConversionError> {
            Self::$directed(Rounding::HalfEven)
        }
        #[doc=$doc]
        /// Rounds directly to the destination using the requested mode.
        ///
        /// # Errors
        ///
        /// Rejects a constant outside the destination range.
        pub const fn $directed(mode: Rounding) -> Result<Self, ConversionError> {
            Self::fit(elementary::$kernel(), Some(mode))
        }
    };
}

/// Use the same type list as the const decomposition and reduction APIs.
macro_rules! bounded {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl$(<$(const $s:i16),+>)? $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
            elementary_methods!(bounded $t $kind);
            constant!($kind,PI,pi_round,try_pi,try_pi_round,pi,"Circle constant π.");
            constant!($kind,E,e_round,try_e,try_e_round,e,"Euler's number e.");
        }
    };
}
formats!(bounded);

#[cfg(feature = "alloc")]
impl crate::Decimal {
    elementary_methods!(context);
    forward!(DecimalSpecial; try_erf; try_erfc; try_gamma;);
    forward!(DecimalRoots; try_sqrt; try_cbrt; try_hypot(other:&Self););

    /// Three-dimensional length in the default context.
    ///
    /// # Errors
    ///
    /// Arithmetic diagnostics are represented in the returned value.
    pub fn try_hypot3(&self, y: &Self, z: &Self) -> Result<Self, ConversionError> {
        <Self as DecimalRoots>::try_hypot3(self, y, z)
    }
    /// Circle constant in the default context.
    ///
    /// # Errors
    ///
    /// Always succeeds with the default context.
    pub fn try_pi() -> Result<Self, ConversionError> {
        <Self as DecimalTrig>::try_pi()
    }
    /// Euler's number in the default context.
    ///
    /// # Errors
    ///
    /// Always succeeds with the default context.
    pub fn try_e() -> Result<Self, ConversionError> {
        <Self as DecimalExp>::try_e()
    }
}

#[cfg(feature = "alloc")]
use crate::{DecimalExp, DecimalHyperbolic, DecimalRoots, DecimalSpecial, DecimalTrig};

/// IEEE convenience methods discard conditions just like `sqrt`.
macro_rules! nearest {
    ($([$($qual:ident)?] $name:ident => $round:ident),+) => {$(
        #[doc=concat!("Nearest-even [`Self::",stringify!($round),"`], discarding status flags.")]
        /// Returns a quiet NaN if the rounding cannot be resolved.
        #[inline]
        pub $($qual)? fn $name(self)->Self {self.$round(Rounding::HalfEven).0}
    )+};
}

/// IEEE nearest-even radian methods.
macro_rules! plain {
    ([$($q:ident)?] $trig:ident,$pair:ident) => {
        nearest!([$($q)?] sin=>sin_round,[$($q)?] cos=>cos_round,[$($q)?] tan=>tan_round);
            /// Sine and cosine with one argument reduction, discarding status flags.
            #[inline]
            pub $($q)? fn sin_cos(self)->(Self,Self){
                let ((s,_),(c,_))=self.sin_cos_round(Rounding::HalfEven);
                (s,c)
            }
    };
}

/// Bind directly to the interval-checked methods on interchange words.
macro_rules! ieee {
    ($t:ident,ieee) => {
        impl $t {
            nearest!([const] exp=>exp_round,[const] exp2=>exp2_round,[const] exp10=>exp10_round,[const] exp_m1=>exp_m1_round,
                [const] exp2m1=>exp2m1_round,[const] exp10m1=>exp10m1_round,
                [const] ln=>ln_round,[const] ln_1p=>ln_1p_round,[const] log2=>log2_round,[const] log10=>log10_round,
                [const] log2p1=>log2p1_round,[const] log10p1=>log10p1_round,
                [const] asin=>asin_round,
                [const] acos=>acos_round,[const] atan=>atan_round,[const] sin_pi=>sin_pi_round,[const] cos_pi=>cos_pi_round,
                [const] tan_pi=>tan_pi_round,[const] asin_pi=>asin_pi_round,[const] acos_pi=>acos_pi_round,
                [const] atan_pi=>atan_pi_round,[const] sinc_pi=>sinc_pi_round,
                [const] sinh=>sinh_round,[const] cosh=>cosh_round,[const] tanh=>tanh_round,[const] asinh=>asinh_round,
                [const] acosh=>acosh_round,[const] atanh=>atanh_round);
            /// Return the polar angle of `(x, self)` in radians from −π to π.
            /// This rounds to nearest, ties to even, and discards status flags.
            /// See [`crate::DecimalTrig::try_atan2`] for the argument order.
            #[inline]
            pub const fn atan2(self,x:Self)->Self { self.polar_round(x,Rounding::HalfEven).0 }
            /// Nearest-even polar angle in half turns, discarding status flags.
            /// Returns a quiet NaN if the rounding cannot be resolved.
            #[inline]
            pub const fn atan2_pi(self,x:Self)->Self { self.polar_turns_round(x,Rounding::HalfEven).0 }
            radians!($t,plain);
        }
    };
    ($($other:tt)*)=>{};
}
formats!(ieee);

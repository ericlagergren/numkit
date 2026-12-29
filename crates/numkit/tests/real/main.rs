//! Tests of `numkit::real`. List each file here so that Cargo builds it.

mod adaptive;
mod adaptive_picard;
mod affine;
mod airy;
#[path = "support/arb_series.rs"]
mod arb_series;
mod arcsine;
mod argument;
mod atan2;
mod ball_composition;
mod ball_polynomial;
mod ball_root_isolation;
mod ball_root_refinement;
mod ball_series;
mod bessel;
mod bessel_second;
mod beta;
mod beta_density;
mod beta_distribution;
mod beta_half_density;
mod beta_law_density;
mod beta_quantiles;
mod binary;
mod binary_sets;
mod binomial;
mod bounds;
mod cauchy;
mod cauchy_inverse;
mod chi_square;
mod complete_beta;
mod complete_gamma;
mod complex_functions;
mod complex_hyperbolic;
mod complex_inverse_sines;
mod complex_inverse_tangents;
mod complex_log;
mod complex_polynomial;
mod complex_power;
mod complex_series;
mod complex_tangents;
mod controlled_picard;
mod cubature;
mod cubature_midpoint;
mod decision;
mod digamma;
mod dirichlet;
mod domains;
mod elliptic;
mod endpoint_integral;
mod erf;
mod evaluation;
mod evidence;
mod exp_integrals;
mod exp_remainder;
mod f_odd_density;
mod f_odd_quantiles;
mod f_odd_tails;
mod fisher;
mod fresnel;
mod functions;
mod gamma;
mod gamma_distribution;
mod gamma_half;
mod gamma_half_quantiles;
mod gamma_quantiles;
mod gamma_strips;
mod gauss;
mod global;
mod global_constraints;
mod global_taylor;
mod guarded_segments;
mod half_density;
mod hurwitz;
mod hyperbolic;
mod hypergeometric;
mod inverse_erf;
mod inverse_hyperbolic;
mod inverse_sine_series;
mod inverse_tangent_series;
mod jacobi;
mod krawczyk;
mod kummer;
mod lambert;
mod log_sum;
mod lognormal;
mod lognormal_inverse;
mod lognormal_pdf;
mod measured_functions;
mod model_integral;
mod newton;
mod normal;
mod normal_inverse;
mod nth_root;
mod pfq;
mod picard;
mod picard_polynomial;
mod picard_threshold;
mod poisson;
mod poisson_inverse;
mod polygamma;
mod polylog;
mod power_log;
mod powers;
mod quarter_turns;
mod quotient_remainder;
mod rational_power;
mod ray;
mod reductions;
mod resumption;
mod review_regressions;
mod root_difference;
mod root_series;
mod separation;
mod series;
mod sets;
mod shifted;
mod student;
mod student_odd;
mod student_odd_quantiles;
mod symmetric_pdf;
mod tangent_series;
mod taylor;
mod taylor_arctangent;
mod taylor_composition;
mod taylor_gaussian_integral;
mod taylor_hyperbolic;
mod taylor_integrals;
mod taylor_inverse_circular;
mod taylor_inverse_hyperbolic;
mod taylor_positive;
mod taylor_quadrature;
mod taylor_quotient;
mod taylor_tangents;
mod taylor_trigonometric;
mod trajectory;
mod trajectory_subdivision;
mod trig_integrals;
mod trig_remainder;
mod weibull;
mod weibull_inverse;
mod weibull_pdf;
mod weierstrass;
mod zeta;

/// Exercise caller-controlled precision and independently check the requested width.
trait Probe<F: numkit::real::RealEndpoint> {
    fn at_width(
        &self,
        digits: usize,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError>;
    fn at_accuracy(
        &self,
        goal: numkit::real::Accuracy<F>,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError>;
}
impl<F: numkit::real::RealEndpoint> Probe<F> for numkit::real::Real<F> {
    fn at_width(
        &self,
        digits: usize,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError> {
        self.at_accuracy(numkit::real::Accuracy::absolute(F::unit(digits as i64)?), p)
    }
    fn at_accuracy(
        &self,
        goal: numkit::real::Accuracy<F>,
        p: usize,
    ) -> Result<numkit::real::Bounds<F>, numkit::real::RealError> {
        use numkit::{FloatContext, real::RealError};
        let mut cx = F::Context::new(p).map_err(|_| RealError::Limit)?;
        let mut e = self.evaluator();
        loop {
            let n = e.progress().precision;
            if n == p {
                return Err(RealError::Unresolved);
            }
            let next = if n == 0 { 16 } else { n * 2 };
            if next >= p {
                e.refine_with(&cx)?;
            } else {
                e.step()?;
            }
            if let Some(b) = e.bounds()
                && goal.satisfied(b, &mut cx)?
            {
                return Ok(b.clone());
            }
        }
    }
}

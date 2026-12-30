//! Width estimates for scheduling work on the point-expression graph.

use alloc::{collections::BTreeMap, vec, vec::Vec};

use super::{BinaryOp, Bounds, Cache, Enclosed, Node, RealEndpoint, UnaryOp};
use crate::FloatContext;

/// The address of a node owned by the evaluator's expression.
type Key<T> = *const Node<T>;

/// A uniform pass uses its requested precision throughout the graph. A
/// local pass refreshes the listed nodes and reuses all other enclosures.
pub(super) enum Schedule<T: RealEndpoint> {
    /// Request the same working precision throughout the graph.
    Uniform,
    /// Refresh the selected nodes at their assigned working precisions.
    Local {
        /// Nodes whose precision or inputs still need a refresh.
        nodes: BTreeMap<Key<T>, usize>,
        /// Adjusted exponent of the previous output width.
        prior_width: i64,
        /// Highest working precision requested by this plan.
        highest: usize,
    },
}

impl<T: RealEndpoint> Schedule<T> {
    /// Return the width estimate used to detect a stalled local pass.
    pub(super) const fn prior_width(&self) -> Option<i64> {
        match self {
            Self::Uniform => None,
            Self::Local { prior_width, .. } => Some(*prior_width),
        }
    }

    /// Select the arithmetic precision when evaluating this node.
    pub(super) fn precision(&self, key: Key<T>, uniform: usize) -> usize {
        match self {
            Self::Uniform => uniform,
            Self::Local { nodes, .. } => nodes.get(&key).copied().unwrap_or(uniform),
        }
    }

    /// Whether this pass can use the existing enclosure for the node.
    pub(super) fn ready(
        &self,
        key: Key<T>,
        entry: &Enclosed<T>,
        p: usize,
        cache: &Cache<T>,
    ) -> bool {
        entry.bounds.is_singleton()
            || match self {
                Self::Uniform => entry.precision >= p && cache.uniform_precision(&key, entry) >= p,
                Self::Local { nodes, .. } => !nodes.contains_key(&key),
            }
    }

    /// A freshly certified node can satisfy the remaining visits in this pass.
    pub(super) fn completed(&mut self, key: &Key<T>) {
        if let Self::Local { nodes, .. } = self {
            nodes.remove(key);
        }
    }
}

/// Requirements from different parents accumulate before a shared node
/// is visited. Each absolute goal is expressed as a radix exponent.
#[derive(Default)]
struct Request {
    /// Tightest width goal received from a parent.
    width: Option<i64>,
    /// Minimum uniform precision for the node and its descendants.
    uniform: usize,
}

impl Request {
    /// Combine another parent's width goal with the existing requests.
    fn narrow(&mut self, goal: i64) {
        self.width = Some(self.width.map_or(goal, |width| width.min(goal)));
    }
}

/// Scheduling estimates use enclosure exponents only. Nonfinite widths
/// leave the decision to an ordinary pass.
pub(super) fn width<T: RealEndpoint>(bounds: &Bounds<T>, cx: &mut T::Context) -> Option<i64> {
    let w = bounds.width_with(cx).ok()?;
    (!w.is_zero() && w.is_finite()).then(|| w.adjusted())
}

/// Adjusted exponent of the largest possible magnitude.
fn magnitude<T: RealEndpoint>(bounds: &Bounds<T>) -> i64 {
    let (lo, hi) = bounds.as_bounds();
    [lo, hi]
        .into_iter()
        .filter(|x| !x.is_zero())
        .map(|x| x.adjusted())
        .max()
        .unwrap_or(0)
}

/// Include the displacement used directly by the rewrite. Its intervening
/// sum can have a cached singleton even when its own bounds need work.
fn children<T: RealEndpoint>(node: &Node<T>) -> [Option<&Node<T>>; 3] {
    match node {
        Node::Apply(_, a) => [Some(&a.node), None, None],
        Node::Combine(_, a, b) => [Some(&a.node), Some(&b.node), node.root_displacement()],
        _ => [None, None, None],
    }
}

/// Precision supported throughout the non-exact portion of the subtree.
pub(super) fn uniform_precision<T: RealEndpoint>(
    node: &Node<T>,
    precision: usize,
    cache: &Cache<T>,
) -> usize {
    children(node)
        .into_iter()
        .flatten()
        .filter_map(|child| {
            let key = core::ptr::from_ref(child);
            let entry = cache.get(&key)?;
            (!entry.bounds.is_singleton()).then(|| cache.uniform_precision(&key, entry))
        })
        .fold(precision, usize::min)
}

/// Order each dependency before its parents, including shared nodes.
fn postorder<'a, T: RealEndpoint>(root: &'a Node<T>, cache: &Cache<T>) -> Option<Vec<&'a Node<T>>> {
    let mut stack = vec![(root, false)];
    let mut seen = alloc::collections::BTreeSet::new();
    let mut order = Vec::new();
    while let Some((node, expanded)) = stack.pop() {
        let key = core::ptr::from_ref(node);
        if expanded {
            order.push(node);
        } else if seen.insert(key) && !cache.get(&key)?.bounds.is_singleton() {
            stack.push((node, true));
            stack.extend(children(node).into_iter().flatten().map(|x| (x, false)));
        }
    }
    Some(order)
}

/// Route the approximate output-width goal through operations with
/// a simple sensitivity estimate. Opaque kernels use ordinary precision
/// growth within their subtree.
fn distribute<T: RealEndpoint>(
    node: &Node<T>,
    goal: i64,
    cache: &Cache<T>,
    requests: &mut BTreeMap<Key<T>, Request>,
) -> bool {
    let mut narrow = |child: &Node<T>, goal| {
        requests
            .entry(core::ptr::from_ref(child))
            .or_default()
            .narrow(goal);
    };
    if let Node::Combine(BinaryOp::Sub, root, _) = node
        && let Some(displacement) = node.root_displacement()
        && let Some(x) = cache.get(&core::ptr::from_ref(displacement))
    {
        // The denominator is at least one. Its width contributes
        // at most its own width times max_abs(x) to the quotient.
        narrow(displacement, goal.saturating_sub(2));
        narrow(
            &root.node,
            goal.saturating_sub(3).saturating_sub(magnitude(&x.bounds)),
        );
        return true;
    }
    match node {
        Node::Combine(BinaryOp::Add | BinaryOp::Sub, a, b) => {
            narrow(&a.node, goal.saturating_sub(1));
            narrow(&b.node, goal.saturating_sub(1));
        }
        Node::Apply(UnaryOp::Sqrt, arg) => {
            let Some(entry) = cache.get(&core::ptr::from_ref(node)) else {
                return false;
            };
            let lo = entry.bounds.as_bounds().0;
            if lo <= &T::ZERO {
                return false;
            }
            // √b − √a = (b − a)/(√b + √a).
            narrow(
                &arg.node,
                goal.saturating_add(lo.adjusted()).saturating_sub(1),
            );
        }
        _ => return false,
    }
    true
}

/// Choose local work only when it can improve the result while keeping
/// at least one non-exact node below the next uniform precision.
pub(super) fn plan<T: RealEndpoint>(
    root: &Node<T>,
    cache: &Cache<T>,
    next: usize,
) -> Option<Schedule<T>> {
    if !matches!(
        root,
        Node::Combine(BinaryOp::Add | BinaryOp::Sub, ..) | Node::Apply(UnaryOp::Sqrt, ..)
    ) {
        return None;
    }
    let root_key = core::ptr::from_ref(root);
    let root_entry = cache.get(&root_key)?;
    let mut cx = T::Context::new(root_entry.precision).ok()?;
    let prior_width = width(&root_entry.bounds, &mut cx)?;
    let (lo, hi) = root_entry.bounds.as_bounds();
    let mut goal = prior_width - (next / 2).max(8) as i64;
    // Keep a comfortable precision near the smallest possible magnitude
    // before taking on work in an already narrow branch.
    if !root_entry.bounds.contains_zero() {
        let near = if lo.is_sign_negative() { hi } else { lo };
        goal =
            goal.max(near.adjusted() - cache.uniform_precision(&root_key, root_entry) as i64 + 4);
    }
    if goal >= prior_width {
        return None;
    }
    let order = postorder(root, cache)?;
    let mut requests = BTreeMap::<_, Request>::new();
    requests.entry(root_key).or_default().narrow(goal);
    let mut nodes = BTreeMap::new();
    for &node in order.iter().rev() {
        let key = core::ptr::from_ref(node);
        let Some(request) = requests.remove(&key) else {
            continue;
        };
        let entry = cache.get(&key)?;
        cx = T::Context::new(entry.precision).ok()?;
        let mut required = request.uniform;
        let mut subtree = request.uniform;
        if let Some(goal) = request.width {
            let width_shortfall = width(&entry.bounds, &mut cx)?
                .saturating_sub(goal)
                .saturating_add(1);
            if width_shortfall > 0 {
                if distribute(node, goal, cache, &mut requests) {
                    let rounds = magnitude(&entry.bounds)
                        .saturating_sub(goal)
                        .saturating_add(3);
                    required =
                        required.max(usize::try_from(rounds.max(1)).unwrap_or(next).min(next));
                } else {
                    let grow = usize::try_from(width_shortfall.saturating_add(2)).unwrap_or(next);
                    required = required.max(entry.precision.saturating_add(grow).min(next));
                    subtree = required;
                }
            }
        }
        if subtree != 0 {
            for child in children(node).into_iter().flatten() {
                let child_request = requests.entry(core::ptr::from_ref(child)).or_default();
                child_request.uniform = child_request.uniform.max(subtree);
            }
        }
        if required > entry.precision {
            nodes.insert(key, required);
        }
    }
    if nodes.is_empty() {
        return None;
    }

    // Refresh every affected parent before using its old enclosure,
    // even if it made no request or its arithmetic precision stays put.
    let mut saved = false;
    for node in order {
        let key = core::ptr::from_ref(node);
        let prior = cache.get(&key)?.precision;
        let dirty = children(node)
            .into_iter()
            .flatten()
            .any(|x| nodes.contains_key(&core::ptr::from_ref(x)));
        if dirty {
            nodes.entry(key).or_insert(prior);
        }
        saved |= nodes.get(&key).copied().unwrap_or(prior) < next;
    }
    let highest = nodes.values().copied().max()?;
    saved.then_some(Schedule::Local {
        nodes,
        prior_width,
        highest,
    })
}

#[cfg(test)]
mod tests {
    use alloc::rc::Rc;

    use super::Schedule;
    use crate::{
        Rational,
        binary::{Context, Float},
        real::{Accuracy, Real, RealEndpoint},
    };

    #[test]
    fn shared_widths_and_pauses() -> Result<(), Box<dyn std::error::Error>> {
        let large = Real::from_exact(Float::unit(-132)?)?;
        let third = Real::from(Rational::new(1, 3)?);
        let exp = Real::e();
        let sum = &large + &third;
        let cancelling = &sum - large;
        let partial = &cancelling + &exp;
        let point = &partial + &exp;
        let goal = Accuracy::absolute(Float::unit(8)?);

        let mut adaptive = point.evaluator();
        let mut resumed = point.evaluator();
        let mut uniform = point.evaluator();
        let mut adaptive_series_passes = 0;
        let mut uniform_series_passes = 0;
        let mut adaptive_high_precision = 0;
        let mut uniform_high_precision = 0;
        for (i, (eval, series_passes, high_precision)) in [
            (
                &mut adaptive,
                &mut adaptive_series_passes,
                &mut adaptive_high_precision,
            ),
            (
                &mut uniform,
                &mut uniform_series_passes,
                &mut uniform_high_precision,
            ),
        ]
        .into_iter()
        .enumerate()
        {
            let traced = [&third, &sum, &cancelling, &exp, &partial, &point];
            let mut p = 16;
            for _ in 0..10 {
                let previous_terms = eval.progress().series_terms;
                let prior_precision = traced.map(|point| {
                    eval.cache
                        .get(&Rc::as_ptr(&point.node))
                        .map(|entry| entry.precision)
                });
                if i == 0 {
                    eval.step()?;
                    assert!(!resumed.step_with_budget(0)?);
                    let mut done = false;
                    for _ in 0..500 {
                        if resumed.step_with_budget(1)? {
                            done = true;
                            break;
                        }
                    }
                    assert!(done, "one-unit slices never completed the pass");
                    assert_eq!(eval.bounds(), resumed.bounds());
                    assert_eq!(eval.progress(), resumed.progress());
                } else {
                    eval.refine_with(&Context::new(p)?)?;
                    p *= 2;
                }
                let progress = eval.progress();
                let mut entries = traced.map(|_| (0, false));
                for ((point, trace), previous) in
                    traced.into_iter().zip(&mut entries).zip(prior_precision)
                {
                    let entry = eval
                        .cache
                        .get(&Rc::as_ptr(&point.node))
                        .ok_or("missing traced node")?;
                    *trace = (entry.precision, previous != Some(entry.precision));
                }
                std::println!(
                    "policy {i}, working precision {}, {entries:?}",
                    progress.precision
                );
                *series_passes += usize::from(progress.series_terms > previous_terms);
                *high_precision += entries.iter().filter(|&&(p, ran)| ran && p >= 128).count();
                if goal.satisfied(
                    eval.bounds().unwrap(),
                    &mut Context::new(progress.precision)?,
                )? {
                    break;
                }
            }
            assert!(goal.satisfied(eval.bounds().unwrap(), &mut Context::new(32)?)?);
        }
        assert!(
            adaptive
                .bounds()
                .unwrap()
                .encloses(uniform.bounds().unwrap().clone())
        );
        assert!(adaptive_series_passes < uniform_series_passes);
        assert!(adaptive_high_precision < uniform_high_precision);
        assert!(adaptive.progress().series_terms < uniform.progress().series_terms);

        let first = Context::new(16)?;
        let explicit = Context::new(17)?;
        let mut manual = point.evaluator();
        manual.refine_with(&first)?;
        assert_eq!(manual.bounds(), Some(&point.bounds_with(&first)?));
        let before = manual.progress();
        assert_eq!(manual.try_round_with(&first)?, None);
        assert_eq!(manual.progress(), before);
        assert!(!manual.step_with_budget(0)?);
        assert!(manual.progress().precision > explicit.precision());
        manual.refine_with(&explicit)?;
        assert_eq!(manual.progress().precision, explicit.precision());
        let mut reference = point.evaluator();
        reference.refine_with(&first)?;
        reference.refine_with(&explicit)?;
        assert_eq!(manual.bounds(), reference.bounds());
        Ok(())
    }

    #[test]
    fn refresh_displacement_through_a_singleton_sum() -> Result<(), Box<dyn std::error::Error>> {
        let displacement = Real::<Float>::from(
            Rational::from_integer(3) * Float::unit(25)?.to_rational()? - Rational::ONE,
        );
        let sum = Real::from(1) + &displacement;
        let point = sum.clone().sqrt() - Real::from(1);
        let mut eval = point.evaluator();
        eval.refine_with(&Context::new(60)?)?;
        let displacement_key = Rc::as_ptr(&displacement.node);
        let sum_key = Rc::as_ptr(&sum.node);
        assert!(
            eval.cache
                .get(&sum_key)
                .ok_or("missing sum")?
                .bounds
                .is_singleton()
        );

        // Model a valid displacement enclosure cached at lower precision
        // than a singleton sum.
        let entry = eval.cache.get_mut(&displacement_key).unwrap();
        entry.bounds = displacement.bounds_with(&Context::new(16)?)?;
        entry.precision = 16;
        assert!(!entry.bounds.is_singleton());
        let nodes = [(displacement_key, 42), (Rc::as_ptr(&point.node), 45)]
            .into_iter()
            .collect();
        let started = eval.progress().nodes_evaluated;
        eval.advance(
            60,
            Schedule::Local {
                nodes,
                prior_width: 0,
                highest: 45,
            },
            None,
        )?;
        assert_eq!(
            eval.cache
                .get(&displacement_key)
                .ok_or("missing displacement")?
                .precision,
            42
        );
        assert_eq!(eval.progress().nodes_evaluated - started, 2);
        Ok(())
    }

    #[test]
    fn paired_kernels_use_compatible_precision() -> Result<(), Box<dyn std::error::Error>> {
        let angle = Real::from_exact(Float::from(0.25))?;
        let sin = angle.clone().sin();
        let cos = angle.cos();
        let circle = &sin + &cos;
        let pi = [Real::pi(), Real::pi()];
        let constants = &pi[0] + &pi[1];
        let point = &circle + &constants;
        let mut eval = point.evaluator();
        eval.refine_with(&Context::new(16)?)?;
        let nodes = [
            (&sin, 48),
            (&cos, 28),
            (&pi[0], 48),
            (&pi[1], 28),
            (&circle, 16),
            (&constants, 16),
            (&point, 16),
        ]
        .into_iter()
        .map(|(x, p)| (Rc::as_ptr(&x.node), p))
        .collect();
        eval.advance(
            48,
            Schedule::Local {
                nodes,
                prior_width: 0,
                highest: 48,
            },
            None,
        )?;
        for (x, p) in [(&sin, 48), (&cos, 28), (&pi[0], 48), (&pi[1], 28)] {
            let entry = eval
                .cache
                .get(&Rc::as_ptr(&x.node))
                .ok_or("missing kernel result")?;
            assert_eq!(entry.precision, p);
            assert_eq!(entry.bounds, x.bounds_with(&Context::new(p)?)?);
        }
        let mut cx = Context::new(28)?;
        let prior_width = eval.bounds().unwrap().width_with(&mut cx)?;
        eval.refine_with(&cx)?;
        assert_eq!(eval.progress().precision, 28);
        let key = Rc::as_ptr(&point.node);
        let root = eval.cache.get(&key).ok_or("missing root")?;
        assert_eq!(eval.cache.uniform_precision(&key, root), 28);
        assert!(eval.bounds().unwrap().width_with(&mut cx)? < prior_width);
        Ok(())
    }
}

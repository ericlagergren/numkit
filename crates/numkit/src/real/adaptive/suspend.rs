//! Private pass continuations. The caller supplies every poll, so this
//! needs neither a task executor nor a waker that schedules one.

use alloc::{boxed::Box, rc::Rc};
use core::{
    cell::Cell,
    future::Future,
    panic::{RefUnwindSafe, UnwindSafe},
    pin::Pin,
    task::{Context, Poll, Waker},
};

use super::{Bounds, Cache, Height, Meter, Node, RealEndpoint, RealError, Schedule, SharedSeries};

/// Pin in the caller's frame to avoid passing the whole state machine by value.
macro_rules! run {
    ($future:expr $(,)?) => {
        $crate::real::adaptive::run_pinned(core::pin::pin!($future))
    };
}
pub(in crate::real) use run;

/// Poll an unrestricted kernel synchronously. Its meter cannot request a
/// pause. If an unexpected suspension occurs, no enclosure is certified.
pub(in crate::real) fn run_pinned<T>(
    future: Pin<&mut impl Future<Output = Result<T, RealError>>>,
) -> Result<T, RealError> {
    match poll(future) {
        Poll::Ready(result) => result,
        Poll::Pending => Err(RealError::Unresolved),
    }
}

/// Poll without scheduling work outside the call.
fn poll<F: Future + ?Sized>(future: Pin<&mut F>) -> Poll<F::Output> {
    future.poll(&mut Context::from_waker(Waker::noop()))
}

/// Result and scratch context from a completed pass.
type Completed<T> = (Result<Bounds<T>, RealError>, <T as RealEndpoint>::Context);

/// Own the graph, scratch context and cursor while they are borrowed by
/// the suspended pass. Only one pass can be active at a time.
pub(super) struct ActivePass<T: RealEndpoint> {
    /// The complete call stack from the graph traversal to a checkpoint.
    future: Pin<Box<dyn Future<Output = Completed<T>>>>,
    /// Budget for the next poll and its cumulative counters.
    meter: Rc<Meter>,
    /// Storage to recover completed nodes when the future is cancelled.
    returned: Rc<Cell<Cache<T>>>,
    /// Metadata for the prior certified root, available during a pause.
    pub(super) height: Option<Rc<Height>>,
    /// Output width before a local pass was scheduled.
    pub(super) prior_width: Option<i64>,
}

// Only an exclusive borrow can poll the continuation. The counters and
// cache handoff slot are internal to this pass. If polling unwinds, its
// owning call drops the pass without publishing an arithmetic result.
impl<T: RealEndpoint> RefUnwindSafe for ActivePass<T> {}
impl<T: RealEndpoint> UnwindSafe for ActivePass<T> {}

impl<T: RealEndpoint> ActivePass<T> {
    /// Move the existing node cache into a fresh continuation.
    pub(super) fn new(
        node: Rc<Node<T>>,
        mut cx: T::Context,
        meter: Meter,
        cache: Cache<T>,
        schedule: Schedule<T>,
    ) -> Self {
        let height = cache
            .get(&Rc::as_ptr(&node))
            .and_then(|root| root.height.clone());
        let returned = Rc::new(Cell::new(Cache::new()));
        let mut lease = CacheLease {
            cache,
            returned: returned.clone(),
        };
        let meter = Rc::new(meter);
        let counters = meter.clone();
        let prior_width = schedule.prior_width();
        let future = Box::pin(async move {
            let mut shared = SharedSeries::new();
            let result = node
                .pass(
                    &mut cx,
                    &counters,
                    lease.cache_mut(),
                    &mut shared,
                    &schedule,
                )
                .await;
            (result, cx)
        });
        Self {
            future,
            meter,
            returned,
            height,
            prior_width,
        }
    }

    /// Install the next slice and poll to the next pause or completion.
    pub(super) fn step(&mut self, units: Option<usize>) -> (super::Progress, Poll<Completed<T>>) {
        self.meter.budget.set(units);
        let result = poll(self.future.as_mut());
        (self.meter.progress.get(), result)
    }

    /// Drop borrowed scratch before reclaiming certified nodes.
    pub(super) fn into_cache(self) -> Cache<T> {
        drop(self.future);
        self.returned.take()
    }
}

/// Return the cache even when the current kernel has no valid enclosure.
struct CacheLease<T: RealEndpoint> {
    /// Completed nodes owned by the active pass.
    cache: Cache<T>,
    /// Handoff slot, read only after dropping the future.
    returned: Rc<Cell<Cache<T>>>,
}

impl<T: RealEndpoint> CacheLease<T> {
    /// Borrow the cache for the traversal.
    const fn cache_mut(&mut self) -> &mut Cache<T> {
        &mut self.cache
    }
}

impl<T: RealEndpoint> Drop for CacheLease<T> {
    fn drop(&mut self) {
        self.returned.set(core::mem::take(&mut self.cache));
    }
}

//! Node storage for both small expressions and large shared graphs.

use alloc::{collections::BTreeMap, vec::Vec};

use super::{Enclosed, Node, RealEndpoint};

/// Identity of a node in the expression owned by the evaluator.
type Key<T> = *const Node<T>;

/// The cached proofs and any additional precision information from local work.
pub(super) struct Cache<T: RealEndpoint> {
    /// When absent, the node's own precision applies to its non-exact dependencies.
    uniform: BTreeMap<Key<T>, usize>,
    /// The completed enclosures.
    entries: Entries<T>,
}

/// Bounded linear search avoids allocating a full tree node for a small
/// pass. Larger graphs retain logarithmic lookups.
enum Entries<T: RealEndpoint> {
    /// Compact storage for up to eleven enclosures.
    Small(Vec<(Key<T>, Enclosed<T>)>),
    /// Storage for the rest of the graph.
    Large(BTreeMap<Key<T>, Enclosed<T>>),
}

impl<T: RealEndpoint> Cache<T> {
    /// Start with no allocation.
    pub(super) const fn new() -> Self {
        Self {
            entries: Entries::Small(Vec::new()),
            uniform: BTreeMap::new(),
        }
    }

    /// Retrieve a completed node.
    pub(super) fn get(&self, key: &Key<T>) -> Option<&Enclosed<T>> {
        match &self.entries {
            Entries::Small(entries) => entries.iter().find(|(k, _)| k == key).map(|(_, e)| e),
            Entries::Large(entries) => entries.get(key),
        }
    }

    /// Remove the previous enclosure before trying to certify its replacement.
    pub(super) fn remove(&mut self, key: &Key<T>) -> Option<Enclosed<T>> {
        if !self.uniform.is_empty() {
            self.uniform.remove(key);
        }
        match &mut self.entries {
            Entries::Small(entries) => {
                let index = entries.iter().position(|(k, _)| k == key)?;
                Some(entries.swap_remove(index).1)
            }
            Entries::Large(entries) => entries.remove(key),
        }
    }

    /// Record an enclosure whose key is currently absent.
    pub(super) fn insert(&mut self, key: Key<T>, entry: Enclosed<T>, uniform: usize) {
        if uniform != entry.precision && !entry.bounds.is_singleton() {
            self.uniform.insert(key, uniform);
        }
        match &mut self.entries {
            Entries::Small(entries) if entries.len() < 11 => {
                if entries.len() == 8 {
                    entries.reserve_exact(3);
                }
                entries.push((key, entry));
            }
            Entries::Small(entries) => {
                let mut tree = BTreeMap::new();
                tree.extend(core::mem::take(entries));
                tree.insert(key, entry);
                self.entries = Entries::Large(tree);
            }
            Entries::Large(entries) => {
                entries.insert(key, entry);
            }
        }
    }

    /// Minimum working precision across the non-exact subtree.
    pub(super) fn uniform_precision(&self, key: &Key<T>, entry: &Enclosed<T>) -> usize {
        if self.uniform.is_empty() {
            entry.precision
        } else {
            self.uniform.get(key).copied().unwrap_or(entry.precision)
        }
    }

    /// Release exhausted precision overrides after uniform refinement.
    pub(super) fn release_empty_overrides(&mut self) {
        if self.uniform.is_empty() {
            self.uniform.clear();
        }
    }

    /// Number of currently certified nodes.
    pub(super) fn len(&self) -> usize {
        match &self.entries {
            Entries::Small(entries) => entries.len(),
            Entries::Large(entries) => entries.len(),
        }
    }

    /// Edit an existing enclosure in a test fixture.
    #[cfg(test)]
    pub(super) fn get_mut(&mut self, key: &Key<T>) -> Option<&mut Enclosed<T>> {
        match &mut self.entries {
            Entries::Small(entries) => entries.iter_mut().find(|(k, _)| k == key).map(|(_, e)| e),
            Entries::Large(entries) => entries.get_mut(key),
        }
    }
}

impl<T: RealEndpoint> Default for Cache<T> {
    fn default() -> Self {
        Self::new()
    }
}

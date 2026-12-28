//! BTreeMap::new_in is still unstable. Keep the default tree and use a
//! sorted vector for explicit allocators, preserving exponent order.
use alloc::{collections::BTreeMap, vec::Vec};
use core::alloc::Allocator;

use super::Bin;

/// Storage for the bins outside the most recently used exponent group.
#[derive(Clone, Debug)]
pub(super) enum Index<A: Allocator> {
    /// Default constructor, including internal reductions.
    Tree(BTreeMap<i64, Bin>),
    /// Explicit allocator, ordered by unique exponent keys.
    Sorted(Vec<(i64, Bin), A>),
}

impl<A: Allocator> Default for Index<A> {
    fn default() -> Self {
        Self::Tree(BTreeMap::new())
    }
}

impl<A: Allocator> Index<A> {
    /// Number of stored bins.
    pub(super) fn len(&self) -> usize {
        match self {
            Self::Tree(tree) => tree.len(),
            Self::Sorted(rows) => rows.len(),
        }
    }

    /// Whether finalization can skip joining the bins.
    pub(super) fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Test membership before merging with a bin limit.
    pub(super) fn contains_key(&self, key: &i64) -> bool {
        match self {
            Self::Tree(tree) => tree.contains_key(key),
            Self::Sorted(rows) => rows.binary_search_by_key(key, |row| row.0).is_ok(),
        }
    }

    /// Move a bin into the hot slot.
    pub(super) fn remove(&mut self, key: &i64) -> Option<Bin> {
        match self {
            Self::Tree(tree) => tree.remove(key),
            Self::Sorted(rows) => rows
                .binary_search_by_key(key, |row| row.0)
                .ok()
                .map(|i| rows.remove(i).1),
        }
    }

    /// Return the hot slot to the index. Its key is always absent.
    pub(super) fn insert(&mut self, key: i64, bin: Bin) {
        match self {
            Self::Tree(tree) => {
                tree.insert(key, bin);
            }
            Self::Sorted(rows) => {
                let i = rows.partition_point(|row| row.0 < key);
                rows.insert(i, (key, bin));
            }
        }
    }

    /// Read a merge source in key order.
    pub(super) fn iter(&self) -> impl Iterator<Item = (&i64, &Bin)> {
        let (tree, rows) = match self {
            Self::Tree(tree) => (Some(tree), None),
            Self::Sorted(rows) => (None, Some(rows)),
        };
        tree.into_iter()
            .flatten()
            .chain(rows.into_iter().flatten().map(|(k, v)| (k, v)))
    }

    /// Consume bins in exponent order for finalization.
    pub(super) fn into_values(self) -> impl Iterator<Item = Bin> {
        let (tree, rows) = match self {
            Self::Tree(tree) => (Some(tree), None),
            Self::Sorted(rows) => (None, Some(rows)),
        };
        tree.into_iter()
            .flatten()
            .chain(rows.into_iter().flatten())
            .map(|(_, v)| v)
    }
}

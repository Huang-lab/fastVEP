//! The cache of decoded blocks that every open database of a format shares.
//!
//! **Why shared (issue #75):** a cache used to be a fixed 32 MiB for each reader. In a dense source of
//! the whole genome, like SpliceAI, an 8 MiB block spans some 13 kbp, so a batch of coordinate-sorted
//! variants touches far more than four of them, and the threads that annotate it, each on a stretch of
//! its own, kept evicting one another's block and decoding it again: adding `spliceai.osa` to a run
//! made it about 45 times slower. One cache with one budget lets the readers that are in use for the
//! current chromosome have all of it, and bounds the memory however many per-chromosome files are open.
//! See [`crate::common::sa_cache_budget_bytes`].

use anyhow::{anyhow, Result};
use lru::LruCache;
use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

/// Bounds the number of blocks, so that the capacity of the `LruCache` is not a pathological size if
/// blocks were ever tiny. The budget in bytes is the real limit.
const MAX_BLOCKS: usize = 4096;

/// Which reader a block came from ([`next_reader_id`]), and where in its file it is.
pub(crate) type BlockKey = (u64, u64);

/// An id for a reader, so that two files with a block at one offset have two keys. Never given out
/// twice, so that what a dropped reader left in the cache is not taken for a new one's.
pub(crate) fn next_reader_id() -> u64 {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    NEXT.fetch_add(1, Ordering::Relaxed)
}

/// Decoded blocks, the least recently used of which are let go when their bytes exceed a budget.
pub(crate) struct BlockCache<V>(Mutex<ByteLru<V>>);

impl<V> BlockCache<V> {
    pub(crate) fn new(budget_bytes: usize) -> Self {
        Self(Mutex::new(ByteLru::new(budget_bytes)))
    }

    pub(crate) fn get(&self, key: BlockKey) -> Result<Option<Arc<V>>> {
        Ok(self.lock()?.get(key))
    }

    /// Keep `block`, which takes about `bytes` of memory.
    ///
    /// Two threads that missed the same block have both decoded it, and the second to arrive replaces
    /// an equal one.
    pub(crate) fn insert(&self, key: BlockKey, block: Arc<V>, bytes: usize) -> Result<()> {
        // The lock is released at the end of this statement, and what the block displaced is freed
        // after it. Dropping the last reference to a block frees a `String` for each of its tens of
        // thousands of records: on a profile of `annotate --acmg` over 112,000 ClinVar records with
        // ten threads, a third of the time in the per-variant loop was threads waiting for this lock
        // while one of them freed a block it had just evicted.
        let displaced = self.lock()?.put(key, block, bytes);
        drop(displaced);
        Ok(())
    }

    fn lock(&self) -> Result<std::sync::MutexGuard<'_, ByteLru<V>>> {
        self.0
            .lock()
            .map_err(|_| anyhow!("the cache of supplementary annotation blocks is poisoned"))
    }
}

/// The cache behind the lock.
///
/// Whatever leaves the `LruCache` leaves it by `pop`, `pop_lru` or `push`, which hand it back, so that
/// nothing is let go without `total_bytes` saying so.
struct ByteLru<V> {
    lru: LruCache<BlockKey, (Arc<V>, usize)>,
    total_bytes: usize,
    budget_bytes: usize,
}

impl<V> ByteLru<V> {
    fn new(budget_bytes: usize) -> Self {
        Self {
            lru: LruCache::new(NonZeroUsize::new(MAX_BLOCKS).expect("non-zero")),
            total_bytes: 0,
            budget_bytes,
        }
    }

    fn get(&mut self, key: BlockKey) -> Option<Arc<V>> {
        self.lru.get(&key).map(|(block, _)| Arc::clone(block))
    }

    /// Insert a block and hand back every block that it displaced, alive: see [`BlockCache::insert`].
    #[must_use = "dropping the displaced blocks frees them, which must happen after the lock is released"]
    fn put(&mut self, key: BlockKey, block: Arc<V>, bytes: usize) -> Vec<Arc<V>> {
        let mut displaced = Vec::new();
        let mut let_go = |total_bytes: &mut usize, (old, old_bytes): (Arc<V>, usize)| {
            *total_bytes = total_bytes.saturating_sub(old_bytes);
            displaced.push(old);
        };
        // An equal block that is there already goes first, so that the budget below is right.
        if let Some(old) = self.lru.pop(&key) {
            let_go(&mut self.total_bytes, old);
        }
        // Down to an empty cache and no further: a block larger than the whole budget is kept all the
        // same, or every thread that asks for it would decode it again.
        while self.total_bytes.saturating_add(bytes) > self.budget_bytes {
            match self.lru.pop_lru() {
                Some((_, old)) => let_go(&mut self.total_bytes, old),
                None => break,
            }
        }
        // `push` hands back the block it let go if the cache was at `MAX_BLOCKS`.
        if let Some((_, old)) = self.lru.push(key, (block, bytes)) {
            let_go(&mut self.total_bytes, old);
        }
        self.total_bytes = self.total_bytes.saturating_add(bytes);
        displaced
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_least_recently_used_block_goes_when_the_budget_is_exceeded() {
        let mut cache = ByteLru::new(250);
        assert!(cache.put((0, 0), Arc::new("a"), 100).is_empty());
        assert!(cache.put((0, 1), Arc::new("b"), 100).is_empty());
        // `a` is used, which leaves `b` the one that has not been for longest
        assert!(cache.get((0, 0)).is_some());
        let displaced = cache.put((0, 2), Arc::new("c"), 100);
        assert_eq!(displaced, [Arc::new("b")], "the eviction is handed back");
        assert!(cache.get((0, 1)).is_none());
        assert!(cache.get((0, 0)).is_some() && cache.get((0, 2)).is_some());
        assert_eq!(cache.total_bytes, 200);
    }

    /// Freeing a block under the lock stalls every other thread, so what is displaced has to reach the
    /// caller alive: the caller has the only reference, which it could not if the cache had dropped
    /// its own.
    #[test]
    fn a_displaced_block_is_handed_back_and_not_freed() {
        let mut cache = ByteLru::new(150);
        let first = Arc::new("a");
        let weak = Arc::downgrade(&first);
        assert!(cache.put((0, 0), first, 100).is_empty());
        let mut displaced = cache.put((0, 1), Arc::new("b"), 100);
        assert_eq!(displaced.len(), 1);
        let block = displaced.pop().unwrap();
        assert_eq!(Arc::strong_count(&block), 1, "the only reference");
        assert!(weak.upgrade().is_some(), "still alive");
        drop(block);
        assert!(
            weak.upgrade().is_none(),
            "and freed when the caller lets go"
        );

        // Replacing a block under its own key hands the old one back too, and counts it once.
        assert_eq!(
            cache.put((0, 1), Arc::new("c"), 120),
            [Arc::new("b")],
            "the one replaced"
        );
        assert_eq!(cache.total_bytes, 120);
    }

    /// Otherwise the threads that query one such block would each decode it, again and again.
    #[test]
    fn a_block_larger_than_the_budget_is_kept() {
        let mut cache = ByteLru::new(50);
        assert!(cache.put((0, 0), Arc::new("a"), 1000).is_empty());
        assert!(cache.get((0, 0)).is_some());
        // and does not stay for good
        assert_eq!(cache.put((0, 1), Arc::new("b"), 10), [Arc::new("a")]);
        assert_eq!(cache.total_bytes, 10);
    }

    /// The number of blocks is bounded as well, and a block that goes for that reason is accounted for
    /// like any other.
    #[test]
    fn a_block_that_goes_for_the_number_of_them_is_handed_back_too() {
        let mut cache = ByteLru::new(usize::MAX);
        for i in 0..MAX_BLOCKS as u64 {
            assert!(cache.put((0, i), Arc::new(i), 1).is_empty());
        }
        let next = MAX_BLOCKS as u64;
        assert_eq!(cache.put((0, next), Arc::new(next), 1), [Arc::new(0)]);
        assert_eq!(cache.total_bytes, MAX_BLOCKS);
    }

    #[test]
    fn two_readers_do_not_see_each_others_blocks() {
        let (one, two) = (next_reader_id(), next_reader_id());
        let cache = BlockCache::new(10_000);
        cache.insert((one, 0), Arc::new("one"), 100).unwrap();
        cache.insert((two, 0), Arc::new("two"), 100).unwrap();
        assert_eq!(*cache.get((one, 0)).unwrap().unwrap(), "one");
        assert_eq!(*cache.get((two, 0)).unwrap().unwrap(), "two");
        assert!(cache.get((one, 1)).unwrap().is_none());
    }
}

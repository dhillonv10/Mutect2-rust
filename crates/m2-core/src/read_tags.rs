//! [engine-b] The few read tags that code far from the reader needs.
//!
//! `Read` has no tag storage. While one of the users below is on, the reader records these tags per record in a
//! table keyed by read name and flags; the table is trimmed behind the genotyped regions ([`evict_before`]), which
//! bounds it to the reads of the regions in flight.
//!
//! * [`ULTIMA`]: `si` and `rq`, for `--mutect3-dataset-mode ULTIMA` (`FeaturizedReadSets.featurize`);
//! * [`PILEUP`]: `NM` and the presence of `SA`, for `--pileup-detection-bad-read-tolerance`
//!   (`PileupBasedAlleles.isBadPileupRead`).

use std::collections::{HashMap, VecDeque};
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::Mutex;

pub const ULTIMA: u8 = 1;
pub const PILEUP: u8 = 2;

/// The recorded tags of one record (`None` = the tag is absent, Java `null`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tags {
    /// `getAttributeAsInteger("si")`
    pub si: Option<i32>,
    /// `getAttributeAsFloat("rq")`
    pub rq: Option<f32>,
    /// `getAttributeAsInteger("NM")`
    pub nm: Option<i32>,
    /// `hasAttribute("SA")`
    pub has_sa: bool,
}

#[derive(Default)]
struct Table {
    /// (name, flags) -> the records with that name and flags: (tid, start, tags)
    map: HashMap<(String, u16), Vec<(i32, i64, Tags)>>,
    /// reading (= coordinate) order
    order: VecDeque<(i32, i64, String, u16)>,
}
static WANTED: AtomicU8 = AtomicU8::new(0);
static TABLE: Mutex<Option<Table>> = Mutex::new(None);

/// Turn the recording on for one of the users.
pub fn want(what: u8) {
    let mut guard = TABLE.lock().unwrap();
    if guard.is_none() { *guard = Some(Table::default()); }
    WANTED.fetch_or(what, Ordering::Release);
}
/// The users that are on (0 = none).
#[inline] pub fn wanted() -> u8 { WANTED.load(Ordering::Relaxed) }

/// Called by the reader for every decoded record.
pub fn record(name: &str, flags: u16, tid: i32, start: i64, tags: Tags) {
    let mut guard = TABLE.lock().unwrap();
    let Some(t) = guard.as_mut() else { return };
    t.map.entry((name.to_string(), flags)).or_default().push((tid, start, tags));
    t.order.push_back((tid, start, name.to_string(), flags));
}

/// The tags of the record of this read at `(tid, start)`; of its first record when there is none there (the read
/// was clipped or realigned since).
pub fn get(name: &str, flags: u16, tid: i32, start: i64) -> Tags {
    let guard = TABLE.lock().unwrap();
    let Some(records) = guard.as_ref().and_then(|t| t.map.get(&(name.to_string(), flags))) else { return Tags::default() };
    records.iter().find(|r| (r.0, r.1) == (tid, start)).or(records.first()).map(|r| r.2).unwrap_or_default()
}

/// Forget the records read before `(tid, start)` (in reading order; unmapped records end the scan).
pub fn evict_before(tid: i32, start: i64) {
    let mut guard = TABLE.lock().unwrap();
    let Some(t) = guard.as_mut() else { return };
    while let Some(front) = t.order.front() {
        if front.0 < 0 || (front.0, front.1) >= (tid, start) { break; }
        let (ftid, fstart, name, flags) = t.order.pop_front().unwrap();
        let key = (name, flags);
        if let Some(records) = t.map.get_mut(&key) {
            if let Some(i) = records.iter().position(|r| (r.0, r.1) == (ftid, fstart)) { records.remove(i); }
            if records.is_empty() { t.map.remove(&key); }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn records_are_found_and_evicted_in_reading_order() {
        want(PILEUP);
        let tags = |nm| Tags { nm: Some(nm), ..Default::default() };
        record("read_tags_test_a", 99, 0, 100, tags(1));
        record("read_tags_test_a", 99, 0, 5000, tags(2));
        record("read_tags_test_b", 147, 0, 300, tags(3));
        assert_eq!(get("read_tags_test_a", 99, 0, 5000).nm, Some(2));
        // an unknown position falls back to the first record of the read
        assert_eq!(get("read_tags_test_a", 99, 0, 101).nm, Some(1));
        assert_eq!(get("read_tags_test_c", 99, 0, 100), Tags::default());
        evict_before(0, 301);
        assert_eq!(get("read_tags_test_a", 99, 0, 100).nm, Some(2));
        assert_eq!(get("read_tags_test_b", 147, 0, 300), Tags::default());
    }
}

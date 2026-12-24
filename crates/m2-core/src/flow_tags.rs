//! [engine-b] Where the flow tags of a read travel.

//! Flow-based likelihood engines (`--likelihood-calculation-engine FlowBased / FlowBasedHMM`) need the
//! `tp` (and `t0`) tags of the reads. `Read` has no tag storage, so while this switch is on the reader stores the
//! `tp` bytes in `Read::base_ins_quals` and the phred values of `t0` (or `NO_T0`) in `Read::base_del_quals`
//! instead of the BI / BD qualities, which no flow code path reads. They are clipped with the bases, exactly like
//! GATK clips these tags (`SAMRecordToGATKReadAdapter.hardClipAttributes`).

use std::sync::atomic::{AtomicBool, Ordering};
static ENABLED: AtomicBool = AtomicBool::new(false);
/// marks an absent `t0` tag
pub const NO_T0: u8 = 0xFF;
/// marks a read of the vestigial `ti` format (no `tp` tag): `Read::base_ins_quals` holds the `ti` bytes and every
/// element of `Read::base_del_quals` is this value. The sparse `kr` format is kept in `read_tags` instead, because
/// its arrays are not per base and are not clipped with the read.
pub const TI_FORMAT: u8 = 0xFE;
pub fn enable() { ENABLED.store(true, Ordering::Relaxed); }
#[inline] pub fn enabled() -> bool { ENABLED.load(Ordering::Relaxed) }


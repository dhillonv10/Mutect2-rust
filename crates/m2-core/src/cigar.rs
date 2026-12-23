//! Port of GATK `utils/read/CigarBuilder.java` and `utils/read/CigarUtils.java` (GATK 4.6.1.0),
//! plus htsjdk `Cigar.isValid`.
//!
//! Error convention (whole crate): where the Java code throws (`Utils.validate`, `IllegalArgumentException`,
//! `GATKException`, NPE ...) the Rust port panics with a similar message, because in GATK such an exception
//! aborts the run. `CigarBuilder` additionally offers a non-panicking `try_make`.
//!
//! `CigarUtils.calculateCigar` is NOT here (needs Smith-Waterman; ported by the assembly crate).

use crate::types::{Cigar, CigarElement, CigarOp};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Section { LeftHardClip, LeftSoftClip, Middle, RightSoftClip, RightHardClip }

/// Which end of a read / cigar (GATK `Tail`, `ClippingTail`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tail { Left, Right }

/// GATK `CigarBuilder.Result`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CigarBuilderResult {
    pub cigar: Cigar,
    pub leading_deletion_bases_removed: i32,
    pub trailing_deletion_bases_removed: i32,
}

/// GATK `CigarBuilder`: merges consecutive identical operators, drops zero-length elements, removes leading and
/// trailing deletions (unless constructed with `new(false)`), shifts deletions left of adjacent insertions and
/// validates the `[H][S] middle [S][H]` structure.
#[derive(Clone, Debug)]
pub struct CigarBuilder {
    elements: Vec<CigarElement>,
    last_operator: Option<CigarOp>,
    section: Section,
    remove_deletions_at_ends: bool,
    leading_deletion_bases_removed: i32,
    trailing_deletion_bases_removed: i32,
    trailing_deletion_bases_removed_in_make: i32,
    error: Option<&'static str>,
}

impl Default for CigarBuilder { fn default() -> Self { CigarBuilder::new(true) } }

impl CigarBuilder {
    /// `new CigarBuilder(removeDeletionsAtEnds)`; the Java no-arg constructor is `new(true)` / `default()`.
    pub fn new(remove_deletions_at_ends: bool) -> Self {
        CigarBuilder {
            elements: Vec::new(), last_operator: None, section: Section::LeftHardClip, remove_deletions_at_ends,
            leading_deletion_bases_removed: 0, trailing_deletion_bases_removed: 0, trailing_deletion_bases_removed_in_make: 0,
            error: None,
        }
    }

    /// `CigarBuilder.add(CigarElement)`. An ordering violation (Java: IllegalStateException thrown from add) is
    /// recorded and reported by `try_make` / panics in `make`; the offending element is not added.
    pub fn add(&mut self, element: CigarElement) -> &mut Self {
        if element.len == 0 || self.error.is_some() { return self; }
        let operator = element.op;
        let n = self.elements.len();

        // skip a deletion after clipping ie at the beginning of the read
        // note the edge case of a deletion following a leading insertion, which we also skip
        if self.remove_deletions_at_ends && operator == CigarOp::D {
            match self.last_operator {
                None => { self.leading_deletion_bases_removed += element.len as i32; return self; }
                Some(l) if l.is_clipping() => { self.leading_deletion_bases_removed += element.len as i32; return self; }
                Some(CigarOp::I) if n == 1 || self.elements[n - 2].op.is_clipping() => {
                    self.leading_deletion_bases_removed += element.len as i32; return self;
                }
                _ => {}
            }
        }

        if let Err(e) = self.advance_section_and_validate_cigar_order(operator) { self.error = Some(e); return self; }

        // merge consecutive elements with the same operator
        if Some(operator) == self.last_operator {
            self.elements[n - 1].len += element.len;
        } else {
            match self.last_operator {
                None => { self.elements.push(element); self.last_operator = Some(operator); }
                Some(last) if operator.is_clipping() => {
                    // if we have just started clipping on the right and realize the last operator was a deletion, remove it
                    // if we have just started clipping on the right and the last two operators were a deletion and insertion, remove the deletion
                    if self.remove_deletions_at_ends && !last.consumes_read() && !last.is_clipping() {
                        self.trailing_deletion_bases_removed += self.elements[n - 1].len as i32;
                        self.elements[n - 1] = element;
                        self.last_operator = Some(operator);
                    } else if self.remove_deletions_at_ends && self.last_two_elements_were_deletion_and_insertion() {
                        self.trailing_deletion_bases_removed += self.elements[n - 2].len as i32;
                        self.elements[n - 2] = self.elements[n - 1];
                        self.elements[n - 1] = element;
                        // NB: as in Java, lastOperator is left as INSERTION here.
                    } else {
                        self.elements.push(element);
                        self.last_operator = Some(operator);
                    }
                }
                Some(CigarOp::I) if operator == CigarOp::D => {
                    // shift deletions to the left of insertions; lastOperator remains an insertion
                    if n > 1 && self.elements[n - 2].op == CigarOp::D {
                        self.elements[n - 2].len += element.len;
                    } else {
                        self.elements.insert(n - 1, element);
                    }
                }
                Some(_) => { self.elements.push(element); self.last_operator = Some(operator); }
            }
        }
        self
    }

    fn last_two_elements_were_deletion_and_insertion(&self) -> bool {
        let n = self.elements.len();
        self.last_operator == Some(CigarOp::I) && n > 1 && self.elements[n - 2].op == CigarOp::D
    }

    /// `CigarBuilder.addAll`
    pub fn add_all<'a, I: IntoIterator<Item = &'a CigarElement>>(&mut self, elements: I) -> &mut Self {
        for e in elements { self.add(*e); }
        self
    }

    /// `CigarBuilder.make(allowEmpty)` without panicking: `Err(msg)` where Java would throw.
    pub fn try_make(&mut self, allow_empty: bool) -> Result<Cigar, &'static str> {
        if let Some(e) = self.error { return Err(e); }
        if self.section == Section::LeftSoftClip && self.elements[0].op == CigarOp::S {
            return Err("cigar is completely soft-clipped");
        }
        self.trailing_deletion_bases_removed_in_make = 0;
        let n = self.elements.len();
        if self.remove_deletions_at_ends && self.last_operator == Some(CigarOp::D) {
            // (as in Java, lastOperator is not updated)
            self.trailing_deletion_bases_removed_in_make = self.elements[n - 1].len as i32;
            self.elements.pop();
        } else if self.remove_deletions_at_ends && self.last_two_elements_were_deletion_and_insertion() {
            self.trailing_deletion_bases_removed_in_make = self.elements[n - 2].len as i32;
            self.elements.remove(n - 2);
        }
        if !allow_empty && self.elements.is_empty() {
            return Err("No cigar elements left after removing leading and trailing deletions.");
        }
        Ok(self.elements.clone())
    }

    /// `CigarBuilder.make(allowEmpty)`; panics where Java throws.
    pub fn make_allow_empty(&mut self, allow_empty: bool) -> Cigar {
        match self.try_make(allow_empty) { Ok(c) => c, Err(e) => panic!("CigarBuilder: {e}") }
    }

    /// `CigarBuilder.make()` (== `make(false)`); panics where Java throws.
    pub fn make(&mut self) -> Cigar { self.make_allow_empty(false) }

    fn advance_section_and_validate_cigar_order(&mut self, operator: CigarOp) -> Result<(), &'static str> {
        match operator {
            CigarOp::H => {
                if matches!(self.section, Section::LeftSoftClip | Section::Middle | Section::RightSoftClip) {
                    self.section = Section::RightHardClip;
                }
            }
            CigarOp::S => {
                if self.section == Section::RightHardClip { return Err("cigar has already reached its right hard clip"); }
                if self.section == Section::LeftHardClip { self.section = Section::LeftSoftClip; }
                else if self.section == Section::Middle { self.section = Section::RightSoftClip; }
            }
            _ => {
                if matches!(self.section, Section::RightSoftClip | Section::RightHardClip) { return Err("cigar has already reached right clip"); }
                if matches!(self.section, Section::LeftHardClip | Section::LeftSoftClip) { self.section = Section::Middle; }
            }
        }
        Ok(())
    }

    /// `getLeadingDeletionBasesRemoved()`
    pub fn leading_deletion_bases_removed(&self) -> i32 { self.leading_deletion_bases_removed }
    /// `getTrailingDeletionBasesRemoved()` (removed before or during the last `make`)
    pub fn trailing_deletion_bases_removed(&self) -> i32 { self.trailing_deletion_bases_removed + self.trailing_deletion_bases_removed_in_make }

    /// `makeAndRecordDeletionsRemovedResult()`
    pub fn make_and_record_deletions_removed_result(&mut self) -> CigarBuilderResult {
        let cigar = self.make();
        CigarBuilderResult { cigar, leading_deletion_bases_removed: self.leading_deletion_bases_removed(), trailing_deletion_bases_removed: self.trailing_deletion_bases_removed() }
    }
}

// ---------------------------------------------------------------------------------------------------------
// CigarUtils
// ---------------------------------------------------------------------------------------------------------

/// `CigarUtils.invertCigar`
pub fn invert_cigar(cigar: &[CigarElement]) -> Cigar { cigar.iter().rev().copied().collect() }

/// `CigarUtils.countRefBasesAndClips(elems, cigarStartIndex, cigarEndIndex)` (end exclusive)
pub fn count_ref_bases_and_clips(elems: &[CigarElement], cigar_start_index: usize, cigar_end_index: usize) -> i32 {
    count_ref_bases_and_maybe_also_clips(elems, cigar_start_index, cigar_end_index, true, true)
}
/// `CigarUtils.countRefBasesAndSoftClips`
pub fn count_ref_bases_and_soft_clips(elems: &[CigarElement], cigar_start_index: usize, cigar_end_index: usize) -> i32 {
    count_ref_bases_and_maybe_also_clips(elems, cigar_start_index, cigar_end_index, true, false)
}
fn count_ref_bases_and_maybe_also_clips(elems: &[CigarElement], s: usize, e: usize, soft: bool, hard: bool) -> i32 {
    assert!(e <= elems.len() && s <= e, "invalid index:0 -{}", elems.len());
    elems[s..e].iter().filter(|el| el.op.consumes_ref() || (soft && el.op == CigarOp::S) || (hard && el.op == CigarOp::H)).map(|el| el.len as i32).sum()
}

/// `CigarUtils.removeClipsAndPadding`
pub fn remove_clips_and_padding(cigar: &[CigarElement]) -> Cigar {
    cigar.iter().filter(|e| !matches!(e.op, CigarOp::S | CigarOp::H | CigarOp::P)).copied().collect()
}

/// `CigarUtils.containsNOperator`
pub fn contains_n_operator(cigar: &[CigarElement]) -> bool { cigar.iter().any(|e| e.op == CigarOp::N) }

/// htsjdk `Cigar.isValid(null, -1) == null`, i.e. the cigar has no SAM-spec validation errors.
pub fn is_valid(c: &[CigarElement]) -> bool {
    if c.is_empty() { return true; }
    let is_real = |op: CigarOp| matches!(op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::I | CigarOp::D | CigarOp::N);
    let n = c.len();
    let mut seen_real = false;
    for i in 0..n {
        let e = c[i];
        if e.len == 0 { return false; }
        let op = e.op;
        if op.is_clipping() {
            if op == CigarOp::H {
                if i != 0 && i != n - 1 { return false; }
            } else if i == 0 || i == n - 1 {
                // soft clip at either end is fine
            } else if i == 1 {
                if n == 3 && c[2].op == CigarOp::H {
                    // S both one from the beginning and one from the end
                } else if c[0].op != CigarOp::H { return false; }
            } else if i == n - 2 {
                if c[n - 1].op != CigarOp::H { return false; }
            } else { return false; }
        } else if is_real(op) {
            seen_real = true;
            if op.is_indel() {
                for nx in &c[i + 1..] {
                    let nop = nx.op;
                    if (is_real(nop) && !nop.is_indel()) || nop == CigarOp::P { break; }
                    if nop.is_indel() && op == nop { return false; }
                }
            }
        } else if op == CigarOp::P {
            if i == 0 {
                // allowed
            } else if i == n - 1 { return false; }
            else if !is_real(c[i - 1].op) || !is_real(c[i + 1].op) { return false; }
        }
    }
    seen_real
}

/// `CigarUtils.isGood`: valid per SAM spec, no consecutive I/D elements, does not start or end with a deletion
/// (ignoring clips).
pub fn is_good(c: &[CigarElement]) -> bool {
    if !is_valid(c) { return false; }
    !(has_consecutive_indels(c) || starts_or_ends_with_deletion_ignoring_clips(c))
}
fn has_consecutive_indels(elems: &[CigarElement]) -> bool {
    let mut prev = false;
    for e in elems {
        let is_indel = e.op.is_indel();
        if prev && is_indel { return true; }
        prev = is_indel;
    }
    false
}
fn starts_or_ends_with_deletion_ignoring_clips(elems: &[CigarElement]) -> bool {
    for e in elems { if e.op == CigarOp::D { return true; } else if !e.op.is_clipping() { break; } }
    for e in elems.iter().rev() { if e.op == CigarOp::D { return true; } else if !e.op.is_clipping() { break; } }
    false
}

/// `CigarUtils.countUnclippedReadBases`: read length including hard and soft clips.
pub fn count_unclipped_read_bases(cigar: &[CigarElement]) -> i32 {
    cigar.iter().filter(|e| e.op.is_clipping() || e.op.consumes_read()).map(|e| e.len as i32).sum()
}

/// `CigarUtils.countClippedBases(cigar, tail, typeOfClip)`
pub fn count_clipped_bases_tail_op(cigar: &[CigarElement], tail: Tail, type_of_clip: CigarOp) -> i32 {
    assert!(type_of_clip.is_clipping(), "typeOfClip must be a clipping operator");
    let size = cigar.len();
    if size < 2 {
        assert!(size == 1 && !cigar[0].op.is_clipping(), "cigar is empty or completely clipped.");
        return 0;
    }
    let mut result = 0;
    for n in 0..size {
        let e = cigar[if tail == Tail::Left { n } else { size - n - 1 }];
        if !e.op.is_clipping() { return result; }
        else if e.op == type_of_clip { result += e.len as i32; }
    }
    panic!("Input cigar {} is completely clipped.", crate::types::cigar_to_string(cigar));
}
/// `CigarUtils.countClippedBases(cigar, tail)` (soft + hard)
pub fn count_clipped_bases_tail(cigar: &[CigarElement], tail: Tail) -> i32 {
    count_clipped_bases_tail_op(cigar, tail, CigarOp::S) + count_clipped_bases_tail_op(cigar, tail, CigarOp::H)
}
/// `CigarUtils.countClippedBases(cigar, clippingType)` (both ends)
pub fn count_clipped_bases_op(cigar: &[CigarElement], clipping_type: CigarOp) -> i32 {
    count_clipped_bases_tail_op(cigar, Tail::Left, clipping_type) + count_clipped_bases_tail_op(cigar, Tail::Right, clipping_type)
}
/// `CigarUtils.countClippedBases(cigar)` (soft + hard, both ends)
pub fn count_clipped_bases(cigar: &[CigarElement]) -> i32 {
    count_clipped_bases_tail(cigar, Tail::Left) + count_clipped_bases_tail(cigar, Tail::Right)
}

/// `CigarUtils.countAlignedBases`: total length of M/=/X elements.
pub fn count_aligned_bases(cigar: &[CigarElement]) -> i32 { cigar.iter().filter(|e| e.op.is_alignment()).map(|e| e.len as i32).sum() }

/// `CigarUtils.revertSoftClips`: S -> M, normalised through a `CigarBuilder`.
pub fn revert_soft_clips(original: &[CigarElement]) -> Cigar {
    let mut b = CigarBuilder::new(true);
    for e in original { b.add(if e.op == CigarOp::S { CigarElement::new(e.len, CigarOp::M) } else { *e }); }
    b.make()
}

/// `CigarUtils.clipCigar(cigar, start, stop, clippingOperator)`: clip read-base indices `[start, stop)`.
pub fn clip_cigar(cigar: &[CigarElement], start: i32, stop: i32, clipping_operator: CigarOp) -> Cigar {
    assert!(clipping_operator.is_clipping(), "Not a clipping operator");
    let clip_left = start == 0;
    let mut new_cigar = CigarBuilder::new(true);
    let mut element_start: i32 = 0;
    for element in cigar {
        let operator = element.op;
        let len = element.len as i32;
        if operator == CigarOp::H { new_cigar.add(*element); continue; }
        let element_end = element_start + if operator.consumes_read() { len } else { 0 };
        if element_end <= start || element_start >= stop {
            // edge case: deletions at edge of clipping are meaningless and we skip them
            if operator.consumes_read() || (element_start != start && element_start != stop) { new_cigar.add(*element); }
        } else {
            let unclipped_length = if clip_left { element_end - stop } else { start - element_start };
            let clipped_length = len - unclipped_length;
            if unclipped_length <= 0 {
                if operator.consumes_read() { new_cigar.add(CigarElement::new(element.len, clipping_operator)); }
            } else if clip_left {
                new_cigar.add(CigarElement::new(clipped_length as u32, clipping_operator));
                new_cigar.add(CigarElement::new(unclipped_length as u32, operator));
            } else {
                new_cigar.add(CigarElement::new(unclipped_length as u32, operator));
                new_cigar.add(CigarElement::new(clipped_length as u32, clipping_operator));
            }
        }
        element_start = element_end;
    }
    new_cigar.make()
}

/// `CigarUtils.alignmentStartShift(cigar, numClipped)`: how far right the alignment start moves when the first
/// `num_clipped` read bases are clipped.
pub fn alignment_start_shift(cigar: &[CigarElement], num_clipped: i32) -> i32 {
    let mut ref_bases_clipped = 0;
    let mut element_start = 0;
    for element in cigar {
        let operator = element.op;
        let len = element.len as i32;
        if operator == CigarOp::H { continue; }
        let element_end = element_start + if operator.consumes_read() { len } else { 0 };
        if element_end <= num_clipped {
            ref_bases_clipped += if operator.consumes_ref() { len } else { 0 };
        } else if element_start < num_clipped {
            let clipped_length = num_clipped - element_start;
            ref_bases_clipped += if operator.consumes_ref() { clipped_length } else { 0 };
            break;
        }
        element_start = element_end;
    }
    ref_bases_clipped
}

/// `CigarUtils.computeAssociatedDistOnRead(cigar, start, refDist, backward)`
pub fn compute_associated_dist_on_read(cigar: &[CigarElement], start: i32, ref_dist: i32, backward: bool) -> i32 {
    assert!(ref_dist > 0 && start > 0, "start {start} or distance {ref_dist} is non-positive.");
    let elements: Cigar = if backward { invert_cigar(cigar) } else { cigar.to_vec() };
    let read_length: i32 = elements.iter().map(|ce| if ce.op.consumes_read() { ce.len as i32 } else { 0 }).sum();
    let read_bases_to_skip = if backward { read_length - start } else { start - 1 };
    let mut read_bases_consumed = 0;
    let mut ref_bases_consumed = 0;
    for element in &elements {
        let len = element.len as i32;
        let before = read_bases_consumed;
        read_bases_consumed += if element.op.consumes_read() { len } else { 0 };
        if read_bases_consumed <= read_bases_to_skip { continue; }
        ref_bases_consumed += if element.op.consumes_ref() { len - (read_bases_to_skip - before).max(0) } else { 0 };
        if ref_bases_consumed >= ref_dist {
            let excess = (ref_bases_consumed - ref_dist).max(0);
            return read_bases_consumed - read_bases_to_skip - if element.op.consumes_read() { excess } else { 0 };
        }
    }
    panic!("Cigar {} does not contain at least {ref_dist} reference bases past read start {start}.", crate::types::cigar_to_string(cigar));
}

/// `CigarUtils.convertTerminalInsertionToSoftClip`
pub fn convert_terminal_insertion_to_soft_clip(cigar: &[CigarElement]) -> Cigar {
    let n_el = cigar.len();
    if n_el < 2 { return cigar.to_vec(); }
    let mut b = CigarBuilder::new(true);
    for n in 0..n_el {
        let e = cigar[n];
        if e.op != CigarOp::I { b.add(e); }
        else if n == 0 || n == n_el - 1 { b.add(CigarElement::new(e.len, CigarOp::S)); }
        else if cigar[n - 1].op.is_clipping() || cigar[n + 1].op.is_clipping() { b.add(CigarElement::new(e.len, CigarOp::S)); }
        else { b.add(e); }
    }
    b.make()
}

//! Emulation of the pieces of `java.util.HashMap` / `String.hashCode` that determine iteration orders GATK
//! results depend on (`Collectors.groupingBy` in `AlleleLikelihoods.groupEvidence`).

use std::cmp::Ordering;

/// A key with a Java `hashCode()` and, like a `Comparable` Java key, a `compareTo` that is `Equal` exactly for
/// equal keys (HashMap tree bins order colliding keys with it).
pub trait JavaHashKey {
    fn java_hash_code(&self) -> i32;
    fn java_compare_to(&self, other: &Self) -> Ordering;
}

/// `String.hashCode()`: `s[0]*31^(n-1) + ... + s[n-1]` over UTF-16 code units.
pub fn java_string_hash(s: &str) -> i32 {
    let mut h: i32 = 0;
    if s.is_ascii() {
        for &b in s.as_bytes() {
            h = h.wrapping_mul(31).wrapping_add(b as i32);
        }
    } else {
        for u in s.encode_utf16() {
            h = h.wrapping_mul(31).wrapping_add(u as i32);
        }
    }
    h
}

/// `String.compareTo` ordering (lexicographic over UTF-16 code units).
pub fn java_string_compare(a: &str, b: &str) -> Ordering {
    if a.is_ascii() && b.is_ascii() { a.as_bytes().cmp(b.as_bytes()) } else { a.encode_utf16().cmp(b.encode_utf16()) }
}

impl JavaHashKey for String {
    fn java_hash_code(&self) -> i32 { java_string_hash(self) }
    fn java_compare_to(&self, other: &Self) -> Ordering { java_string_compare(self, other) }
}
impl JavaHashKey for &str {
    fn java_hash_code(&self) -> i32 { java_string_hash(self) }
    fn java_compare_to(&self, other: &Self) -> Ordering { java_string_compare(self, other) }
}
/// `Integer`: `hashCode()` is the value itself.
impl JavaHashKey for i32 {
    fn java_hash_code(&self) -> i32 { *self }
    fn java_compare_to(&self, other: &Self) -> Ordering { self.cmp(other) }
}

const TREEIFY_THRESHOLD: usize = 8;
const UNTREEIFY_THRESHOLD: usize = 6;
const MIN_TREEIFY_CAPACITY: usize = 64;

/// Simulates a `java.util.HashMap` (default capacity 16, load factor 0.75) that is populated exclusively through
/// `computeIfAbsent`, which is what `Collectors.groupingBy(f)` does, and reports the iteration order of the
/// distinct keys.
///
/// Returns, in `HashMap.values()` iteration order, the index (into `keys`) of the first occurrence of every
/// distinct key. Modelled after OpenJDK 17/21 `HashMap`: hash spreading, `computeIfAbsent` resizing *before*
/// the insertion when `size > threshold`, insertion of new nodes at the *head* of list bins, order-preserving
/// bin splitting on resize, the extra resize triggered by a bin reaching 8 nodes while the table has fewer than
/// 64 buckets, and tree bins (red-black tree insertion order, `moveRootToFront`, re-treeification /
/// untreeification on split).
pub fn java_grouping_by_order<K: JavaHashKey>(keys: &[K]) -> Vec<usize> {
    let hashes: Vec<i32> = keys.iter().map(|k| k.java_hash_code()).collect();
    java_grouping_by_order_by(&hashes, |a, b| keys[a].java_compare_to(&keys[b])).0
}

#[derive(Clone, Copy)]
struct TreeNode {
    parent: usize,
    left: usize,
    right: usize,
    red: bool,
}
const NIL: usize = usize::MAX;

#[derive(Default, Clone)]
struct Bin {
    /// node ids (= index of the first occurrence of the key) in `next`-chain order
    chain: Vec<usize>,
    is_tree: bool,
}

struct Sim<'a, F: Fn(usize, usize) -> Ordering> {
    /// spread hash of every element
    hash: Vec<i32>,
    compare: &'a F,
    table: Vec<Bin>,
    threshold: usize,
    size: usize,
    /// tree links per node id (only meaningful for nodes in tree bins)
    nodes: Vec<TreeNode>,
}

impl<'a, F: Fn(usize, usize) -> Ordering> Sim<'a, F> {
    /// direction of `x` relative to tree node `p`: hash first (signed), then `compareTo`
    fn dir(&self, x: usize, p: usize) -> Ordering {
        self.hash[x].cmp(&self.hash[p]).then_with(|| (self.compare)(x, p))
    }

    fn rotate_left(&mut self, mut root: usize, p: usize) -> usize {
        if p != NIL {
            let r = self.nodes[p].right;
            if r != NIL {
                let rl = self.nodes[r].left;
                self.nodes[p].right = rl;
                if rl != NIL { self.nodes[rl].parent = p; }
                let pp = self.nodes[p].parent;
                self.nodes[r].parent = pp;
                if pp == NIL { root = r; self.nodes[r].red = false; }
                else if self.nodes[pp].left == p { self.nodes[pp].left = r; }
                else { self.nodes[pp].right = r; }
                self.nodes[r].left = p;
                self.nodes[p].parent = r;
            }
        }
        root
    }

    fn rotate_right(&mut self, mut root: usize, p: usize) -> usize {
        if p != NIL {
            let l = self.nodes[p].left;
            if l != NIL {
                let lr = self.nodes[l].right;
                self.nodes[p].left = lr;
                if lr != NIL { self.nodes[lr].parent = p; }
                let pp = self.nodes[p].parent;
                self.nodes[l].parent = pp;
                if pp == NIL { root = l; self.nodes[l].red = false; }
                else if self.nodes[pp].right == p { self.nodes[pp].right = l; }
                else { self.nodes[pp].left = l; }
                self.nodes[l].right = p;
                self.nodes[p].parent = l;
            }
        }
        root
    }

    /// `HashMap.TreeNode.balanceInsertion`
    fn balance_insertion(&mut self, mut root: usize, mut x: usize) -> usize {
        self.nodes[x].red = true;
        loop {
            let mut xp = self.nodes[x].parent;
            if xp == NIL {
                self.nodes[x].red = false;
                return x;
            }
            if !self.nodes[xp].red { return root; }
            let mut xpp = self.nodes[xp].parent;
            if xpp == NIL { return root; }
            let xppl = self.nodes[xpp].left;
            if xp == xppl {
                let xppr = self.nodes[xpp].right;
                if xppr != NIL && self.nodes[xppr].red {
                    self.nodes[xppr].red = false;
                    self.nodes[xp].red = false;
                    self.nodes[xpp].red = true;
                    x = xpp;
                } else {
                    if x == self.nodes[xp].right {
                        x = xp;
                        root = self.rotate_left(root, x);
                        xp = self.nodes[x].parent;
                        xpp = if xp == NIL { NIL } else { self.nodes[xp].parent };
                    }
                    if xp != NIL {
                        self.nodes[xp].red = false;
                        if xpp != NIL {
                            self.nodes[xpp].red = true;
                            root = self.rotate_right(root, xpp);
                        }
                    }
                }
            } else if xppl != NIL && self.nodes[xppl].red {
                self.nodes[xppl].red = false;
                self.nodes[xp].red = false;
                self.nodes[xpp].red = true;
                x = xpp;
            } else {
                if x == self.nodes[xp].left {
                    x = xp;
                    root = self.rotate_right(root, x);
                    xp = self.nodes[x].parent;
                    xpp = if xp == NIL { NIL } else { self.nodes[xp].parent };
                }
                if xp != NIL {
                    self.nodes[xp].red = false;
                    if xpp != NIL {
                        self.nodes[xpp].red = true;
                        root = self.rotate_left(root, xpp);
                    }
                }
            }
        }
    }

    /// Inserts `x` below `root` as a leaf; returns its parent.
    fn tree_insert_leaf(&mut self, root: usize, x: usize) -> usize {
        let mut p = root;
        loop {
            let le = self.dir(x, p) != Ordering::Greater;
            let next = if le { self.nodes[p].left } else { self.nodes[p].right };
            if next == NIL {
                self.nodes[x] = TreeNode { parent: p, left: NIL, right: NIL, red: true };
                if le { self.nodes[p].left = x } else { self.nodes[p].right = x }
                return p;
            }
            p = next;
        }
    }

    fn root_of(&self, mut n: usize) -> usize {
        while self.nodes[n].parent != NIL { n = self.nodes[n].parent; }
        n
    }

    /// `TreeNode.treeify` on the chain of a bin + `moveRootToFront`
    fn treeify(&mut self, chain: &mut Vec<usize>) {
        let mut root = NIL;
        for &x in chain.iter() {
            if root == NIL {
                self.nodes[x] = TreeNode { parent: NIL, left: NIL, right: NIL, red: false };
                root = x;
            } else {
                self.tree_insert_leaf(root, x);
                root = self.balance_insertion(root, x);
            }
        }
        move_root_to_front(chain, root);
    }

    fn resize(&mut self) {
        if self.table.is_empty() {
            self.table = vec![Bin::default(); 16];
            self.threshold = 12;
            return;
        }
        let old_cap = self.table.len();
        let mut new_table = vec![Bin::default(); old_cap << 1];
        let old = std::mem::take(&mut self.table);
        for (j, bin) in old.into_iter().enumerate() {
            if bin.chain.is_empty() { continue; }
            let (mut lo, mut hi) = (Vec::new(), Vec::new());
            for &e in &bin.chain {
                if (self.hash[e] as u32 as usize) & old_cap == 0 { lo.push(e) } else { hi.push(e) }
            }
            if !bin.is_tree {
                new_table[j].chain = lo;
                new_table[j + old_cap].chain = hi;
            } else {
                // TreeNode.split
                let (lo_empty, hi_empty) = (lo.is_empty(), hi.is_empty());
                for (mut list, other_empty, idx) in [(lo, hi_empty, j), (hi, lo_empty, j + old_cap)] {
                    if list.is_empty() { continue; }
                    let mut is_tree = false;
                    if list.len() > UNTREEIFY_THRESHOLD {
                        is_tree = true;
                        // (if the other list is empty the bin is already treeified and is kept as is)
                        if !other_empty { self.treeify(&mut list); }
                    }
                    new_table[idx] = Bin { chain: list, is_tree };
                }
            }
        }
        self.table = new_table;
        // newThr = oldThr << 1 (equal to newCap * 0.75 for these capacities)
        self.threshold <<= 1;
    }

    /// `computeIfAbsent(key of element i)`; returns the node id holding the key.
    fn compute_if_absent(&mut self, i: usize) -> usize {
        if self.size > self.threshold || self.table.is_empty() {
            self.resize();
        }
        let n = self.table.len();
        let idx = (n - 1) & (self.hash[i] as u32 as usize);
        let hash_i = self.hash[i];
        if let Some(&found) = self.table[idx].chain.iter().find(|&&e| self.hash[e] == hash_i && (self.compare)(e, i) == Ordering::Equal) {
            return found;
        }
        if self.table[idx].is_tree {
            // putTreeVal
            let mut chain = std::mem::take(&mut self.table[idx].chain);
            let root = self.root_of(chain[0]);
            let xp = self.tree_insert_leaf(root, i);
            let pos = chain.iter().position(|&e| e == xp).expect("parent must be in the chain");
            chain.insert(pos + 1, i);
            let new_root = self.balance_insertion(root, i);
            move_root_to_front(&mut chain, new_root);
            self.table[idx].chain = chain;
        } else {
            let bin_count = self.table[idx].chain.len();
            self.table[idx].chain.insert(0, i);
            if bin_count >= TREEIFY_THRESHOLD - 1 {
                // treeifyBin
                if n < MIN_TREEIFY_CAPACITY {
                    self.resize();
                } else {
                    let mut chain = std::mem::take(&mut self.table[idx].chain);
                    self.treeify(&mut chain);
                    self.table[idx] = Bin { chain, is_tree: true };
                }
            }
        }
        self.size += 1;
        i
    }
}

/// `TreeNode.moveRootToFront`
fn move_root_to_front(chain: &mut Vec<usize>, root: usize) {
    if chain.first() != Some(&root) {
        let pos = chain.iter().position(|&e| e == root).expect("root must be in the chain");
        chain.remove(pos);
        chain.insert(0, root);
    }
}

/// [`java_grouping_by_order`] on precomputed `hashCode()` values; `compare(i, j)` is the keys' `compareTo`
/// (`Equal` iff element `i` and `j` have the same key). Returns `(order, group_of)`: the first-occurrence
/// indices in iteration order, and for every element the position of its group in that order.
pub fn java_grouping_by_order_by<F: Fn(usize, usize) -> Ordering>(hash_codes: &[i32], compare: F) -> (Vec<usize>, Vec<usize>) {
    let n = hash_codes.len();
    let mut sim = Sim {
        hash: hash_codes.iter().map(|&h| h ^ ((h as u32) >> 16) as i32).collect(),
        compare: &compare,
        table: Vec::new(),
        threshold: 0,
        size: 0,
        nodes: vec![TreeNode { parent: NIL, left: NIL, right: NIL, red: false }; n],
    };
    let mut first_of = Vec::with_capacity(n);
    for i in 0..n {
        first_of.push(sim.compute_if_absent(i));
    }
    let order: Vec<usize> = sim.table.iter().flat_map(|bin| bin.chain.iter().copied()).collect();
    let mut group_of_first = vec![usize::MAX; n];
    for (g, &first) in order.iter().enumerate() {
        group_of_first[first] = g;
    }
    let group_of = first_of.iter().map(|&f| group_of_first[f]).collect();
    (order, group_of)
}

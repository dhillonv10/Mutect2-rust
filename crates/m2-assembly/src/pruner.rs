//! `ChainPruner` + `AdaptiveChainPruner` (the Mutect2 default; `LowWeightChainPruner` is only used with
//! `--disable-adaptive-pruning` and is not ported).

use crate::graph::{bases_compare, EId, Graph, VId};
use crate::javamath::java_double_compare;
use m2_math::somatic_likelihoods::log_likelihood_ratio_constant_error;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// `Path<V, E>` as produced by `ChainPruner.findChain`
#[derive(Clone, Debug)]
pub struct Chain {
    pub edges: Vec<EId>,
    pub first_vertex: VId,
    pub last_vertex: VId,
}

/// `AdaptiveChainPruner` arguments
#[derive(Clone, Copy, Debug)]
pub struct AdaptiveChainPruner {
    pub initial_error_probability: f64,
    pub log_odds_threshold: f64,
    pub seeding_log_odds_threshold: f64,
    pub max_unpruned_variants: i32,
}

/// `ChainPruner.findAllChains(graph)`
pub fn find_all_chains(g: &Graph) -> Vec<Chain> {
    let mut chain_starts: std::collections::VecDeque<VId> = g.get_sources().into();
    let mut chains = Vec::new();
    let mut already_seen = vec![false; g.vertex_capacity()];
    for &v in &chain_starts { already_seen[v as usize] = true; }
    while let Some(chain_start) = chain_starts.pop_front() {
        for &out_edge in g.out_edges(chain_start) {
            let chain = find_chain(out_edge, g);
            let chain_end = chain.last_vertex;
            chains.push(chain);
            if !already_seen[chain_end as usize] {
                chain_starts.push_back(chain_end);
                already_seen[chain_end as usize] = true;
            }
        }
    }
    chains
}

/// `ChainPruner.findChain(startEdge, graph)`
fn find_chain(start_edge: EId, g: &Graph) -> Chain {
    let mut edges = vec![start_edge];
    let first_vertex = g.source(start_edge);
    let mut last_vertex = g.target(start_edge);
    loop {
        // chain ends if: 1) no out edges; 2) multiple out edges; 3) multiple in edges; 4) cycle back to start of chain
        let out = g.out_edges(last_vertex);
        if out.len() != 1 || g.in_degree(last_vertex) > 1 || last_vertex == first_vertex { break; }
        let next_edge = out[0];
        edges.push(next_edge);
        last_vertex = g.target(next_edge);
    }
    Chain { edges, first_vertex, last_vertex }
}

/// `Path.getBases()`: `graph.getAdditionalSequence(v)` of the first vertex (the whole kmer only if it is a
/// source, otherwise its last base) followed by that of every further vertex
fn chain_bases(g: &Graph, c: &Chain) -> Vec<u8> {
    let mut b = g.additional_sequence(c.first_vertex, g.is_source(c.first_vertex)).to_vec();
    for &e in &c.edges { let t = g.target(e); b.extend_from_slice(g.additional_sequence(t, g.is_source(t))); }
    b
}

struct QueueEntry<'a> { chain: u32, score: f64, seq: u64, g: &'a Graph, chains: &'a [Chain] }
impl QueueEntry<'_> {
    /// the Java comparator: -score ascending, then first vertex sequence, then chain bases
    fn java_cmp(&self, o: &Self) -> Ordering {
        java_double_compare(-self.score, -o.score)
            .then_with(|| if self.chain == o.chain { Ordering::Equal } else {
                bases_compare(self.g.seq(self.chains[self.chain as usize].first_vertex), self.g.seq(self.chains[o.chain as usize].first_vertex))
                    .then_with(|| bases_compare(&chain_bases(self.g, &self.chains[self.chain as usize]), &chain_bases(self.g, &self.chains[o.chain as usize])))
            })
            // not in Java (heap order of exact ties is arbitrary there): chain index, then insertion order
            .then_with(|| self.chain.cmp(&o.chain))
            .then_with(|| self.seq.cmp(&o.seq))
    }
}
impl PartialEq for QueueEntry<'_> { fn eq(&self, o: &Self) -> bool { self.java_cmp(o) == Ordering::Equal } }
impl Eq for QueueEntry<'_> {}
impl PartialOrd for QueueEntry<'_> { fn partial_cmp(&self, o: &Self) -> Option<Ordering> { Some(self.cmp(o)) } }
impl Ord for QueueEntry<'_> { fn cmp(&self, o: &Self) -> Ordering { o.java_cmp(self) } } // BinaryHeap is a max-heap

impl AdaptiveChainPruner {
    /// `pruneLowWeightChains(graph)` minus the vertex clean-up: returns the edges to remove (the caller removes
    /// them and then calls its own `removeSingletonOrphanVertices`).
    pub fn edges_to_prune(&self, g: &Graph) -> Vec<EId> {
        let chains = find_all_chains(g);
        let to_remove = self.chains_to_remove(g, &chains);
        to_remove.iter().flat_map(|&c| chains[c].edges.iter().copied()).collect()
    }

    /// `chainsToRemove(chains)`: indices into `chains`
    pub fn chains_to_remove(&self, g: &Graph, chains: &[Chain]) -> Vec<usize> {
        if chains.is_empty() { return Vec::new(); }
        let probable_error_chains = self.likely_error_chains(chains, g, self.initial_error_probability);
        let error_count: i32 = probable_error_chains.iter().map(|&c| g.mult(*chains[c].edges.last().unwrap())).sum();
        let total_bases: i32 = chains.iter().map(|c| c.edges.iter().map(|&e| g.mult(e)).sum::<i32>()).sum();
        let error_rate = error_count as f64 / total_bases as f64;
        self.likely_error_chains(chains, g, error_rate).into_iter().filter(|&c| !chains[c].edges.iter().any(|&e| g.is_ref(e))).collect()
    }

    /// `likelyErrorChains(chains, graph, errorRate)`
    fn likely_error_chains<'a>(&self, chains: &'a [Chain], g: &'a Graph, error_rate: f64) -> Vec<usize> {
        let n = g.vertex_capacity();
        let log_odds: Vec<(f64, f64)> = chains.iter().map(|c| chain_log_odds(c, g, error_rate)).collect();
        // Multimap<V, Path>: per-vertex chain lists in insertion order
        let mut seedable_count = vec![0u32; n];
        let mut good_incoming: Vec<Vec<u32>> = vec![Vec::new(); n];
        let mut good_outgoing: Vec<Vec<u32>> = vec![Vec::new(); n];
        for (i, chain) in chains.iter().enumerate() {
            let (left, right) = log_odds[i];
            let first_is_ref = g.is_ref(chain.edges[0]);
            if right >= self.log_odds_threshold || first_is_ref { good_incoming[chain.last_vertex as usize].push(i as u32); }
            if left >= self.log_odds_threshold || first_is_ref { good_outgoing[chain.first_vertex as usize].push(i as u32); }
            // seed-worthy chains must pass the more stringent seeding log odds threshold on both sides
            // in addition to that, we only seed from vertices with multiple such chains incoming or outgoing (see below)
            if right >= self.seeding_log_odds_threshold && left >= self.seeding_log_odds_threshold {
                seedable_count[chain.first_vertex as usize] += 1;
                seedable_count[chain.last_vertex as usize] += 1;
            }
        }

        let mut seq = 0u64;
        let mut heap: BinaryHeap<QueueEntry<'a>> = BinaryHeap::new();
        let mut push = |heap: &mut BinaryHeap<QueueEntry<'a>>, chain: u32, score: f64| { seq += 1; heap.push(QueueEntry { chain, score, seq, g, chains }); };

        // seed the subgraph of good chains with the max-weight chain and all chains with good log odds from junction vertices
        let max_weight_chain = get_max_weight_chain(chains, g);
        push(&mut heap, max_weight_chain as u32, f64::INFINITY);
        let mut processed = vec![false; n]; // vertices whose incident chains have already been enqueued
        // Java iterates the key set of a HashMap-backed multimap here; everything pushed goes through the priority
        // queue, so the order is irrelevant
        for vertex in 0..n {
            if seedable_count[vertex] > 2 {
                for &c in &good_outgoing[vertex] { push(&mut heap, c, log_odds[c as usize].0); }
                for &c in &good_incoming[vertex] { push(&mut heap, c, log_odds[c as usize].1); }
                processed[vertex] = true;
            }
        }

        let mut good_chain = vec![false; chains.len()];
        let mut has_outgoing_good_chain = vec![false; n];
        let mut variant_count = 0i32;

        // starting from the high-confidence seed vertices, grow the "good" subgraph along chains with good log odds,
        // discovering good chains as we go.
        while variant_count <= self.max_unpruned_variants {
            let Some(entry) = heap.pop() else { break };
            let ci = entry.chain as usize;
            if good_chain[ci] { continue; }
            good_chain[ci] = true;
            let chain = &chains[ci];
            // When we add an outgoing chain starting from a vertex with other good outgoing chains, we have found a new variant
            let new_variant = has_outgoing_good_chain[chain.first_vertex as usize];
            has_outgoing_good_chain[chain.first_vertex as usize] = true;
            if new_variant { variant_count += 1; }
            // check whether we've gone over the max unpruned variant count for this graph
            if new_variant && variant_count > self.max_unpruned_variants { continue; }
            for vertex in [chain.first_vertex, chain.last_vertex] {
                if !processed[vertex as usize] {
                    for &c in &good_outgoing[vertex as usize] { push(&mut heap, c, log_odds[c as usize].0); }
                    for &c in &good_incoming[vertex as usize] { push(&mut heap, c, log_odds[c as usize].1); }
                    processed[vertex as usize] = true;
                }
            }
        }
        (0..chains.len()).filter(|&c| !good_chain[c]).collect()
    }
}

/// `getMaxWeightChain(chains)`: `Stream.max` keeps the earlier of equal elements
fn get_max_weight_chain(chains: &[Chain], g: &Graph) -> usize {
    let key = |c: &Chain| c.edges.iter().map(|&e| g.mult(e)).max().unwrap_or(0);
    let mut best = 0usize;
    let mut best_key = key(&chains[0]);
    for (i, c) in chains.iter().enumerate().skip(1) {
        let k = key(c);
        let cmp = best_key.cmp(&k)
            .then_with(|| chains[best].edges.len().cmp(&c.edges.len()))
            .then_with(|| bases_compare(g.seq(chains[best].first_vertex), g.seq(c.first_vertex)));
        // reduce((a, b) -> compare(a, b) >= 0 ? a : b)
        if cmp == Ordering::Less { best = i; best_key = k; }
    }
    best
}

/// `chainLogOdds(chain, graph, errorRate)`: left and right log odds
fn chain_log_odds(chain: &Chain, g: &Graph, error_rate: f64) -> (f64, f64) {
    let left_total: i32 = g.out_edges(chain.first_vertex).iter().map(|&e| g.mult(e)).sum();
    let right_total: i32 = g.in_edges(chain.last_vertex).iter().map(|&e| g.mult(e)).sum();
    let left_multiplicity = g.mult(chain.edges[0]);
    let right_multiplicity = g.mult(*chain.edges.last().unwrap());
    let left = if g.is_source(chain.first_vertex) { 0.0 } else { log_likelihood_ratio_constant_error(left_total - left_multiplicity, left_multiplicity, error_rate) };
    let right = if g.is_sink(chain.last_vertex) { 0.0 } else { log_likelihood_ratio_constant_error(right_total - right_multiplicity, right_multiplicity, error_rate) };
    (left, right)
}

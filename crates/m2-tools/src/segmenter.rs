//! GATK `KernelSegmenter` (`tools.copynumber.utils.segmentation`) and `PersistenceOptimizer`
//! (`tools.copynumber.utils.optimization`), as used by `ContaminationSegmenter`.

use crate::commons::singular_value_decomposition;
use m2_filter::jmath;
use m2_math::random::JavaRandom;

const RANDOM_SEED: i64 = 1216;
const EPSILON: f64 = 1e-10;

/// `PersistenceOptimizer(data).getMinimaIndices()`: indices of the local minima sorted by decreasing topological
/// persistence; the first element is the global minimum.
pub fn persistence_minima_indices(data: &[f64]) -> Vec<usize> {
    assert!(!data.is_empty());
    let mut sorted_indices: Vec<usize> = (0..data.len()).collect();
    sorted_indices.sort_by(|&a, &b| data[a].total_cmp(&data[b])); // stable, like List.sort
    let pairs = find_extrema_pairs(data, &sorted_indices);
    let mut minima = Vec::with_capacity(pairs.len() + 1);
    minima.push(sorted_indices[0]);
    minima.extend(pairs.iter().map(|p| p.0));
    minima
}

struct Component {
    left_index: usize,
    right_index: usize,
    min_index: usize,
    min_value: f64,
}

/// (minIndex, persistence) of `ExtremaPair(data, i1, i2)`
fn extrema_pair(data: &[f64], i1: usize, i2: usize) -> (usize, f64) {
    let (min_index, max_index) = if data[i1] > data[i2] {
        (i2, i1)
    } else if data[i1] < data[i2] {
        (i1, i2)
    } else if i1 < i2 {
        (i1, i2)
    } else {
        (i2, i1)
    };
    (min_index, data[max_index] - data[min_index])
}

fn find_extrema_pairs(data: &[f64], sorted_indices: &[usize]) -> Vec<(usize, f64)> {
    const NO_COLOR: usize = usize::MAX;
    let n = data.len();
    if n == 1 {
        return Vec::new();
    }
    let mut components: Vec<Component> = Vec::with_capacity(n);
    let mut colors = vec![NO_COLOR; n];
    let mut pairs: Vec<(usize, f64)> = Vec::new();
    fn create(data: &[f64], components: &mut Vec<Component>, colors: &mut [usize], index: usize) {
        colors[index] = components.len();
        components.push(Component { left_index: index, right_index: index, min_index: index, min_value: data[index] });
    }
    fn extend(components: &mut [Component], colors: &mut [usize], c: usize, index: usize) {
        if index + 1 == components[c].left_index {
            components[c].left_index = index;
        } else if index >= 1 && index - 1 == components[c].right_index {
            components[c].right_index = index;
        }
        colors[index] = c;
    }
    for &index in sorted_indices {
        if index == 0 {
            if colors[index + 1] == NO_COLOR {
                create(data, &mut components, &mut colors, index);
            } else {
                let c = colors[index + 1];
                extend(&mut components, &mut colors, c, index);
            }
            continue;
        } else if index == n - 1 {
            if colors[index - 1] == NO_COLOR {
                create(data, &mut components, &mut colors, index);
            } else {
                let c = colors[index - 1];
                extend(&mut components, &mut colors, c, index);
            }
            continue;
        }
        let left = colors[index - 1];
        let right = colors[index + 1];
        if left == NO_COLOR && right == NO_COLOR {
            create(data, &mut components, &mut colors, index);
        } else if left != NO_COLOR && right == NO_COLOR {
            extend(&mut components, &mut colors, left, index);
        } else if left == NO_COLOR && right != NO_COLOR {
            extend(&mut components, &mut colors, right, index);
        } else {
            if components[right].min_value < components[left].min_value {
                pairs.push(extrema_pair(data, components[left].min_index, index));
            } else {
                pairs.push(extrema_pair(data, components[right].min_index, index));
            }
            // mergeComponents
            let (keep, merge) = if components[left].min_value < components[right].min_value {
                (left, right)
            } else if components[left].min_value > components[right].min_value {
                (right, left)
            } else if left < right {
                (left, right)
            } else {
                (right, left)
            };
            colors[components[merge].left_index] = keep;
            colors[components[merge].right_index] = keep;
            if components[keep].min_index > components[merge].min_index {
                components[keep].left_index = components[merge].left_index;
            } else {
                components[keep].right_index = components[merge].right_index;
            }
            colors[index] = colors[index - 1];
        }
    }
    // sorted by descending persistence, stable
    pairs.sort_by(|a, b| b.1.total_cmp(&a.1));
    pairs
}

/// N x p matrix, row-major
pub type Matrix = Vec<Vec<f64>>;

struct Cost {
    d: f64,
    w: Vec<f64>,
    v: f64,
    c: f64,
}

/// `KernelSegmenter.calculateSegmentCost`
fn calculate_segment_cost(start: usize, end: usize, z: &Matrix, diag: &[f64]) -> Cost {
    let n = z.len();
    let p = z[0].len();
    let mut d = diag[start];
    let mut w = z[start].clone();
    // Arrays.stream(W).map(w -> w * w).sum()
    let mut v = jmath::stream_sum(w.iter().map(|x| x * x));
    let indices: Vec<usize> = if start <= end { (start + 1..end + 1).collect() } else { (start + 1..n).chain(0..end + 1).collect() };
    for &tau in &indices {
        d += diag[tau];
        let mut z_dot_w = 0.0;
        for j in 0..p {
            z_dot_w += z[tau][j] * w[j];
            w[j] += z[tau][j];
        }
        v += 2.0 * z_dot_w + diag[tau];
    }
    let c = d - v / (indices.len() as f64 + 1.0);
    Cost { d, w, v, c }
}

/// `KernelSegmenter.calculateWindowCosts`
fn calculate_window_costs(z: &Matrix, diag: &[f64], window_size: usize) -> Vec<f64> {
    let n = z.len();
    let p = z[0].len();
    let center0 = 0usize;
    let mut start = (center0 + n + 1 - window_size) % n;
    let mut end = (center0 + window_size) % n;
    let left = calculate_segment_cost(start, center0, z, diag);
    let right = calculate_segment_cost(center0 + 1, end, z, diag);
    let total = calculate_segment_cost(start, end, z, diag);
    let (mut left_d, mut left_w, mut left_v) = (left.d, left.w, left.v);
    let (mut right_d, mut right_w, mut right_v) = (right.d, right.w, right.v);
    let (mut total_d, mut total_w, mut total_v) = (total.d, total.w, total.v);
    let mut window_costs = vec![0.0; n];
    window_costs[center0] = left.c + right.c - total.c;
    let recip = 1.0 / window_size as f64;
    // one "remove a point" / "add a point" update of (D, W, V)
    let update = |d: &mut f64, w: &mut [f64], v: &mut f64, idx: usize, add: bool| {
        let mut z_dot_w = 0.0;
        if add {
            *d += diag[idx];
            for j in 0..p {
                z_dot_w += z[idx][j] * w[j];
                w[j] += z[idx][j];
            }
            *v += 2.0 * z_dot_w + diag[idx];
        } else {
            *d -= diag[idx];
            for j in 0..p {
                z_dot_w += z[idx][j] * w[j];
                w[j] -= z[idx][j];
            }
            *v += -2.0 * z_dot_w + diag[idx];
        }
    };
    for center in 0..n {
        let center_next = (center + 1) % n;
        let end_next = (end + 1) % n;
        update(&mut left_d, &mut left_w, &mut left_v, start, false);
        update(&mut left_d, &mut left_w, &mut left_v, center_next, true);
        let left_c = left_d - left_v * recip;
        update(&mut right_d, &mut right_w, &mut right_v, center_next, false);
        update(&mut right_d, &mut right_w, &mut right_v, end_next, true);
        let right_c = right_d - right_v * recip;
        update(&mut total_d, &mut total_w, &mut total_v, start, false);
        update(&mut total_d, &mut total_w, &mut total_v, end_next, true);
        let total_c = total_d - 0.5 * total_v * recip;
        window_costs[center_next] = left_c + right_c - total_c;
        start = (start + 1) % n;
        end = end_next;
    }
    window_costs
}

/// `KernelSegmenter.calculateReducedObservationMatrix`; `kernel(i, j)` is the kernel of data points i and j.
fn calculate_reduced_observation_matrix(rng: &mut JavaRandom, n_data: usize, kernel: &dyn Fn(usize, usize) -> f64, dimension: usize) -> Matrix {
    let num_sub = dimension.min(n_data);
    let sub: Vec<usize> = if num_sub == n_data { (0..n_data).collect() } else { (0..num_sub).map(|_| rng.next_int_bound(n_data as i32) as usize).collect() };
    let mut k = vec![vec![0.0; num_sub]; num_sub];
    for i in 0..num_sub {
        for j in 0..i {
            let value = kernel(sub[i], sub[j]);
            k[i][j] = value;
            k[j][i] = value;
        }
        k[i][i] = kernel(sub[i], sub[i]);
    }
    let svd = singular_value_decomposition(k);
    let inv_sqrt: Vec<f64> = svd.singular_values.iter().map(|x| x.sqrt()).map(|x| 1.0 / (x + EPSILON)).collect();
    let mut sub_u = vec![vec![0.0; num_sub]; num_sub];
    for i in 0..num_sub {
        for j in 0..num_sub {
            sub_u[i][j] = svd.u[i][j] * inv_sqrt[j];
        }
    }
    // reducedKernelMatrix.multiply(subKernelUMatrix)
    let mut out = vec![vec![0.0; num_sub]; n_data];
    let mut row = vec![0.0; num_sub];
    for (i, out_row) in out.iter_mut().enumerate() {
        for (j, r) in row.iter_mut().enumerate() {
            *r = kernel(i, sub[j]);
        }
        for (col, o) in out_row.iter_mut().enumerate() {
            let mut sum = 0.0;
            for (l, r) in row.iter().enumerate() {
                sum += r * sub_u[l][col];
            }
            *o = sum;
        }
    }
    out
}

/// `KernelSegmenter.selectChangepoints`
fn select_changepoints(candidates: &[usize], max_num_changepoints: usize, linear: f64, log_linear: f64, z: &Matrix, diag: &[f64]) -> Vec<usize> {
    let num_data = z.len();
    let penalties: Vec<f64> = (0..=max_num_changepoints)
        .map(|c| linear * c as f64 + log_linear * c as f64 * jmath::log(num_data as f64 / (c as f64 + EPSILON)))
        .collect();
    let mut distinct: Vec<usize> = candidates.to_vec();
    distinct.sort();
    distinct.dedup();
    let mut starts: Vec<usize> = vec![0];
    starts.extend(distinct.iter().map(|&i| (i + 1).min(num_data - 1)));
    let mut ends: Vec<usize> = distinct.clone();
    ends.push(num_data - 1);
    let num_segments = starts.len();
    let seg_cost = |s: usize, e: usize| calculate_segment_cost(s, e, z, diag).c;
    // (start, end, cost)
    let mut segments: Vec<(usize, usize, f64)> = (0..num_segments).map(|i| (starts[i], ends[i], seg_cost(starts[i], ends[i]))).collect();
    let mut total_costs: Vec<f64> = vec![jmath::stream_sum(segments.iter().map(|s| s.2))];
    let mut pair_costs: Vec<f64> = (0..num_segments - 1).map(|i| segments[i].2 + segments[i + 1].2).collect();
    let mut merged_costs: Vec<f64> = (0..num_segments - 1).map(|i| seg_cost(starts[i], ends[i + 1])).collect();
    let mut merging_costs: Vec<f64> = (0..num_segments - 1).map(|i| pair_costs[i] - merged_costs[i]).collect();
    let mut changepoints: Vec<usize> = Vec::new();
    for _ in 0..num_segments - 1 {
        // costs.indexOf(Collections.max(costs)): first index of the maximum
        let mut idx = 0;
        for (i, c) in merging_costs.iter().enumerate() {
            if c.total_cmp(&merging_costs[idx]) == std::cmp::Ordering::Greater {
                idx = i;
            }
        }
        let new_cost = merged_costs[idx];
        let new_start = segments[idx].0;
        let mergepoint = segments[idx].1;
        let new_end = segments[idx + 1].1;
        segments.remove(idx);
        segments.remove(idx);
        segments.insert(idx, (new_start, new_end, new_cost));
        pair_costs.remove(idx);
        merged_costs.remove(idx);
        merging_costs.remove(idx);
        if idx > 0 {
            pair_costs[idx - 1] = segments[idx - 1].2 + segments[idx].2;
            merged_costs[idx - 1] = seg_cost(segments[idx - 1].0, new_end);
            merging_costs[idx - 1] = pair_costs[idx - 1] - merged_costs[idx - 1];
        }
        if idx < segments.len() - 1 {
            pair_costs[idx] = segments[idx].2 + segments[idx + 1].2;
            merged_costs[idx] = seg_cost(new_start, segments[idx + 1].1);
            merging_costs[idx] = pair_costs[idx] - merged_costs[idx];
        }
        total_costs.insert(0, jmath::stream_sum(segments.iter().map(|s| s.2)));
        changepoints.insert(0, mergepoint);
    }
    let effective_max = max_num_changepoints.min(changepoints.len());
    let with_penalty: Vec<f64> = (0..=effective_max).map(|i| total_costs[i] + penalties[i]).collect();
    let mut best = 0;
    for (i, c) in with_penalty.iter().enumerate() {
        if c.total_cmp(&with_penalty[best]) == std::cmp::Ordering::Less {
            best = i;
        }
    }
    changepoints.truncate(best);
    changepoints
}

/// `new KernelSegmenter<>(data).findChangepoints(maxNumChangepoints, kernel, dimension, windowSizes, linear,
/// logLinear, ChangepointSortOrder.INDEX)` for `n_data` points whose kernel is `kernel(i, j)`.
pub fn find_changepoints(n_data: usize, kernel: &dyn Fn(usize, usize) -> f64, max_num_changepoints: usize, dimension: usize, window_sizes: &[usize], linear: f64, log_linear: f64) -> Vec<usize> {
    if max_num_changepoints == 0 || n_data == 0 {
        return Vec::new();
    }
    let mut rng = JavaRandom::new(RANDOM_SEED);
    let z = calculate_reduced_observation_matrix(&mut rng, n_data, kernel, dimension);
    // MathUtils.square(row.getNorm())
    let diag: Vec<f64> = z
        .iter()
        .map(|row| {
            let mut sum = 0.0;
            for a in row {
                sum += a * a;
            }
            let norm = sum.sqrt();
            norm * norm
        })
        .collect();
    let mut candidates: Vec<usize> = Vec::new();
    for &ws in window_sizes {
        if 2 * ws > n_data {
            continue;
        }
        let costs = calculate_window_costs(&z, &diag, ws);
        let mut minima = persistence_minima_indices(&costs);
        // List.remove(Object): first occurrence
        if let Some(i) = minima.iter().position(|&x| x == 0) {
            minima.remove(i);
        }
        if let Some(i) = minima.iter().position(|&x| x == n_data - 1) {
            minima.remove(i);
        }
        candidates.extend(minima.iter().take(max_num_changepoints));
    }
    let mut cps = select_changepoints(&candidates, max_num_changepoints, linear, log_linear, &z, &diag);
    cps.sort();
    cps
}

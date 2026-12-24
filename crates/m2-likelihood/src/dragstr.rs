//! DRAGstr PairHMM scores (`--dragstr-params-path`): `utils/dragstr/DragstrParams` + `DragstrParamUtils.parse`,
//! `utils/pairhmm/DragstrReadSTRAnalyzer` and `DragstrPairHMMInputScoreImputator` (GATK 4.6.1.0).
//!
//! With a DRAGstr parameter file the insertion / deletion gap-open penalties and the gap continuation penalties
//! handed to the PairHMM are looked up from the STR context (period, repeat count) of every read base instead of
//! coming from the read (BI/BD or the default 45) and `--pair-hmm-gap-continuation-penalty`; the PCR indel model
//! is switched off (`PairHMMLikelihoodCalculationEngine`: `pcrErrorModel = dragstrParams == null ? .. : NONE`).

/// `DragstrParams`: the GOP / GCP / API tables indexed by `[period - 1][repeats - 1]`.
#[derive(Clone, Debug, PartialEq)]
pub struct DragstrParams {
    pub max_period: usize,
    pub max_repeats: usize,
    pub gop: Vec<Vec<f64>>,
    pub gcp: Vec<Vec<f64>>,
    pub api: Vec<Vec<f64>>,
}

impl DragstrParams {
    /// `DragstrParamUtils.parse(path)`
    pub fn from_file(path: &str) -> Result<DragstrParams, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("could not read the dragstr-params file {path}: {e}"))?;
        Self::parse(&text).map_err(|e| format!("{path}: {e}"))
    }

    /// `DragstrParamUtils.parse(reader, name)`
    pub fn parse(text: &str) -> Result<DragstrParams, String> {
        let mut lines = text.lines();
        let mut header = None;
        for l in lines.by_ref() { if !l.starts_with('#') { header = Some(l); break; } }
        let header = header.ok_or("there is no content in the dragstr-params file")?;
        let mut repeats = Vec::new();
        for p in header.split_whitespace() { repeats.push(p.parse::<i64>().map_err(|_| "bad format for an integer".to_string())?); }
        let max_repeats = repeats.len();
        if repeats.iter().enumerate().any(|(i, &r)| r != i as i64 + 1) { return Err(format!("the DRAGstr parameter file header line must contain integers starting at 1 {repeats:?}")); }
        let first = lines.next().ok_or("end of table list before expected")?;
        let mut tables: Vec<(String, Vec<Vec<f64>>)> = Vec::new();
        let mut name = first.strip_suffix(':').unwrap_or(first).to_string();
        let mut table_lines: Vec<&str> = Vec::new();
        for line in lines {
            if line.ends_with(':') {
                tables.push((name, lines_to_matrix(&table_lines, max_repeats)?));
                name = line.strip_suffix(':').unwrap_or(line).to_string();
                table_lines.clear();
            } else {
                table_lines.push(line);
            }
        }
        if name.is_empty() { return Err("table with no name".into()); }
        tables.push((name, lines_to_matrix(&table_lines, max_repeats)?));
        // a HashMap in Java: a later table of the same name replaces an earlier one
        let get = |n: &str| tables.iter().rev().find(|t| t.0 == n).map(|t| t.1.clone()).ok_or_else(|| format!("missing matrix {n}"));
        let (gop, gcp, api) = (get("GOP")?, get("GCP")?, get("API")?);
        let max_period = gop.len();
        if max_period == 0 || max_repeats == 0 || gcp.len() != max_period || api.len() != max_period { return Err("the DRAGstr tables must have the same, positive number of rows".into()); }
        Ok(DragstrParams { max_period, max_repeats, gop, gcp, api })
    }

    /// `lookup(matrix, period, repeats)`
    #[inline]
    fn lookup(&self, m: &[Vec<f64>], period: usize, repeats: usize) -> f64 {
        assert!(period > 0 && repeats > 0, "period and repeat length must be positive");
        m[period.min(self.max_period) - 1][repeats.min(self.max_repeats) - 1]
    }
    pub fn gop(&self, period: usize, repeats: usize) -> f64 { self.lookup(&self.gop, period, repeats) }
    pub fn gcp(&self, period: usize, repeats: usize) -> f64 { self.lookup(&self.gcp, period, repeats) }
    pub fn api(&self, period: usize, repeats: usize) -> f64 { self.lookup(&self.api, period, repeats) }
}

/// `DragstrParams.DEFAULT_GOP` (period 1..=8 by repeat count 1..=20; from Illumina's DRAGstr documentation)
const DEFAULT_GOP: [[f64; 20]; 8] = [
    [45.00, 45.00, 45.00, 45.00, 45.00, 45.00, 40.50, 33.50, 28.00, 24.00, 21.75, 21.75, 21.75, 21.75, 21.75, 21.75, 21.75, 21.75, 21.75, 21.75],
    [39.50, 39.50, 39.50, 39.50, 36.00, 30.00, 27.25, 25.00, 24.25, 24.75, 26.25, 26.25, 26.25, 26.25, 26.25, 26.25, 26.25, 26.25, 26.25, 26.75],
    [38.50, 41.00, 41.00, 41.00, 41.00, 37.50, 35.25, 34.75, 34.75, 33.25, 33.25, 33.25, 32.50, 30.75, 28.50, 29.00, 29.00, 29.00, 29.00, 29.00],
    [37.50, 39.00, 39.00, 37.75, 34.00, 34.00, 30.25, 30.25, 30.25, 30.25, 30.25, 30.25, 30.25, 30.25, 30.25, 31.75, 31.75, 31.75, 31.75, 31.75],
    [37.00, 40.00, 40.00, 40.00, 36.00, 35.00, 24.50, 24.50, 24.50, 24.50, 22.50, 22.50, 22.50, 23.50, 23.50, 23.50, 23.50, 23.50, 23.50, 23.50],
    [36.25, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00, 40.00],
    [36.00, 40.50, 40.50, 40.50, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75, 20.75],
    [36.25, 39.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75, 32.75],
];
/// `DragstrParams.DEFAULT_API`
const DEFAULT_API: [[f64; 20]; 8] = [
    [39.00, 39.00, 37.00, 35.00, 32.00, 26.00, 20.00, 16.00, 12.00, 10.00, 8.00, 7.00, 7.00, 6.00, 6.00, 5.00, 5.00, 4.00, 4.00, 4.00],
    [30.00, 30.00, 29.00, 22.00, 17.00, 14.00, 11.00, 8.00, 6.00, 5.00, 4.00, 4.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 2.00, 2.00],
    [27.00, 27.00, 25.00, 18.00, 14.00, 12.00, 9.00, 7.00, 5.00, 4.00, 3.00, 3.00, 3.00, 3.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00],
    [27.00, 27.00, 18.00, 9.00, 9.00, 9.00, 9.00, 3.00, 3.00, 3.00, 3.00, 3.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00],
    [29.00, 29.00, 18.00, 8.00, 8.00, 8.00, 4.00, 3.00, 3.00, 3.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00],
    [25.00, 25.00, 10.00, 10.00, 10.00, 4.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00, 3.00],
    [21.00, 21.00, 11.00, 11.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00, 5.00],
    [18.00, 18.00, 10.00, 6.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00, 4.00],
];

impl DragstrParams {
    /// `DragstrParams.DEFAULT`: the parameters used when there is not enough data for an estimation. The GCP of
    /// period `p` is `Math.round(1000.0 / p) / 100.0`.
    pub fn default_params() -> DragstrParams {
        let gcp = (1..=8).map(|p| vec![(1000.0 / p as f64 + 0.5).floor() / 100.0; 20]).collect();
        DragstrParams { max_period: 8, max_repeats: 20, gop: DEFAULT_GOP.iter().map(|r| r.to_vec()).collect(), gcp, api: DEFAULT_API.iter().map(|r| r.to_vec()).collect() }
    }

    /// `DragstrParamUtils.print(params, writer, annotations)`: the parameter file. `annotations` are the
    /// `# name = value` lines of the header; a `None` value prints the name alone.
    pub fn to_text(&self, annotations: &[(&str, Option<&str>)]) -> String {
        use m2_math::javafmt::format_fixed;
        let bar = "############################################################################################\n";
        let mut s = String::from(bar);
        s.push_str("# DragstrParams\n# -------------------------\n");
        for (name, value) in annotations {
            match value {
                Some(v) => s.push_str(&format!("# {name} = {v}\n")),
                None => s.push_str(&format!("# {name}\n")),
            }
        }
        s.push_str(bar);
        // String.format("%5s", ..) of every column, two blanks between columns
        let line = |cells: Vec<String>| cells.iter().map(|c| format!("{c:>5}")).collect::<Vec<_>>().join("  ") + "\n";
        s.push_str(&line((1..=self.max_repeats).map(|i| i.to_string()).collect()));
        for (name, m) in [("GOP", &self.gop), ("GCP", &self.gcp), ("API", &self.api)] {
            s.push_str(name);
            s.push_str(":\n");
            for i in 1..=self.max_period {
                s.push_str(&line((1..=self.max_repeats).map(|j| format_fixed(self.lookup(m, i, j), 2)).collect()));
            }
        }
        s
    }
}

fn lines_to_matrix(lines: &[&str], cols: usize) -> Result<Vec<Vec<f64>>, String> {
    let mut out = Vec::with_capacity(lines.len());
    for (i, line) in lines.iter().enumerate() {
        let vals: Vec<&str> = line.split_whitespace().collect();
        if vals.len() != cols { return Err("line has the wrong number of columns".into()); }
        let mut row = Vec::with_capacity(cols);
        for (j, v) in vals.iter().enumerate() {
            let x: f64 = v.parse().map_err(|_| format!("score is not a valid Phred value ({},{}) == {v}", i + 1, j + 1))?;
            if !x.is_finite() || x < 0.0 { return Err(format!("score is not a valid Phred value ({},{}) == {v}", i + 1, j + 1)); }
            row.push(x);
        }
        out.push(row);
    }
    Ok(out)
}

/// `DragstrReadSTRAnalyzer`: for every position of a sequence the period (1..=max_period) with the most repeats
/// and that number of repeats.
pub struct DragstrReadStrAnalyzer {
    repeats_by_period_and_position: Vec<Vec<i32>>,
    period_with_most_repeats: Vec<i32>,
}

impl DragstrReadStrAnalyzer {
    /// `DragstrReadSTRAnalyzer.of(bases, maxPeriod)`
    pub fn of(bases: &[u8], max_period: usize) -> Self {
        assert!(max_period >= 1, "the input max period must be 1 or greater");
        let n = bases.len();
        let mut reps = vec![vec![0i32; n]; max_period];
        let mut most = vec![1i32; n];
        if n > 0 {
            calculate_repeats_for_period_one(bases, &mut reps[0]);
            let mut run = vec![0i32; n + 1];
            let mut heap = vec![0i32; max_period + 1];
            for period in 2..=max_period { calculate_repeats_for_period_two_and_above(bases, period, &mut run, &mut heap, &mut reps[period - 1]); }
            let mut most_repeats = reps[0].clone();
            for pi in 1..max_period {
                for pos in 0..n {
                    let r = reps[pi][pos];
                    if r > most_repeats[pos] { most_repeats[pos] = r; most[pos] = pi as i32 + 1; }
                }
            }
        }
        DragstrReadStrAnalyzer { repeats_by_period_and_position: reps, period_with_most_repeats: most }
    }
    pub fn number_of_repeats(&self, position: usize, period: usize) -> i32 {
        if period == 0 || period > self.repeats_by_period_and_position.len() { 0 } else { self.repeats_by_period_and_position[period - 1][position] }
    }
    pub fn most_repeated_period(&self, position: usize) -> i32 { self.period_with_most_repeats[position] }
    pub fn number_of_most_repeats(&self, position: usize) -> i32 { self.repeats_by_period_and_position[self.period_with_most_repeats[position] as usize - 1][position] }
}

fn calculate_repeats_for_period_one(bases: &[u8], output: &mut [i32]) {
    let right_margin = bases.len() - 1;
    let mut last = bases[right_margin];
    let mut carry_back = 1;
    output[right_margin] = 1;
    for position in (0..right_margin).rev() {
        let next = bases[position];
        if next == last { carry_back += 1; } else { carry_back = 1; }
        output[position] = carry_back;
        last = next;
    }
    let mut prev_run_length = output[0];
    for position in 1..=right_margin {
        let next = bases[position];
        if next == last {
            output[position] = prev_run_length;
        } else {
            let this_run_length = output[position];
            if prev_run_length < this_run_length { output[position - 1] = this_run_length; }
            last = next;
            prev_run_length = this_run_length;
        }
    }
}

fn calculate_repeats_for_period_two_and_above(bases: &[u8], period: usize, run: &mut [i32], heap: &mut [i32], output: &mut [i32]) {
    let seq_length = bases.len();
    if seq_length < period { for o in output.iter_mut() { *o = 0; } return; }
    // suffixes of the sequence shorter than the period have 0 repeats
    let mut position = seq_length as isize - 1;
    let mut cycle_index = period;
    while cycle_index > 1 { run[position as usize] = 0; position -= 1; cycle_index -= 1; }
    let mut carry_back = 1;
    run[position as usize] = 1;
    position -= 1;
    let mut matched_cycles = 0;
    while position >= 0 {
        let p = position as usize;
        if bases[p] == bases[p + period] {
            matched_cycles += 1;
            if matched_cycles == period { carry_back += 1; run[p] = carry_back; matched_cycles = 0; } else { run[p] = carry_back; }
        } else {
            carry_back = 1;
            run[p] = 1;
            matched_cycles = 0;
        }
        position -= 1;
    }
    // propagate forward the number of equivalent repeats up the sequence
    for cycle_index in 0..period {
        let mut position = cycle_index;
        while position < seq_length {
            let total = run[position];
            let mut repeat_in_run = 1;
            while repeat_in_run < total { position += period; run[position] = total; repeat_in_run += 1; }
            position += period;
        }
    }
    if run[0] > 1 { run[0] -= 1; }
    // sliding window maximum with a small heap
    let heap_size = period + 1;
    for h in heap[..heap_size].iter_mut() { *h = 0; }
    heap[0] = run[0];
    let mut current_max = run[0];
    let stop0 = period.min(seq_length - 1);
    let mut position = 0usize;
    while position < stop0 {
        // output[position] = currentMax = Math.max(currentMax, heap[++position] = runLengthBuffer[position]);
        // (Java evaluates the array index `position` of `output[position]` first, then ++position for both the
        // heap index and the run length index)
        let out_pos = position;
        position += 1;
        heap[position] = run[position];
        current_max = current_max.max(heap[position]);
        output[out_pos] = current_max;
        fix_heap(heap, position, heap_size);
    }
    run[seq_length] = 1;
    let mut out_position = 0usize;
    while position < seq_length {
        let value_out = run[out_position];
        out_position += 1;
        position += 1;
        let value_in = run[position];
        if value_in != value_out {
            let idx = heap[..heap.len()].iter().position(|&v| v == value_out).expect("value leaving the heap");
            heap[idx] = value_in;
            fix_heap(heap, idx, heap_size);
            current_max = heap[0];
        }
        output[position - 1] = current_max;
    }
}

fn fix_heap(heap: &mut [i32], idx: usize, heap_size: usize) {
    if idx == 0 || heap[(idx - 1) >> 1] > heap[idx] { fix_heap_down(heap, idx, heap_size) } else { fix_heap_up(heap, idx) }
}

fn fix_heap_up(heap: &mut [i32], mut idx: usize) {
    let value = heap[idx];
    loop {
        let up = (idx - 1) >> 1;
        let up_value = heap[up];
        if up_value >= value { break; }
        heap[idx] = up_value;
        idx = up;
        if idx == 0 { break; }
    }
    heap[idx] = value;
}

fn fix_heap_down(heap: &mut [i32], mut idx: usize, heap_size: usize) {
    let value = heap[idx];
    loop {
        let idx_right = (idx + 1) << 1;
        let right_value = if idx_right < heap_size { heap[idx_right] } else { -1 };
        let idx_left = idx_right - 1;
        let left_value = if idx_left < heap_size { heap[idx_left] } else { -1 };
        if right_value > value {
            if right_value > left_value { heap[idx] = right_value; idx = idx_right; } else { heap[idx] = left_value; idx = idx_left; }
        } else if left_value > value {
            heap[idx] = left_value;
            idx = idx_left;
        } else {
            break;
        }
    }
    heap[idx] = value;
}

/// `Math.round(double)` cast to a Java `byte`
#[inline]
fn java_round_to_byte(x: f64) -> u8 { ((x + 0.5).floor() as i64) as u8 }

/// `DragstrPairHMMInputScoreImputator.impute(read)`: fills the gap open penalties (the same array serves as
/// insertion and deletion penalties) and the gap continuation penalties of a read.
pub fn impute(params: &DragstrParams, bases: &[u8], gop: &mut Vec<u8>, gcp: &mut Vec<u8>) {
    const GOP_AT_THE_END_OF_READ: u8 = 45;
    const GCP_AT_THE_END_OF_READ: u8 = 10;
    const MAX_GOP_IN_READ: f64 = 40.0;
    let length = bases.len();
    gop.clear(); gop.resize(length, 0);
    gcp.clear(); gcp.resize(length, 0);
    if length == 0 { return; }
    let analyzer = DragstrReadStrAnalyzer::of(bases, params.max_period);
    for i in 0..length - 1 {
        let period = analyzer.most_repeated_period(i) as usize;
        let repeats = analyzer.number_of_most_repeats(i) as usize;
        gop[i] = java_round_to_byte(MAX_GOP_IN_READ.min(params.gop(period, repeats)));
        gcp[i] = java_round_to_byte(params.gcp(period, repeats));
    }
    gop[length - 1] = GOP_AT_THE_END_OF_READ;
    gcp[length - 1] = GCP_AT_THE_END_OF_READ;
}

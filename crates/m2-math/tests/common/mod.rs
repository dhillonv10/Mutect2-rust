#![allow(dead_code)]
use std::path::PathBuf;

pub fn data(name: &str) -> String {
    let p: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests", "data", name].iter().collect();
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("cannot read {}: {e}", p.display()))
}

/// Parse a Java `Double.toString` value.
pub fn pf(s: &str) -> f64 {
    s.parse::<f64>().unwrap_or_else(|_| panic!("bad double {s:?}"))
}

pub fn pfs(s: &str) -> Vec<f64> {
    if s == "-" { Vec::new() } else { s.split(',').map(pf).collect() }
}

pub fn pis(s: &str) -> Vec<i32> {
    if s == "-" { Vec::new() } else { s.split(',').map(|x| x.parse().unwrap()).collect() }
}

/// Tracks the worst deviation seen between Rust and Java values.
#[derive(Default)]
pub struct Dev {
    pub max_rel: f64,
    pub max_abs: f64,
    pub n: usize,
    pub n_exact: usize,
}

impl Dev {
    /// relative deviation with an absolute floor of 1 (so values near zero are compared absolutely)
    pub fn check(&mut self, what: &str, got: f64, want: f64, tol: f64) {
        self.n += 1;
        if got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()) || got == want {
            self.n_exact += 1;
            return;
        }
        let abs = (got - want).abs();
        let rel = abs / want.abs().max(got.abs()).max(1.0);
        assert!(rel <= tol, "{what}: got {got:e}, want {want:e} (rel {rel:e} > tol {tol:e})");
        self.max_rel = self.max_rel.max(rel);
        self.max_abs = self.max_abs.max(abs);
    }
    pub fn check_all(&mut self, what: &str, got: &[f64], want: &[f64], tol: f64) {
        assert_eq!(got.len(), want.len(), "{what}: length");
        for (g, w) in got.iter().zip(want) {
            self.check(what, *g, *w, tol);
        }
    }
    pub fn report(&self, name: &str) {
        eprintln!("[{name}] {} values, {} bit-exact, max rel dev {:.3e}, max abs dev {:.3e}", self.n, self.n_exact, self.max_rel, self.max_abs);
    }
}

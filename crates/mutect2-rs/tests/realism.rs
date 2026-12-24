//! Regression cases from the realism campaign (`docs/realism.md`): each directory of `tests/data/realism` holds
//! the inputs of one bug found by comparing with GATK 4.6.1.0, a `cmd` file (one argument per line; `{D}` is the
//! case directory, `{S}` the shared `tests/data` directory, `{O}` the output file) and `expected` (the non-`##`
//! lines GATK wrote for the same arguments), or `expected_error` (a text the error message must contain). An
//! optional `env` file (`NAME=value` lines) sets environment variables of the run (tuning that must not change
//! the output, such as reading the resources on demand in small chunks).

use std::path::Path;
use std::process::Command;

#[test]
fn realism_cases_match_gatk() {
    let shared = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let root = shared.join("realism");
    let mut cases: Vec<_> = std::fs::read_dir(&root).unwrap().map(|e| e.unwrap().path()).filter(|p| p.join("cmd").exists()).collect();
    cases.sort();
    assert!(!cases.is_empty());
    let scratch = std::env::temp_dir().join(format!("mutect2-rs-realism-{}", std::process::id()));
    std::fs::create_dir_all(&scratch).unwrap();
    let mut failures = Vec::new();
    for case in &cases {
        let name = case.file_name().unwrap().to_string_lossy().to_string();
        let out = scratch.join(format!("{name}.out"));
        let args: Vec<String> = std::fs::read_to_string(case.join("cmd")).unwrap().lines().filter(|l| !l.is_empty())
            .map(|l| l.replace("{D}", &case.to_string_lossy()).replace("{S}", &shared.to_string_lossy()).replace("{O}", &out.to_string_lossy())).collect();
        // stderr goes to a file and the child is polled, so that a hang is a test failure and not a stuck test run
        let err_path = scratch.join(format!("{name}.stderr"));
        let env: Vec<(String, String)> = std::fs::read_to_string(case.join("env")).unwrap_or_default().lines()
            .filter_map(|l| l.split_once('=').map(|(k, v)| (k.to_string(), v.to_string()))).collect();
        let mut child = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(&args).envs(env).stdout(std::process::Stdio::null())
            .stderr(std::fs::File::create(&err_path).unwrap()).spawn().expect("cannot run mutect2-rs");
        let started = std::time::Instant::now();
        let status = loop {
            if let Some(st) = child.try_wait().unwrap() { break Some(st); }
            if started.elapsed().as_secs() > 300 { child.kill().ok(); child.wait().ok(); break None; }
            std::thread::sleep(std::time::Duration::from_millis(20));
        };
        let Some(status) = status else { failures.push(format!("{name}: still running after 300 s")); continue };
        let stderr = String::from_utf8_lossy(&std::fs::read(&err_path).unwrap()).to_string();
        if let Ok(want) = std::fs::read_to_string(case.join("expected_error")) {
            if status.success() || !stderr.contains(want.trim()) || stderr.contains("panicked") { failures.push(format!("{name}: expected an error containing '{}', got: {stderr}", want.trim())); }
            continue;
        }
        if !status.success() { failures.push(format!("{name}: failed: {stderr}")); continue; }
        let body = |p: &Path| -> String {
            let raw = std::fs::read(p).unwrap();
            String::from_utf8_lossy(&raw).lines().filter(|l| !l.starts_with("##")).map(|l| format!("{l}\n")).collect()
        };
        if body(&out) != body(&case.join("expected")) { failures.push(format!("{name}: output differs from GATK's ({})", out.display())); }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    std::fs::remove_dir_all(&scratch).ok();
}

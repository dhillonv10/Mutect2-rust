//! Remote inputs (`http://`; `gs://`, `s3://` and `https://` go through the same htslib/libcurl code): the test
//! serves `tests/data` from a small HTTP server with range requests and runs the binary on URLs. The output
//! must equal GATK's for the same files (the expectation of the `resource_tabix_windows` realism case, made by
//! GATK 4.6.1.0 on local files) and nothing may be written into the working directory.
//!
//! The comparison of `gs://` and `https://` inputs with GATK itself needs the network and is described in
//! `docs/realism.md`.

use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

fn serve(root: PathBuf, stream: TcpStream, ranged: &AtomicUsize) -> std::io::Result<()> {
    let mut reader = BufReader::new(stream.try_clone()?);
    let mut out = stream;
    loop {
        let mut request = String::new();
        if reader.read_line(&mut request)? == 0 { return Ok(()); }
        let mut range: Option<(u64, Option<u64>)> = None;
        loop {
            let mut h = String::new();
            if reader.read_line(&mut h)? == 0 || h.trim().is_empty() { break; }
            if let Some(v) = h.to_ascii_lowercase().strip_prefix("range: bytes=") {
                let (a, b) = v.trim().split_once('-').unwrap_or((v.trim(), ""));
                range = Some((a.parse().unwrap_or(0), b.parse().ok()));
            }
        }
        let mut parts = request.split_whitespace();
        let (method, target) = (parts.next().unwrap_or(""), parts.next().unwrap_or("/"));
        let rel = target.split('?').next().unwrap().trim_start_matches('/');
        let path = root.join(rel);
        if rel.contains("..") || !path.is_file() {
            out.write_all(b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\n\r\n")?;
            continue;
        }
        let mut file = std::fs::File::open(&path)?;
        let len = file.metadata()?.len();
        let (start, end, status) = match range {
            Some((a, b)) if a < len => { ranged.fetch_add(1, Ordering::Relaxed); (a, b.unwrap_or(len - 1).min(len - 1), "206 Partial Content") }
            Some(_) => { out.write_all(format!("HTTP/1.1 416 Range Not Satisfiable\r\nContent-Range: bytes */{len}\r\nContent-Length: 0\r\n\r\n").as_bytes())?; continue; }
            None => (0, len.saturating_sub(1), "200 OK"),
        };
        let n = if len == 0 { 0 } else { end - start + 1 };
        let mut head = format!("HTTP/1.1 {status}\r\nAccept-Ranges: bytes\r\nContent-Length: {n}\r\n");
        if status.starts_with("206") { head.push_str(&format!("Content-Range: bytes {start}-{end}/{len}\r\n")); }
        head.push_str("\r\n");
        out.write_all(head.as_bytes())?;
        if method != "HEAD" {
            file.seek(SeekFrom::Start(start))?;
            std::io::copy(&mut file.take(n), &mut out)?;
        }
        out.flush()?;
    }
}

/// Serves `root` on a free port of the loopback interface; returns the base URL and the count of range requests.
fn start_server(root: &Path) -> (String, Arc<AtomicUsize>) {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let port = listener.local_addr().unwrap().port();
    let ranged = Arc::new(AtomicUsize::new(0));
    let (root, counter) = (root.to_path_buf(), ranged.clone());
    std::thread::spawn(move || {
        for stream in listener.incoming().flatten() {
            let (root, counter) = (root.clone(), counter.clone());
            // a client that hangs up in the middle of a body is normal (it seeks elsewhere)
            std::thread::spawn(move || { let _ = serve(root, stream, &counter); });
        }
    });
    (format!("http://127.0.0.1:{port}"), ranged)
}

fn body(path: &Path) -> String {
    String::from_utf8_lossy(&std::fs::read(path).unwrap()).lines().filter(|l| !l.starts_with("##")).map(|l| format!("{l}\n")).collect()
}

fn run(dir: &Path, args: &[String]) -> (bool, String) {
    // the loopback server must not be asked for through a proxy
    let o = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).current_dir(dir)
        .env("no_proxy", "127.0.0.1").env("NO_PROXY", "127.0.0.1").env("TMPDIR", dir.join("tmp")).output().unwrap();
    (o.status.success(), String::from_utf8_lossy(&o.stderr).into_owned())
}

#[test]
fn remote_inputs_over_http() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let case = data.join("realism/resource_tabix_windows");
    let (base, ranged) = start_server(&data);
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("remote_http");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("tmp")).unwrap();
    let cwd_files = |d: &Path| -> Vec<String> {
        let mut v: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
        v.sort();
        v
    };

    // 1. Mutect2: reference, both alignment files and both resources are URLs (the realism case, whose
    //    expectation GATK wrote from local files)
    let out = dir.join("m2.vcf");
    let args: Vec<String> = std::fs::read_to_string(case.join("cmd")).unwrap().lines().filter(|l| !l.is_empty())
        .map(|l| l.replace("{D}", &format!("{base}/realism/resource_tabix_windows")).replace("{S}", &base).replace("{O}", &out.to_string_lossy())).collect();
    let (ok, err) = run(&dir, &args);
    assert!(ok, "{err}");
    assert_eq!(body(&out), body(&case.join("expected")));
    assert!(ranged.load(Ordering::Relaxed) > 0, "no range request was made");
    // nothing next to the user's files, nothing left in the temporary directory
    assert_eq!(cwd_files(&dir), ["m2.vcf", "m2.vcf.idx", "m2.vcf.stats", "tmp"]);
    assert_eq!(cwd_files(&dir.join("tmp")), Vec::<String>::new());

    // 2. the same with local files gives the same bytes after the header
    let local = dir.join("m2_local.vcf");
    let args_local: Vec<String> = std::fs::read_to_string(case.join("cmd")).unwrap().lines().filter(|l| !l.is_empty())
        .map(|l| l.replace("{D}", &case.to_string_lossy()).replace("{S}", &data.to_string_lossy()).replace("{O}", &local.to_string_lossy())).collect();
    let (ok, err) = run(&dir, &args_local);
    assert!(ok, "{err}");
    assert_eq!(body(&out), body(&local));
    assert_eq!(std::fs::read(dir.join("m2.vcf.stats")).unwrap(), std::fs::read(dir.join("m2_local.vcf.stats")).unwrap());

    // 3. a companion tool: the variant file, the interval list and the alignment file are URLs (the first two are
    //    copied to the temporary directory, the alignment file is read in place)
    let (remote_table, local_table) = (dir.join("gps.table"), dir.join("gps_local.table"));
    for (root, table) in [(base.clone(), &remote_table), (data.to_string_lossy().into_owned(), &local_table)] {
        let v = format!("{root}/realism/resource_tabix_windows/res.vcf.gz");
        let args: Vec<String> = ["GetPileupSummaries", "-R", &format!("{root}/mini.fasta"), "-I", &format!("{root}/tumor.bam"), "-V", &v, "-L", &v,
            "--minimum-population-allele-frequency", "0", "--maximum-population-allele-frequency", "1", "-O", &table.to_string_lossy()].iter().map(|s| s.to_string()).collect();
        let (ok, err) = run(&dir, &args);
        assert!(ok, "{err}");
    }
    let table = std::fs::read_to_string(&remote_table).unwrap();
    assert!(table.lines().count() > 20, "{table}");
    assert_eq!(table, std::fs::read_to_string(&local_table).unwrap());
    assert_eq!(cwd_files(&dir.join("tmp")), Vec::<String>::new());

    // 4. errors: a file that is not there, a missing index, a remote output
    let missing: Vec<String> = args.iter().map(|a| a.replace("tumor.bam", "nope.bam")).collect();
    let (ok, err) = run(&dir, &missing);
    assert!(!ok && err.contains("nope.bam") && !err.contains("panicked"), "{err}");
    let remote_out: Vec<String> = args.iter().map(|a| if *a == out.to_string_lossy() { format!("{base}/x.vcf") } else { a.clone() }).collect();
    let (ok, err) = run(&dir, &remote_out);
    assert!(!ok && err.contains("remote output paths are not supported"), "{err}");
}

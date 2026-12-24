//! Remote inputs (`gs://`, `s3://`, `http://`, `https://`, `ftp://`) through htslib's libcurl back end.
//!
//! Alignment files, the reference and tabix-indexed VCFs are read in place with range requests; any other remote
//! file is small and is copied to a temporary directory ([`localize`]). htslib would save a remote index into the
//! working directory (and use a stale file of the same name it finds there); here the index goes to the
//! temporary directory and is handed to htslib with its `##idx##` file-name syntax, so nothing is written next to
//! the user's files.
//!
//! Without the `remote` cargo feature htslib has no libcurl and opening such a path fails with a clear message.

use rust_htslib::htslib;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

/// The URL schemes read through libcurl.
pub const SCHEMES: [&str; 5] = ["gs://", "s3://", "http://", "https://", "ftp://"];

pub fn is_remote(path: &str) -> bool { SCHEMES.iter().any(|s| path.starts_with(s)) }

pub fn is_remote_path(path: &Path) -> bool { path.to_str().is_some_and(is_remote) }

/// To be called once, before any thread is started. The libcurl built into the binary has no usable default
/// certificate store; htslib passes it `CURL_CA_BUNDLE`. When that variable is not set it is pointed at
/// `SSL_CERT_FILE` or at the first certificate bundle found in the usual places.
pub fn init() {
    if std::env::var_os("CURL_CA_BUNDLE").is_some() { return; }
    let candidates = [std::env::var("SSL_CERT_FILE").unwrap_or_default(), "/etc/ssl/certs/ca-certificates.crt".into(), "/etc/pki/tls/certs/ca-bundle.crt".into(),
        "/etc/ssl/ca-bundle.pem".into(), "/etc/pki/ca-trust/extracted/pem/tls-ca-bundle.pem".into(), "/etc/ssl/cert.pem".into(), "/usr/local/etc/openssl/cert.pem".into()];
    if let Some(found) = candidates.iter().find(|p| !p.is_empty() && Path::new(p).is_file()) {
        // SAFETY (edition 2024): no other thread exists yet
        unsafe { std::env::set_var("CURL_CA_BUNDLE", found) };
    }
}

fn cstring(s: &str) -> io::Result<std::ffi::CString> {
    std::ffi::CString::new(s).map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, format!("path contains a NUL byte: {s:?}")))
}

fn open_error(url: &str) -> io::Error {
    let e = io::Error::last_os_error();
    let hint = if cfg!(feature = "remote") { "" } else { " (this binary was built without the `remote` feature)" };
    io::Error::new(e.kind(), format!("cannot open {url}: {e}{hint}"))
}

/// The bytes of a file as they are stored (nothing is decompressed), local or remote, with seeking.
pub struct RawFile {
    fp: *mut htslib::BGZF,
    url: String,
}

// SAFETY: the handle is used by one thread at a time (`&mut self`)
unsafe impl Send for RawFile {}

impl RawFile {
    pub fn open(url: &str) -> io::Result<RawFile> {
        let (c, mode) = (cstring(url)?, cstring("r")?);
        // SAFETY: valid NUL-terminated strings
        let fp = unsafe { htslib::bgzf_open(c.as_ptr(), mode.as_ptr()) };
        if fp.is_null() { return Err(open_error(url)); }
        Ok(RawFile { fp, url: url.to_string() })
    }

    /// Positions the next read at byte `pos` of the file.
    pub fn seek_to(&mut self, pos: u64) -> io::Result<()> {
        // SAFETY: `fp` is a live BGZF handle; its hFILE is seeked directly because only raw reads are made
        let r = unsafe { htslib::hseek((*self.fp).fp, pos as htslib::off_t, 0) };
        if r < 0 { return Err(io::Error::other(format!("cannot seek in {}: {}", self.url, io::Error::last_os_error()))); }
        Ok(())
    }
}

impl Read for RawFile {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() { return Ok(0); }
        // SAFETY: `buf` is valid for `buf.len()` bytes
        let n = unsafe { htslib::bgzf_raw_read(self.fp, buf.as_mut_ptr() as *mut std::os::raw::c_void, buf.len()) };
        if n < 0 { return Err(io::Error::other(format!("cannot read {}: {}", self.url, io::Error::last_os_error()))); }
        Ok(n as usize)
    }
}

impl Drop for RawFile {
    fn drop(&mut self) {
        // SAFETY: closed once
        unsafe { htslib::bgzf_close(self.fp) };
    }
}

/// The whole file, as stored.
pub fn read_all(url: &str) -> io::Result<Vec<u8>> {
    let mut v = Vec::new();
    RawFile::open(url)?.read_to_end(&mut v)?;
    Ok(v)
}

static LOCALIZED: AtomicUsize = AtomicUsize::new(0);

fn temp_root() -> PathBuf { std::env::temp_dir().join(format!("mutect2-rs-remote-{}", std::process::id())) }

/// The last component of a URL without its query.
pub fn base_name(url: &str) -> &str {
    let no_query = url.split(['?', '#']).next().unwrap_or(url);
    no_query.rsplit('/').next().filter(|s| !s.is_empty()).unwrap_or("file")
}

/// Copies a remote file into a new directory under the temporary directory and returns the path of the copy (it
/// keeps its name, so that what depends on the extension still works). [`cleanup`] removes the copies.
pub fn localize(url: &str) -> io::Result<PathBuf> {
    let mut source = RawFile::open(url)?;
    let dir = temp_root().join(LOCALIZED.fetch_add(1, Ordering::Relaxed).to_string());
    std::fs::create_dir_all(&dir)?;
    let path = dir.join(base_name(url));
    let mut out = std::fs::File::create(&path)?;
    io::copy(&mut source, &mut out).map_err(|e| io::Error::new(e.kind(), format!("cannot copy {url} to {}: {e}", path.display())))?;
    Ok(path)
}

/// [`localize`] of the first of `urls` that can be opened.
pub fn localize_first(urls: &[String]) -> Option<PathBuf> {
    // a missing candidate is expected: keep htslib quiet about it
    let level = unsafe { htslib::hts_get_log_level() };
    unsafe { htslib::hts_set_log_level(htslib::htsLogLevel_HTS_LOG_OFF) };
    let found = urls.iter().find_map(|u| localize(u).ok());
    unsafe { htslib::hts_set_log_level(level) };
    found
}

/// Removes the temporary copies of this process.
pub fn cleanup() {
    if LOCALIZED.load(Ordering::Relaxed) > 0 { let _ = std::fs::remove_dir_all(temp_root()); }
}

/// `x.bam` -> [`x.bam.bai`, `x.bai`, `x.bam.csi`, ...]: where the index of a remote file may be.
pub fn index_candidates(url: &str, extensions: &[&str]) -> Vec<String> {
    let (body, query) = match url.find('?') { Some(i) => url.split_at(i), None => (url, "") };
    let mut v = Vec::new();
    for ext in extensions {
        v.push(format!("{body}.{ext}{query}"));
        if let Some(dot) = body.rfind('.') {
            if dot > body.rfind('/').unwrap_or(0) { v.push(format!("{}.{ext}{query}", &body[..dot])); }
        }
    }
    v
}

fn with_index(url: &str, local_index: &Path) -> io::Result<url::Url> {
    let joined = format!("{url}##idx##{}", local_index.display());
    url::Url::parse(&joined).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, format!("{url}: {e}")))
}

fn parse(url: &str) -> io::Result<url::Url> {
    url::Url::parse(url).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, format!("{url}: {e}")))
}

/// A remote alignment file for sequential reading (its header).
pub fn bam_reader(url: &str) -> io::Result<rust_htslib::bam::Reader> {
    rust_htslib::bam::Reader::from_url(&parse(url)?).map_err(|e| io::Error::other(format!("cannot open {url}: {e}")))
}

/// A remote alignment file with the copy of its index made by [`localize_first`].
pub fn indexed_bam_reader(url: &str, local_index: &Path) -> io::Result<rust_htslib::bam::IndexedReader> {
    rust_htslib::bam::IndexedReader::from_url(&with_index(url, local_index)?).map_err(|e| io::Error::other(format!("cannot open {url} with its index: {e}")))
}

/// A remote tabix-indexed file with the copy of its index.
pub fn tabix_reader(url: &str, local_index: &Path) -> io::Result<rust_htslib::tbx::Reader> {
    rust_htslib::tbx::Reader::from_url(&with_index(url, local_index)?).map_err(|e| io::Error::other(format!("cannot open {url} with its index: {e}")))
}

/// A remote FASTA (htslib reads `.fai`, and `.gzi` for a compressed file, from the same place).
pub fn faidx_reader(url: &str) -> io::Result<rust_htslib::faidx::Reader> {
    rust_htslib::faidx::Reader::from_url(&parse(url)?).map_err(|e| io::Error::other(format!("cannot open {url}: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_and_candidates() {
        assert!(is_remote("gs://b/x.bam") && is_remote("https://h/x") && !is_remote("/data/x.bam") && !is_remote("20:1-100") && !is_remote("file.s3://x"));
        assert_eq!(base_name("gs://b/dir/x.vcf.gz"), "x.vcf.gz");
        assert_eq!(base_name("https://h/p/x.vcf?alt=media"), "x.vcf");
        assert_eq!(index_candidates("gs://b/d/x.bam", &["bai"]), ["gs://b/d/x.bam.bai", "gs://b/d/x.bai"]);
        assert_eq!(index_candidates("https://h/d.e/x?sig=1", &["tbi"]), ["https://h/d.e/x.tbi?sig=1"]);
    }

    #[test]
    fn raw_file_reads_and_seeks_local_files_as_stored() {
        let dir = std::env::temp_dir().join(format!("m2-remote-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("a.bin");
        let data: Vec<u8> = (0..200_000u32).map(|i| (i * 7 % 251) as u8).collect();
        std::fs::write(&p, &data).unwrap();
        assert_eq!(read_all(p.to_str().unwrap()).unwrap(), data);
        let mut f = RawFile::open(p.to_str().unwrap()).unwrap();
        for pos in [150_000usize, 3, 199_990, 70_000] {
            f.seek_to(pos as u64).unwrap();
            let mut buf = vec![0u8; 5000.min(data.len() - pos)];
            f.read_exact(&mut buf).unwrap();
            assert_eq!(buf, &data[pos..pos + buf.len()]);
        }
        assert!(RawFile::open(dir.join("missing").to_str().unwrap()).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }
}

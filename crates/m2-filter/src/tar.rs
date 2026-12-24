//! Minimal ustar reader/writer for the `.tar.gz` bundles used by `--f1r2-tar-gz` and
//! `--orientation-bias-artifact-priors` (regular files in a flat directory).

use crate::vcf::Res;
use std::io::{Read, Write};
use std::path::Path;

/// Reads all regular files of a `.tar.gz`: `(name, contents)` in archive order.
pub fn read_tar_gz(path: &Path) -> Res<Vec<(String, Vec<u8>)>> {
    let mut raw = Vec::new();
    std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?.read_to_end(&mut raw)?;
    // IOUtils.extractTarGz: anything GzipCompressorInputStream refuses is a user error
    if !(raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b) {
        return Err(format!("A USER ERROR has occurred: Could not extract data from: {} (Input is not in the .gz format)", path.display()).into());
    }
    let mut data = Vec::new();
    flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut data).map_err(|e| format!("A USER ERROR has occurred: Could not extract data from: {} ({e})", path.display()))?;
    let mut out = Vec::new();
    let mut off = 0usize;
    let mut long_name: Option<String> = None;
    while off + 512 <= data.len() {
        let h = &data[off..off + 512];
        if h.iter().all(|&b| b == 0) {
            break;
        }
        let cstr = |b: &[u8]| String::from_utf8_lossy(&b[..b.iter().position(|&c| c == 0).unwrap_or(b.len())]).to_string();
        let size_field = cstr(&h[124..136]);
        let size = usize::from_str_radix(size_field.trim(), 8).map_err(|_| format!("{}: bad tar header", path.display()))?;
        let typeflag = h[156];
        let mut name = cstr(&h[0..100]);
        let prefix = cstr(&h[345..500]);
        if &h[257..262] == b"ustar" && !prefix.is_empty() {
            name = format!("{prefix}/{name}");
        }
        let start = off + 512;
        let end = start + size;
        if end > data.len() {
            return Err(format!("{}: truncated tar archive", path.display()).into());
        }
        match typeflag {
            b'L' => long_name = Some(cstr(&data[start..end])),
            b'0' | 0 => {
                let n = long_name.take().unwrap_or(name);
                out.push((n, data[start..end].to_vec()));
            }
            _ => {
                long_name = None;
            }
        }
        off = end.div_ceil(512) * 512;
    }
    Ok(out)
}

/// Writes regular files into a gzip-compressed tar archive the way GATK's `IOUtils.writeTarGz` (commons-compress,
/// `LONGFILE_GNU`) does: member names are `./<name>`, with the current time; a name over 100 bytes gets a GNU
/// `././@LongLink` entry.
pub fn write_tar_gz(path: &Path, files: &[(String, Vec<u8>)]) -> Res<()> {
    fn header(name: &[u8], size: usize, mtime: u64, typeflag: u8) -> [u8; 512] {
        let mut h = [0u8; 512];
        let n = name.len().min(100);
        h[..n].copy_from_slice(&name[..n]);
        h[100..108].copy_from_slice(b"0000644\0");
        h[108..116].copy_from_slice(b"0000000\0");
        h[116..124].copy_from_slice(b"0000000\0");
        h[124..136].copy_from_slice(format!("{:011o}\0", size).as_bytes());
        h[136..148].copy_from_slice(format!("{:011o}\0", mtime).as_bytes());
        h[148..156].copy_from_slice(b"        ");
        h[156] = typeflag;
        h[257..265].copy_from_slice(b"ustar  \0");
        let sum: u32 = h.iter().map(|&b| b as u32).sum();
        h[148..156].copy_from_slice(format!("{:06o}\0 ", sum).as_bytes());
        h
    }
    let f = std::fs::File::create(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut gz = flate2::write::GzEncoder::new(std::io::BufWriter::new(f), flate2::Compression::default());
    let mtime = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    for (name, content) in files {
        let name = format!("./{name}");
        if name.len() > 100 {
            let mut long = name.clone().into_bytes();
            long.push(0);
            gz.write_all(&header(b"././@LongLink", long.len(), 0, b'L'))?;
            gz.write_all(&long)?;
            gz.write_all(&vec![0u8; (512 - long.len() % 512) % 512])?;
        }
        gz.write_all(&header(name.as_bytes(), content.len(), mtime, b'0'))?;
        gz.write_all(content)?;
        let pad = (512 - content.len() % 512) % 512;
        gz.write_all(&vec![0u8; pad])?;
    }
    gz.write_all(&[0u8; 1024])?;
    gz.finish()?.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Regression: GATK names the members `./<file>`; names over 100 bytes used to be refused.
    #[test]
    fn members_are_dot_slash_prefixed_and_long_names_round_trip() {
        let dir = std::env::temp_dir().join(format!("m2_tar_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.tar.gz");
        let long = format!("{}.orientation_priors", "s".repeat(150));
        let files = vec![("a.orientation_priors".to_string(), b"hello".to_vec()), (long.clone(), vec![7u8; 1000])];
        write_tar_gz(&p, &files).unwrap();
        let back = read_tar_gz(&p).unwrap();
        assert_eq!(back.len(), 2);
        assert_eq!(back[0], ("./a.orientation_priors".to_string(), b"hello".to_vec()));
        assert_eq!(back[1], (format!("./{long}"), vec![7u8; 1000]));
        std::fs::remove_dir_all(&dir).ok();
    }
}

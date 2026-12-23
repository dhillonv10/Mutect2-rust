//! Minimal ustar reader/writer for the `.tar.gz` bundles used by `--f1r2-tar-gz` and
//! `--orientation-bias-artifact-priors` (regular files in a flat directory).

use crate::vcf::Res;
use std::io::{Read, Write};
use std::path::Path;

/// Reads all regular files of a `.tar.gz` (or plain `.tar`): `(name, contents)` in archive order.
pub fn read_tar_gz(path: &Path) -> Res<Vec<(String, Vec<u8>)>> {
    let mut raw = Vec::new();
    std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?.read_to_end(&mut raw)?;
    let data = if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        let mut d = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut d).map_err(|e| format!("{}: {e}", path.display()))?;
        d
    } else {
        raw
    };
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

/// Writes regular files into a gzip-compressed ustar archive.
pub fn write_tar_gz(path: &Path, files: &[(String, Vec<u8>)]) -> Res<()> {
    let f = std::fs::File::create(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut gz = flate2::write::GzEncoder::new(std::io::BufWriter::new(f), flate2::Compression::default());
    for (name, content) in files {
        if name.len() > 100 {
            return Err(format!("tar entry name too long: {name}").into());
        }
        let mut h = [0u8; 512];
        h[..name.len()].copy_from_slice(name.as_bytes());
        h[100..108].copy_from_slice(b"0000644\0");
        h[108..116].copy_from_slice(b"0000000\0");
        h[116..124].copy_from_slice(b"0000000\0");
        h[124..136].copy_from_slice(format!("{:011o}\0", content.len()).as_bytes());
        h[136..148].copy_from_slice(format!("{:011o}\0", 0).as_bytes());
        h[148..156].copy_from_slice(b"        ");
        h[156] = b'0';
        h[257..263].copy_from_slice(b"ustar\0");
        h[263..265].copy_from_slice(b"00");
        let sum: u32 = h.iter().map(|&b| b as u32).sum();
        h[148..156].copy_from_slice(format!("{:06o}\0 ", sum).as_bytes());
        gz.write_all(&h)?;
        gz.write_all(content)?;
        let pad = (512 - content.len() % 512) % 512;
        gz.write_all(&vec![0u8; pad])?;
    }
    gz.write_all(&[0u8; 1024])?;
    gz.finish()?.flush()?;
    Ok(())
}

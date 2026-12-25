//! The SQLite reader against the rows SQLite itself returns (written by Python's `sqlite3` when the fixtures
//! were made): `tests/data/cosmic_small.db` has 512-byte pages, so that 1500 rows make b-trees of several
//! levels, with overflow pages in the table and in the index, deleted rows, NULL genes and a gene called like a
//! column; `cosmic_noindex.db` has no index. `M2_SQLITE_STRESS=db,expected` runs the same check on another pair.

use m2_funco::sqlite::Db;
use std::path::Path;

fn check(db: &Path, expected: &Path) -> usize {
    let mut d = Db::open(db).unwrap();
    let table = d.table("Cosmic").unwrap().expect("no table Cosmic");
    let col = |n: &str| table.columns.iter().position(|c| c == n).unwrap();
    let (gene, pos, aa) = (col("Gene name"), col("Mutation genome position"), col("Mutation AA"));
    let text = std::fs::read_to_string(expected).unwrap();
    let mut want: Vec<(String, String)> = Vec::new();
    let mut rows = 0;
    for line in text.split('\n').filter(|l| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        if f[1] != "--end--" {
            want.push((f[1].to_string(), f[2].to_string()));
            continue;
        }
        let got: Vec<(String, String)> = d.select_eq(&table, gene, f[0]).unwrap().iter().map(|r| (r[pos].string().unwrap_or("\\N".to_string()), r[aa].string().unwrap_or("\\N".to_string()))).collect();
        assert!(got == want, "rows of gene {} differ: {} vs {}", &f[0][..f[0].len().min(20)], got.len(), want.len());
        rows += got.len();
        want.clear();
    }
    rows
}

fn fx(name: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

#[test]
fn index_lookup_returns_the_rows_of_sqlite() {
    assert!(check(&fx("cosmic_small.db"), &fx("cosmic_small.expected")) > 1000);
}

#[test]
fn table_scan_returns_the_rows_of_sqlite() {
    assert!(check(&fx("cosmic_noindex.db"), &fx("cosmic_noindex.expected")) > 200);
}

#[test]
fn stress() {
    if let Ok(v) = std::env::var("M2_SQLITE_STRESS") {
        let (db, expected) = v.split_once(',').unwrap();
        println!("{} rows", check(Path::new(db), Path::new(expected)));
    }
}

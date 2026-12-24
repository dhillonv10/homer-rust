//! HOMER's installed data: genome packages listed in `config.txt` and the
//! organism files under `data/accession`. homer-rs finds a HOMER
//! installation through the `HOMER` environment variable (the directory
//! holding `config.txt`).

use std::fs;
use std::path::PathBuf;

/// A genome package from the GENOMES section of `config.txt`.
pub struct GenomePackage {
    pub name: String,
    /// Directory of the package (`data/genomes/<name>/`).
    pub dir: PathBuf,
    pub organism: String,
    pub promoters: String,
}

impl GenomePackage {
    /// The package's sequence: `genome.fa`, as newer packages ship it.
    pub fn fasta(&self) -> Option<String> {
        let f = self.dir.join("genome.fa");
        f.is_file().then(|| f.to_string_lossy().into_owned())
    }

    /// `<dir>/<name>.<suffix>`
    pub fn file(&self, suffix: &str) -> PathBuf {
        self.dir.join(format!("{}.{}", self.name, suffix))
    }
}

/// The HOMER installation directory, if `HOMER` points at one.
pub fn homer_dir() -> Option<PathBuf> {
    let d = PathBuf::from(std::env::var_os("HOMER")?);
    d.join("config.txt").is_file().then_some(d)
}

/// Look `name` up among the installed genome packages. A name that is an
/// existing file or directory is a custom genome and is not looked up.
pub fn genome_package(name: &str) -> Option<GenomePackage> {
    if std::path::Path::new(name).exists() || name == "none" {
        return None;
    }
    let home = homer_dir()?;
    let text = fs::read_to_string(home.join("config.txt")).ok()?;
    let mut section = "";
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        if !line.contains('\t') {
            section = line;
            continue;
        }
        if section != "GENOMES" {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 || f[0] != name {
            continue;
        }
        let params: Vec<&str> = f.get(5).map_or(Vec::new(), |p| p.split(',').collect());
        return Some(GenomePackage {
            name: name.to_string(),
            dir: home.join(f[4]),
            organism: params.first().map_or("unknown", |s| s).to_string(),
            promoters: params.get(1).map_or("default", |s| s).to_string(),
        });
    }
    None
}

/// `data/accession/<file>` of the HOMER installation.
pub fn accession_file(file: &str) -> Option<PathBuf> {
    Some(homer_dir()?.join("data").join("accession").join(file))
}

/// `data/<sub>` of the HOMER installation.
pub fn data_path(sub: &str) -> Option<PathBuf> {
    Some(homer_dir()?.join("data").join(sub))
}

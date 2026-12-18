use crate::fasta::{read_fasta, revcomp, translate};
use crate::sketch::mix64;
use std::collections::HashSet;
use std::fs::File;
use std::io::{Read, Write};

pub const AA_K: usize = 6;
pub const AA_SAMPLE_MASK: u64 = 7; // keep 1/8 of 6-mer hashes
const AA_ALPHABET: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

#[inline]
fn aa_code(a: u8) -> Option<u64> {
    let u = a.to_ascii_uppercase();
    for (i, &c) in AA_ALPHABET.iter().enumerate() {
        if c == u { return Some(i as u64); }
    }
    None
}

#[inline]
fn kmer_hash(code: u64) -> u64 {
    mix64(code.wrapping_mul(0x9E3779B97F4A7C15) ^ 0xA5A5C3C3F00D1234)
}

fn add_aa_kmers(seq: &[u8], sampled: Option<u64>, out: &mut Vec<u64>) {
    let n = seq.len();
    if n < AA_K { return; }
    let mask: u64 = (1u64 << (5 * AA_K)) - 1;
    let mut code: u64 = 0;
    let mut valid: usize = 0;
    for &b in seq {
        if let Some(x) = aa_code(b) {
            code = ((code << 5) | x) & mask;
            valid += 1;
            if valid >= AA_K {
                let h = kmer_hash(code);
                if let Some(m) = sampled {
                    if (h & m) != 0 { continue; }
                }
                out.push(h);
            }
        } else {
            code = 0; valid = 0;
        }
    }
}

/// Collect 6-mer hashes from all six reading frames of a DNA sequence.
pub fn six_frame_hashes(seq: &[u8], sampled: Option<u64>) -> Vec<u64> {
    let mut out: Vec<u64> = Vec::new();
    let seq_up: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
    let rc = revcomp(&seq_up);
    for strand in [&seq_up, &rc] {
        for frame in 0..3usize {
            if frame >= strand.len() { continue; }
            let sub = &strand[frame..];
            let aa = translate(sub);
            add_aa_kmers(&aa, sampled, &mut out);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

pub fn protein_hashes(seq: &[u8], sampled: Option<u64>) -> Vec<u64> {
    let mut out = Vec::new();
    add_aa_kmers(seq, sampled, &mut out);
    out.sort_unstable();
    out.dedup();
    out
}

pub fn save_hashes(path: &str, hashes: &[u64]) -> std::io::Result<()> {
    if let Some(p) = std::path::Path::new(path).parent() { std::fs::create_dir_all(p)?; }
    let mut f = File::create(path)?;
    f.write_all(b"QMAK1")?;
    f.write_all(&(AA_K as u32).to_le_bytes())?;
    f.write_all(&(hashes.len() as u32).to_le_bytes())?;
    for &h in hashes { f.write_all(&h.to_le_bytes())?; }
    Ok(())
}

pub fn load_hashes(path: &str) -> std::io::Result<Vec<u64>> {
    let mut f = File::open(path)?;
    let mut buf = [0u8; 13];
    f.read_exact(&mut buf)?;
    if &buf[0..5] != b"QMAK1" { return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "bad aa sketch magic")); }
    let n = u32::from_le_bytes([buf[9], buf[10], buf[11], buf[12]]) as usize;
    let mut dat = vec![0u8; n * 8];
    f.read_exact(&mut dat)?;
    let mut v = Vec::with_capacity(n);
    for i in 0..n {
        let b = &dat[i * 8..i * 8 + 8];
        v.push(u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]]));
    }
    Ok(v)
}

/// Build or load cached sampled 6-mer protein sketch for a reference species.
pub fn ensure_species_aa_sketch(refdir: &str, canon_path: &str) -> Result<Vec<u64>, String> {
    let cache = format!("{}/aa6.sketch", refdir);
    if let Ok(v) = load_hashes(&cache) {
        if !v.is_empty() { return Ok(v); }
    }
    let recs = read_fasta(canon_path).map_err(|e| e.to_string())?;
    let mut all: Vec<u64> = Vec::new();
    for r in &recs {
        let mut h = protein_hashes(&r.seq, Some(AA_SAMPLE_MASK));
        all.append(&mut h);
    }
    all.sort_unstable();
    all.dedup();
    let _ = save_hashes(&cache, &all);
    Ok(all)
}

/// Query window/short DNA sketch for species ranking.
pub fn query_aa_sketch(input: &str) -> Result<Vec<u64>, String> {
    let recs = read_fasta(input).map_err(|e| e.to_string())?;
    let mut all: Vec<u64> = Vec::new();
    for r in &recs {
        let mut h = six_frame_hashes(&r.seq, Some(AA_SAMPLE_MASK));
        all.append(&mut h);
    }
    all.sort_unstable();
    all.dedup();
    Ok(all)
}

pub fn intersection_count(a: &[u64], b: &[u64]) -> usize {
    let (mut i, mut j) = (0usize, 0usize);
    let mut c = 0usize;
    while i < a.len() && j < b.len() {
        if a[i] == b[j] { c += 1; i += 1; j += 1; }
        else if a[i] < b[j] { i += 1; } else { j += 1; }
    }
    c
}

/// Rank installed reference species by protein 6-mer containment of the query's
/// six-frame translation. Returns (species, dir, containment, shared, qn, rn).
pub fn rank_species_by_protein_kmer(refs_root: &str, input: &str) -> Result<Vec<(String, String, f64, usize, usize, usize)>, String> {
    let qsk = query_aa_sketch(input)?;
    let qn = qsk.len();
    let mut rows: Vec<(String, String, f64, usize, usize, usize)> = Vec::new();
    if let Ok(rd) = std::fs::read_dir(refs_root) {
        for e in rd.flatten() {
            let dir = e.path().to_string_lossy().to_string();
            let sp = e.file_name().to_string_lossy().to_string();
            let canon = format!("{}/canonical_proteins.faa", dir);
            if !std::path::Path::new(&canon).exists() { continue; }
            if let Ok(meta) = std::fs::read_to_string(format!("{}/meta.json", dir)) {
                if meta.contains("\"custom\": true") { continue; }
            }
            if let Ok(sk) = ensure_species_aa_sketch(&dir, &canon) {
                if sk.is_empty() || qn == 0 { continue; }
                let shared = intersection_count(&qsk, &sk);
                let cosine = if qn > 0 && !sk.is_empty() { shared as f64 / ((qn as f64) * (sk.len() as f64)).sqrt() } else { 0.0 };
                rows.push((sp, dir, cosine, shared, qn, sk.len()));
            }
        }
    }
    rows.sort_by(|a, b| b.2.partial_cmp(&a.2).unwrap_or(std::cmp::Ordering::Equal)
        .then_with(|| b.3.cmp(&a.3)));
    Ok(rows)
}

/// Rank reference genes by shared 6-mers between the query window six-frame
/// translation and each canonical protein. Returns (gene_key, score, shared) sorted desc.
pub fn top_genes_for_window(refdir: &str, canon_path: &str, input: &str, top_n: usize) -> Result<Vec<(String, f64, usize)>, String> {
    let recs = read_fasta(input).map_err(|e| e.to_string())?;
    let mut qset: HashSet<u64> = HashSet::new();
    for r in &recs {
        for h in six_frame_hashes(&r.seq, None) { qset.insert(h); }
    }
    if qset.is_empty() { return Ok(Vec::new()); }
    let prots = read_fasta(canon_path).map_err(|e| e.to_string())?;
    let mut per_gene: std::collections::HashMap<String, (usize, usize)> = std::collections::HashMap::new();
    for p in &prots {
        let mut local: HashSet<u64> = HashSet::new();
        let mut matched = 0usize;
        let n = p.seq.len();
        if n < AA_K { continue; }
        let mask: u64 = (1u64 << (5 * AA_K)) - 1;
        let mut code: u64 = 0;
        let mut valid: usize = 0;
        for &b in &p.seq {
            if let Some(x) = aa_code(b) {
                code = ((code << 5) | x) & mask;
                valid += 1;
                if valid >= AA_K {
                    let h = kmer_hash(code);
                    if qset.contains(&h) && local.insert(h) { matched += 1; }
                }
            } else { code = 0; valid = 0; }
        }
        if matched == 0 { continue; }
        let gene = p.name.split(|c| c == '|' || c == '#').next().unwrap_or(&p.name).to_string();
        let ent = per_gene.entry(gene).or_insert((0, 0));
        if matched > ent.0 { ent.0 = matched; ent.1 = n; }
    }
    let _ = refdir;
    let mut rows: Vec<(String, f64, usize)> = per_gene.into_iter().map(|(g, (m, l))| {
        let score = m as f64 / (l.max(1) as f64).sqrt();
        (g, score, m)
    }).collect();
    rows.sort_by(|a, b| b.2.cmp(&a.2).then_with(|| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal)));
    rows.truncate(top_n);
    Ok(rows)
}

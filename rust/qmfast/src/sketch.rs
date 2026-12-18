use crate::fasta::FastaRec;
use std::collections::{BinaryHeap, HashSet};
use std::fs::File;
use std::io::{Read, Write};

pub const KMER: usize = 21;
pub const SKETCH_SIZE: usize = 2000;
/// Fixed-rate sampling: keep a canonical k-mer hash when (h & SAMPLE_MASK) == 0.
/// Sampling at a fixed rate makes containment/Jaccard comparable across genomes of
/// very different sizes (bottom-s MinHash is biased when sizes differ >10x).
pub const SAMPLE_MASK: u64 = 2047;

#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^= x >> 31;
    x
}

#[inline]
fn base2bit(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

fn sketch_seq(seq: &[u8], _s: usize) -> Vec<u64> {
    let mut out: Vec<u64> = Vec::new();
    let mask: u64 = (1u64 << (2 * KMER)) - 1;
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid: usize = 0;
    for &b in seq {
        if let Some(x) = base2bit(b) {
            fwd = ((fwd << 2) | x) & mask;
            rev = (rev >> 2) | ((3 - x) << (2 * (KMER - 1)));
            valid += 1;
            if valid >= KMER {
                let canon = std::cmp::min(fwd, rev);
                let h = mix64(canon.wrapping_mul(0x9E3779B97F4A7C15) ^ 0xD1B54A32D192ED03);
                if (h & SAMPLE_MASK) == 0 { out.push(h); }
            }
        } else {
            fwd = 0; rev = 0; valid = 0;
        }
    }
    out
}

pub fn compute_sketch(recs: &[FastaRec], s: usize, threads: usize) -> Vec<u64> {
    // Fixed-rate sampled hash set (deduplicated, sorted); parameter s kept for API compatibility.
    let n = recs.len();
    let t = std::cmp::max(1, std::cmp::min(threads, n.max(1)));
    let mut parts: Vec<Vec<u64>> = Vec::with_capacity(t);
    if t == 1 {
        for r in recs { parts.push(sketch_seq(&r.seq, s)); }
    } else {
        let chunks: Vec<&[FastaRec]> = recs.chunks((n + t - 1) / t).collect();
        let results: Vec<Vec<Vec<u64>>> = std::thread::scope(|scope| {
            let handles: Vec<_> = chunks.into_iter().map(|chunk| {
                scope.spawn(move || chunk.iter().map(|r| sketch_seq(&r.seq, s)).collect::<Vec<Vec<u64>>>())
            }).collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for group in results { for sk in group { parts.push(sk); } }
    }
    let _ = s;
    let mut all: Vec<u64> = parts.into_iter().flatten().collect();
    all.sort_unstable();
    all.dedup();
    all
}

pub fn save_sketch(path: &str, sk: &[u64]) -> std::io::Result<()> {
    if let Some(parent) = std::path::Path::new(path).parent() { std::fs::create_dir_all(parent)?; }
    let mut f = File::create(path)?;
    f.write_all(b"QMSK2")?;
    f.write_all(&(KMER as u32).to_le_bytes())?;
    f.write_all(&(sk.len() as u32).to_le_bytes())?;
    for &h in sk { f.write_all(&h.to_le_bytes())?; }
    Ok(())
}

pub fn load_sketch(path: &str) -> std::io::Result<Vec<u64>> {
    let mut f = File::open(path)?;
    let mut buf = [0u8; 13];
    f.read_exact(&mut buf)?;
    if &buf[0..5] != b"QMSK2" { return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "bad sketch magic")); }
    let k = u32::from_le_bytes([buf[5], buf[6], buf[7], buf[8]]) as usize;
    let n = u32::from_le_bytes([buf[9], buf[10], buf[11], buf[12]]) as usize;
    let mut dat = vec![0u8; n * 8];
    f.read_exact(&mut dat)?;
    let mut sk = Vec::with_capacity(n);
    for i in 0..n {
        let b = &dat[i * 8..i * 8 + 8];
        sk.push(u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]]));
    }
    if k != KMER { /* accept */ }
    Ok(sk)
}

pub fn merge_sketches(parts: &[Vec<u64>], _s: usize) -> Vec<u64> {
    let mut all: Vec<u64> = parts.iter().flatten().cloned().collect();
    all.sort_unstable();
    all.dedup();
    all
}

/// Standard Mash distance from unbiased fixed-rate MinHash Jaccard.
/// Both sketches use the same sampling rate, so J is an unbiased estimate of
/// whole-k-mer-set Jaccard regardless of genome size imbalance.
/// Returns (mash_distance, jaccard, containment, shared_hashes).
pub fn containment_distance(a: &[u64], b: &[u64]) -> (f64, f64, f64, usize) {
    if a.is_empty() || b.is_empty() { return (1.0, 0.0, 0.0, 0); }
    let (mut i, mut j) = (0usize, 0usize);
    let mut common = 0usize;
    while i < a.len() && j < b.len() {
        if a[i] == b[j] { common += 1; i += 1; j += 1; }
        else if a[i] < b[j] { i += 1; }
        else { j += 1; }
    }
    let union = a.len() + b.len() - common;
    let jac = if union > 0 { common as f64 / union as f64 } else { 0.0 };
    let cont = common as f64 / a.len() as f64;
    let dist = if jac > 0.0 { -(2.0 * jac / (1.0 + jac)).ln() / (KMER as f64) } else { 1.0 };
    (dist, jac, cont, common)
}

/// Backward-compatible wrapper.
pub fn mash_distance(a: &[u64], b: &[u64], _s: usize) -> (f64, f64) {
    let (d, j, _, _) = containment_distance(a, b);
    (d, j)
}

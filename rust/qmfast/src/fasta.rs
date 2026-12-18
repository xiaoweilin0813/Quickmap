use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::Path;

pub struct FastaRec { pub name: String, pub desc: String, pub seq: Vec<u8> }

pub fn read_fasta(path: &str) -> std::io::Result<Vec<FastaRec>> {
    let f = File::open(path)?;
    let mut reader = BufReader::with_capacity(1 << 20, f);
    let mut recs: Vec<FastaRec> = Vec::new();
    let mut cur: Option<FastaRec> = None;
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 { break; }
        let s = line.trim_end_matches(['\r', '\n']);
        if s.starts_with('>') {
            if let Some(r) = cur.take() { recs.push(r); }
            let hdr = &s[1..];
            let mut parts = hdr.splitn(2, char::is_whitespace);
            let name = parts.next().unwrap_or("").to_string();
            let desc = parts.next().unwrap_or("").trim().to_string();
            cur = Some(FastaRec { name, desc, seq: Vec::new() });
        } else if let Some(ref mut r) = cur {
            r.seq.extend_from_slice(s.as_bytes());
        }
    }
    if let Some(r) = cur { recs.push(r); }
    Ok(recs)
}

pub fn read_fasta_map(path: &str) -> std::io::Result<HashMap<String, Vec<u8>>> {
    Ok(read_fasta(path)?.into_iter().map(|r| (r.name, r.seq)).collect())
}

pub fn write_fasta(path: &str, recs: &[(String, String)], wrap: usize) -> std::io::Result<()> {
    if let Some(parent) = Path::new(path).parent() { std::fs::create_dir_all(parent)?; }
    let mut f = File::create(path)?;
    for (name, seq) in recs {
        writeln!(f, ">{}", name)?;
        if wrap == 0 { writeln!(f, "{}", seq)?; continue; }
        let b = seq.as_bytes();
        let mut i = 0;
        while i < b.len() {
            let e = std::cmp::min(i + wrap, b.len());
            f.write_all(&b[i..e])?;
            f.write_all(b"\n")?;
            i = e;
        }
    }
    Ok(())
}

pub fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T', b'C' | b'c' => b'G', b'G' | b'g' => b'C',
        b'T' | b't' | b'U' | b'u' => b'A',
        _ => b'N',
    }
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() { out.push(comp_base(b)); }
    out
}

pub fn codon_aa(codon: &[u8]) -> u8 {
    if codon.len() < 3 { return b'X'; }
    let a = codon[0].to_ascii_uppercase(); let b = codon[1].to_ascii_uppercase(); let c = codon[2].to_ascii_uppercase();
    let idx = |x: u8| -> usize { match x { b'T' => 0, b'C' => 1, b'A' => 2, b'G' => 3, _ => 4 } };
    let (i, j, k) = (idx(a), idx(b), idx(c));
    if i > 3 || j > 3 || k > 3 { return b'X'; }
    const TABLE: [u8; 64] = *b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    TABLE[i * 16 + j * 4 + k]
}

pub fn translate(seq: &[u8]) -> Vec<u8> {
    let mut aa = Vec::with_capacity(seq.len() / 3 + 1);
    let mut i = 0;
    while i + 3 <= seq.len() {
        aa.push(codon_aa(&seq[i..i + 3]));
        i += 3;
    }
    aa
}

#[derive(Clone)]
pub struct FaiEntry { pub name: String, pub len: u64, pub offset: u64, pub linebases: u64, pub linewidth: u64 }

pub struct Fai { pub entries: Vec<FaiEntry>, pub map: HashMap<String, usize>, pub path: String }

impl Fai {
    pub fn load(path: &str) -> std::io::Result<Fai> {
        let mut entries = Vec::new();
        let mut map = HashMap::new();
        let f = File::open(path)?;
        for line in BufReader::new(f).lines() {
            let line = line?;
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() < 5 { continue; }
            let e = FaiEntry { name: p[0].to_string(), len: p[1].parse().unwrap_or(0),
                offset: p[2].parse().unwrap_or(0), linebases: p[3].parse().unwrap_or(0), linewidth: p[4].parse().unwrap_or(0) };
            map.insert(e.name.clone(), entries.len());
            entries.push(e);
        }
        Ok(Fai { entries, map, path: path.to_string() })
    }
    pub fn build(fasta_path: &str, fai_path: &str) -> std::io::Result<Fai> {
        let mut f = BufReader::with_capacity(1 << 20, File::open(fasta_path)?);
        let mut out = std::fs::File::create(fai_path)?;
        let mut line = String::new();
        let mut pos: u64 = 0;
        let mut cur: Option<(String, u64, u64, u64, u64)> = None; // name, len, offset, linebases, linewidth
        let mut offset: u64 = 0;
        loop {
            line.clear();
            let n = f.read_line(&mut line)?;
            if n == 0 { break; }
            let raw_len = n as u64;
            let s = line.trim_end_matches(['\r', '\n']);
            if s.starts_with('>') {
                if let Some((name, len, off, lb, lw)) = cur.take() {
                    writeln!(out, "{}\t{}\t{}\t{}\t{}", name, len, off, lb, lw)?;
                }
                let name = s[1..].split_whitespace().next().unwrap_or("").to_string();
                offset = pos + raw_len;
                cur = Some((name, 0, offset, 0, 0));
            } else if let Some(ref mut c) = cur {
                if c.3 == 0 { c.3 = s.len() as u64; c.4 = raw_len; }
                c.1 += s.len() as u64;
            }
            pos += raw_len;
        }
        if let Some((name, len, off, lb, lw)) = cur.take() {
            writeln!(out, "{}\t{}\t{}\t{}\t{}", name, len, off, lb, lw)?;
        }
        drop(out);
        Fai::load(fai_path)
    }
    pub fn load_or_build(fasta_path: &str, fai_path: &str) -> std::io::Result<Fai> {
        if Path::new(fai_path).exists() {
            if let Ok(fai) = Fai::load(fai_path) {
                if !fai.entries.is_empty() { return Ok(fai); }
            }
        }
        Fai::build(fasta_path, fai_path)
    }
    pub fn fetch(&self, fasta_path: &str, chrom: &str, start: u64, end: u64) -> std::io::Result<Vec<u8>> {
        let idx = *self.map.get(chrom).ok_or_else(|| std::io::Error::new(std::io::ErrorKind::NotFound, format!("chrom {} not in fai", chrom)))?;
        let e = &self.entries[idx];
        let s = std::cmp::min(start, e.len);
        let t = std::cmp::min(end, e.len);
        if t <= s { return Ok(Vec::new()); }
        let mut f = File::open(fasta_path)?;
        let mut out = Vec::with_capacity((t - s) as usize);
        let mut pos = s;
        while pos < t {
            let line_idx = pos / e.linebases;
            let line_off = pos % e.linebases;
            let file_off = e.offset + line_idx * e.linewidth + line_off;
            let take = std::cmp::min(e.linebases - line_off, t - pos) as usize;
            f.seek(SeekFrom::Start(file_off))?;
            let mut buf = vec![0u8; take];
            f.read_exact(&mut buf)?;
            for &b in &buf {
                out.push(if b == b'\n' || b == b'\r' { continue } else { b });
            }
            pos += take as u64;
        }
        out.truncate((t - s) as usize);
        Ok(out)
    }
    pub fn sizes(&self) -> Vec<(String, u64)> {
        self.entries.iter().map(|e| (e.name.clone(), e.len)).collect()
    }
}

pub fn fasta_sizes_fast(path: &str) -> std::io::Result<Vec<(String, u64)>> {
    let recs = read_fasta(path)?;
    Ok(recs.into_iter().map(|r| (r.name, r.seq.len() as u64)).collect())
}

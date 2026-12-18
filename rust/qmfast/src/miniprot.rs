use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

#[derive(Clone, Debug, Default)]
pub struct CdsBlock {
    pub start0: u64, pub end0: u64,
    pub target_start: i64, pub target_end: i64,
    pub score: f64, pub identity: f64,
    pub frameshift: bool, pub stopcodon: bool,
    pub donor: String, pub acceptor: String,
}

#[derive(Clone, Debug, Default)]
pub struct Alignment {
    pub id: String,
    pub protein: String,
    pub chrom: String,
    pub strand: char,
    pub t_start0: u64, pub t_end0: u64,
    pub score: f64, pub identity: f64, pub positive: f64,
    pub rank: i32,
    pub target_start_aa: i64, pub target_end_aa: i64,
    pub qlen: u32, pub qstart: u32, pub qend: u32,
    pub fs: i32, pub st: i32,
    pub cg: String, pub cs: String,
    pub cds_blocks: Vec<CdsBlock>,
}

fn parse_attrs(s: &str) -> HashMap<String, String> {
    let mut m = HashMap::new();
    for part in s.split(';') {
        if let Some(i) = part.find('=') {
            m.insert(part[..i].trim().to_string(), part[i + 1..].trim().to_string());
        }
    }
    m
}

fn parse_paf(line: &str) -> Option<Alignment> {
    let f: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
    if f.len() < 12 { return None; }
    let mut a = Alignment::default();
    a.protein = f[1].to_string();
    a.qlen = f[2].parse().unwrap_or(0);
    a.qstart = f[3].parse().unwrap_or(0);
    a.qend = f[4].parse().unwrap_or(0);
    a.strand = f[5].chars().next().unwrap_or('+');
    a.chrom = f[6].to_string();
    a.t_start0 = f[8].parse().unwrap_or(0);
    a.t_end0 = f[9].parse().unwrap_or(0);
    for t in &f[10..] {
        if let Some(v) = t.strip_prefix("AS:i:") { a.score = v.parse().unwrap_or(0.0); }
        else if let Some(v) = t.strip_prefix("ms:i:") { a.score = v.parse().unwrap_or(a.score); }
        else if let Some(v) = t.strip_prefix("fs:i:") { a.fs = v.parse().unwrap_or(0); }
        else if let Some(v) = t.strip_prefix("st:i:") { a.st = v.parse().unwrap_or(0); }
        else if let Some(v) = t.strip_prefix("cg:Z:") { a.cg = v.to_string(); }
        else if let Some(v) = t.strip_prefix("cs:Z:") { a.cs = v.to_string(); }
    }
    Some(a)
}

pub fn parse_miniprot_output(path: &str) -> std::io::Result<Vec<Alignment>> {
    let f = File::open(path)?;
    let reader = BufReader::with_capacity(1 << 20, f);
    let mut out: Vec<Alignment> = Vec::new();
    let mut pending_paf: Vec<Alignment> = Vec::new();
    let mut id2idx: HashMap<String, usize> = HashMap::new();
    let mut last_mrna: Option<usize> = None;
    for line in reader.lines() {
        let line = line?;
        if line.starts_with("##PAF") {
            let paf_line = line.replacen("##PAF\t", "", 1);
            if let Some(a) = parse_paf(&format!("X\t{}", paf_line)) {
                pending_paf.push(a);
            }
            continue;
        }
        if line.starts_with('#') || line.trim().is_empty() { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 { continue; }
        let ft = f[2];
        let attrs = parse_attrs(f[8]);
        if ft == "mRNA" || ft == "transcript" {
            let target_prot = attrs.get("Target").map(|v| v.split_whitespace().next().unwrap_or("").to_string()).unwrap_or_default();
            // find matching pending PAF
            let mut paf_idx = None;
            for (i, p) in pending_paf.iter().enumerate() {
                if p.protein == target_prot && p.chrom == f[0] {
                    let pstart = p.t_start0;
                    let pend = p.t_end0;
                    let ms = f[3].parse::<i64>().unwrap_or(0) as u64;
                    let me = f[4].parse::<i64>().unwrap_or(0) as u64;
                    if pstart <= me && pend + 10 >= ms { paf_idx = Some(i); break; }
                }
            }
            let mut a = if let Some(i) = paf_idx { pending_paf.remove(i) } else {
                let mut x = Alignment::default(); x.protein = target_prot; x.chrom = f[0].to_string(); x
            };
            a.id = attrs.get("ID").cloned().unwrap_or_default();
            a.chrom = f[0].to_string();
            a.strand = f[6].chars().next().unwrap_or('+');
            a.t_start0 = f[3].parse::<u64>().unwrap_or(a.t_start0).saturating_sub(1);
            a.t_end0 = f[4].parse::<u64>().unwrap_or(a.t_end0);
            a.score = f[5].parse().unwrap_or(a.score);
            a.identity = attrs.get("Identity").and_then(|v| v.parse().ok()).unwrap_or(a.identity);
            a.positive = attrs.get("Positive").and_then(|v| v.parse().ok()).unwrap_or(a.positive);
            a.rank = attrs.get("Rank").and_then(|v| v.parse().ok()).unwrap_or(1);
            if attrs.contains_key("Frameshift") && a.fs == 0 { a.fs = attrs.get("Frameshift").and_then(|v| v.parse().ok()).unwrap_or(1); }
            if attrs.contains_key("StopCodon") && a.st == 0 { a.st = attrs.get("StopCodon").and_then(|v| v.parse().ok()).unwrap_or(1); }
            if let Some(t) = attrs.get("Target") {
                let p: Vec<&str> = t.split_whitespace().collect();
                if p.len() >= 3 {
                    a.target_start_aa = p[1].parse().unwrap_or(0);
                    a.target_end_aa = p[2].parse().unwrap_or(0);
                }
            }
            let idx = out.len();
            id2idx.insert(a.id.clone(), idx);
            last_mrna = Some(idx);
            out.push(a);
        } else if ft == "CDS" {
            let parent = attrs.get("Parent").cloned().unwrap_or_default();
            let idx = if let Some(&i) = id2idx.get(&parent) { i } else if let Some(i) = last_mrna { i } else { continue; };
            let mut b = CdsBlock::default();
            b.start0 = f[3].parse::<u64>().unwrap_or(0).saturating_sub(1);
            b.end0 = f[4].parse::<u64>().unwrap_or(0);
            b.score = f[5].parse().unwrap_or(0.0);
            b.identity = attrs.get("Identity").and_then(|v| v.parse().ok()).unwrap_or(1.0);
            b.frameshift = attrs.contains_key("Frameshift");
            b.stopcodon = attrs.contains_key("StopCodon");
            if let Some(t) = attrs.get("Target") {
                let p: Vec<&str> = t.split_whitespace().collect();
                if p.len() >= 3 { b.target_start = p[1].parse().unwrap_or(0); b.target_end = p[2].parse().unwrap_or(0); }
            }
            if let Some(v) = attrs.get("Donor") { b.donor = v.clone(); }
            if let Some(v) = attrs.get("Acceptor") { b.acceptor = v.clone(); }
            out[idx].cds_blocks.push(b);
        }
    }
    for a in out.iter_mut() {
        a.cds_blocks.sort_by_key(|b| b.start0);
    }
    Ok(out)
}

pub fn run_miniprot(target: &str, query: &str, out_path: &str, log_path: &str,
                    threads: usize, aln: bool, outn: usize, outs: f64, outc: f64) -> Result<(), String> {
    let mut cmd = Command::new("miniprot");
    cmd.arg("-t").arg(threads.to_string())
       .arg("--gff")
       .arg("--outn").arg(outn.to_string())
       .arg("--outs").arg(format!("{}", outs))
       .arg("--outc").arg(format!("{}", outc));
    if aln { cmd.arg("--aln").arg("--trans"); }
    cmd.arg(target).arg(query)
       .stdout(Stdio::from(File::create(out_path).map_err(|e| e.to_string())?))
       .stderr(Stdio::from(File::create(log_path).map_err(|e| e.to_string())?));
    let st = cmd.status().map_err(|e| format!("failed to run miniprot: {}", e))?;
    if !st.success() {
        let tail = std::fs::read_to_string(log_path).unwrap_or_default();
        let n = tail.len();
        return Err(format!("miniprot exited {:?}: {}", st.code(), &tail[n.saturating_sub(800)..]));
    }
    Ok(())
}

/// Build canonical proteins (longest protein per gene) cache if absent.
pub fn ensure_canonical_proteins(refdir: &str) -> Result<String, String> {
    let canon = format!("{}/canonical_proteins.faa", refdir);
    if let Ok(md) = std::fs::metadata(&canon) {
        if md.len() > 1000 { return Ok(canon); }
    }
    let prot_path = format!("{}/proteins.faa", refdir);
    let recs = crate::fasta::read_fasta(&prot_path).map_err(|e| e.to_string())?;
    let mut best: HashMap<String, (String, Vec<u8>)> = HashMap::new();
    for r in recs {
        let gene = r.name.rsplit_once('#').map(|(_, g)| g.to_string()).unwrap_or_else(|| r.name.clone());
        let better = match best.get(&gene) { Some((_, s)) => r.seq.len() > s.len(), None => true };
        if better { best.insert(gene, (r.name.clone(), r.seq)); }
    }
    let mut keys: Vec<String> = best.keys().cloned().collect();
    keys.sort();
    let mut w = File::create(&canon).map_err(|e| e.to_string())?;
    for g in keys {
        if let Some((tx, seq)) = best.get(&g) {
            writeln!(w, ">{}|{}", g, tx).map_err(|e| e.to_string())?;
            let s = String::from_utf8_lossy(seq);
            let b = s.as_bytes();
            let mut i = 0;
            while i < b.len() {
                let e = std::cmp::min(i + 60, b.len());
                w.write_all(&b[i..e]).map_err(|e| e.to_string())?;
                w.write_all(b"\n").map_err(|e| e.to_string())?;
                i = e;
            }
        }
    }
    Ok(canon)
}

use crate::fasta::{revcomp, Fai};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};

#[derive(Clone, Debug)]
pub struct Isoform {
    pub tx_name: String,
    pub gene_key: String,
    pub chrom: String,
    pub start0: u64,
    pub end0: u64,
    pub strand: char,
    pub exons: Vec<(u64, u64)>,
    pub cds_blocks: Vec<(u64, u64)>,
}

#[derive(Clone, Debug)]
pub struct GeneMeta {
    pub gene_key: String,
    pub chrom: String,
    pub start1: u64,
    pub end: u64,
    pub strand: char,
    pub transcripts: Vec<String>,
}

pub struct RefDb {
    pub dir: String,
    pub genome_fa: String,
    pub fai: Fai,
    pub tx_to_gene: HashMap<String, String>,
    pub gene_to_tx: HashMap<String, Vec<String>>,
    pub isoforms: HashMap<String, Isoform>,
    pub proteins: HashMap<String, Vec<u8>>,
    pub genes: HashMap<String, GeneMeta>,
}

impl RefDb {
    pub fn load(dir: &str) -> Result<RefDb, String> {
        let genome_fa = format!("{}/genome.fa", dir);
        let fai_path = format!("{}/genome.fa.qfai", dir);
        let fai = match Fai::load_or_build(&genome_fa, &fai_path) {
            Ok(x) => x,
            Err(e) => return Err(format!("cannot index reference genome {}: {}", genome_fa, e)),
        };
        // isoforms.tsv
        let mut tx_to_gene: HashMap<String, String> = HashMap::new();
        let mut gene_to_tx: HashMap<String, Vec<String>> = HashMap::new();
        let f = File::open(format!("{}/isoforms.tsv", dir)).map_err(|e| e.to_string())?;
        for line in BufReader::new(f).lines() {
            let line = line.map_err(|e| e.to_string())?;
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() >= 2 {
                let g = p[0].trim().to_string();
                let tx = p[1].trim().to_string();
                tx_to_gene.insert(tx.clone(), g.clone());
                gene_to_tx.entry(g).or_default().push(tx);
            }
        }
        // transcripts.bed
        let mut isoforms: HashMap<String, Isoform> = HashMap::new();
        let f = File::open(format!("{}/transcripts.bed", dir)).map_err(|e| e.to_string())?;
        for line in BufReader::with_capacity(1 << 20, f).lines() {
            let line = line.map_err(|e| e.to_string())?;
            if line.starts_with('#') || !line.contains('\t') { continue; }
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() < 12 { continue; }
            let name = p[3].to_string();
            let gene = tx_to_gene.get(&name).cloned().unwrap_or_else(|| name.rsplit_once('#').map(|(_, g)| g.to_string()).unwrap_or_else(|| name.clone()));
            let start0: u64 = p[1].parse().unwrap_or(0);
            let end0: u64 = p[2].parse().unwrap_or(0);
            let strand = p[5].chars().next().unwrap_or('+');
            let thick_s: u64 = p[6].parse().unwrap_or(start0);
            let thick_e: u64 = p[7].parse().unwrap_or(end0);
            let sizes: Vec<u64> = p[10].trim_end_matches(',').split(',').filter_map(|x| x.parse().ok()).collect();
            let starts: Vec<u64> = p[11].trim_end_matches(',').split(',').filter_map(|x| x.parse().ok()).collect();
            let mut exons = Vec::new();
            let mut cds_blocks = Vec::new();
            for k in 0..std::cmp::min(sizes.len(), starts.len()) {
                let s = start0 + starts[k];
                let e = s + sizes[k];
                exons.push((s, e));
                let cs = std::cmp::max(s, thick_s);
                let ce = std::cmp::min(e, thick_e);
                if ce > cs { cds_blocks.push((cs, ce)); }
            }
            exons.sort_unstable();
            cds_blocks.sort_unstable();
            isoforms.insert(name.clone(), Isoform { tx_name: name, gene_key: gene, chrom: p[0].to_string(), start0, end0, strand, exons, cds_blocks });
        }
        // proteins.faa
        let mut proteins: HashMap<String, Vec<u8>> = HashMap::new();
        let prot_recs = crate::fasta::read_fasta(&format!("{}/proteins.faa", dir)).map_err(|e| e.to_string())?;
        for r in prot_recs {
            proteins.insert(r.name, r.seq.into_iter().map(|b| b.to_ascii_uppercase()).collect());
        }
        // gene meta
        let mut genes: HashMap<String, GeneMeta> = HashMap::new();
        for (g, txs) in &gene_to_tx {
            let mut chrom = String::new(); let mut start1 = u64::MAX; let mut end = 0u64; let mut strand = '+';
            for tx in txs {
                if let Some(iso) = isoforms.get(tx) {
                    chrom = iso.chrom.clone();
                    start1 = std::cmp::min(start1, iso.start0 + 1);
                    end = std::cmp::max(end, iso.end0);
                    strand = iso.strand;
                }
            }
            if start1 == u64::MAX { start1 = 0; }
            genes.insert(g.clone(), GeneMeta { gene_key: g.clone(), chrom, start1, end, strand, transcripts: txs.clone() });
        }
        Ok(RefDb { dir: dir.to_string(), genome_fa, fai, tx_to_gene, gene_to_tx, isoforms, proteins, genes })
    }

    pub fn cds_seq(&self, iso: &Isoform) -> Vec<u8> {
        let mut parts: Vec<u8> = Vec::new();
        for &(s, e) in &iso.cds_blocks {
            if let Ok(seq) = self.fai.fetch(&self.genome_fa, &iso.chrom, s, e) {
                parts.extend_from_slice(&seq);
            }
        }
        if iso.strand == '-' { revcomp(&parts) } else { parts.into_iter().map(|b| b.to_ascii_uppercase()).collect() }
    }

    pub fn gene_of_tx(&self, tx: &str) -> String {
        self.tx_to_gene.get(tx).cloned().unwrap_or_else(|| tx.rsplit_once('#').map(|(_, g)| g.to_string()).unwrap_or_else(|| tx.to_string()))
    }

    pub fn find_gene_by_name(&self, token: &str) -> Vec<String> {
        let t = token.trim().to_lowercase();
        if t.is_empty() { return Vec::new(); }
        let mut exact = Vec::new();
        for g in self.gene_to_tx.keys() {
            if g.to_lowercase() == t { exact.push(g.clone()); }
        }
        if !exact.is_empty() { exact.sort(); return exact; }
        // suffix letter expansion (e.g., fgf1 -> fgf1a/fgf1b)
        let mut hits = Vec::new();
        for g in self.gene_to_tx.keys() {
            let gl = g.to_lowercase();
            if gl.len() == t.len() + 1 && gl.starts_with(&t) && gl.as_bytes()[t.len()].is_ascii_alphabetic() {
                hits.push(g.clone());
            }
        }
        hits.sort();
        hits
    }

    pub fn load_cached(dir: &str, cache_dir: &str) -> Result<RefDb, String> {
        let key = refdb_key(dir);
        let cdir = format!("{}/refdb", cache_dir);
        let cache_path = format!("{}/{}.bin", cdir, key);
        if let Ok(db) = read_refdb_cache(&cache_path) {
            return Ok(db);
        }
        let db = Self::load(dir)?;
        let _ = std::fs::create_dir_all(&cdir);
        let tmp = format!("{}.{}.tmp", cache_path, std::process::id());
        if write_refdb_cache(&tmp, &db).is_ok() {
            let _ = std::fs::rename(&tmp, &cache_path);
        } else {
            let _ = std::fs::remove_file(&tmp);
        }
        Ok(db)
    }
}

fn refdb_key(dir: &str) -> String {
    let mut h: u64 = 1469598103934665603;
    let mut mix = |bytes: &[u8]| {
        for &b in bytes {
            h ^= b as u64;
            h = h.wrapping_mul(1099511628211);
        }
    };
    mix(b"qrefdb-v1");
    mix(dir.as_bytes());
    for name in ["genome.fa", "isoforms.tsv", "transcripts.bed", "proteins.faa"] {
        mix(name.as_bytes());
        let p = format!("{}/{}", dir, name);
        if let Ok(m) = std::fs::metadata(&p) {
            mix(&m.len().to_le_bytes());
            if let Ok(t) = m.modified() {
                if let Ok(d) = t.duration_since(std::time::UNIX_EPOCH) {
                    mix(&d.as_secs().to_le_bytes());
                    mix(&d.subsec_nanos().to_le_bytes());
                }
            }
        } else {
            mix(b"missing");
        }
    }
    format!("{:016x}", h)
}

fn w_u8<W: Write>(w: &mut W, v: u8) -> std::io::Result<()> { w.write_all(&[v]) }
fn w_u64<W: Write>(w: &mut W, v: u64) -> std::io::Result<()> { w.write_all(&v.to_le_bytes()) }
fn w_str<W: Write>(w: &mut W, s: &str) -> std::io::Result<()> {
    w_u64(w, s.len() as u64)?;
    w.write_all(s.as_bytes())
}

struct BinReader<R: Read> { inner: R }
impl<R: Read> BinReader<R> {
    fn new(inner: R) -> Self { Self { inner } }
    fn take(&mut self, n: usize) -> std::io::Result<Vec<u8>> {
        let mut b = vec![0u8; n];
        self.inner.read_exact(&mut b)?;
        Ok(b)
    }
    fn u8(&mut self) -> std::io::Result<u8> { Ok(self.take(1)?[0]) }
    fn u64(&mut self) -> std::io::Result<u64> {
        let b = self.take(8)?;
        let mut a = [0u8; 8];
        a.copy_from_slice(&b);
        Ok(u64::from_le_bytes(a))
    }
    fn string(&mut self) -> std::io::Result<String> {
        let n = self.u64()? as usize;
        if n > 500_000_000 { return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "bad string length")); }
        let b = self.take(n)?;
        String::from_utf8(b).map_err(|_| std::io::Error::new(std::io::ErrorKind::InvalidData, "bad utf8"))
    }
    fn bytes(&mut self) -> std::io::Result<Vec<u8>> {
        let n = self.u64()? as usize;
        if n > 2_000_000_000 { return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "bad byte length")); }
        self.take(n)
    }
}

fn write_refdb_cache(path: &str, db: &RefDb) -> std::io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    w.write_all(b"QREFDB1\0")?;
    w_str(&mut w, &db.dir)?;
    w_str(&mut w, &db.genome_fa)?;
    w_str(&mut w, &db.fai.path)?;
    w_u64(&mut w, db.fai.entries.len() as u64)?;
    for e in &db.fai.entries {
        w_str(&mut w, &e.name)?;
        w_u64(&mut w, e.len)?; w_u64(&mut w, e.offset)?;
        w_u64(&mut w, e.linebases)?; w_u64(&mut w, e.linewidth)?;
    }
    w_u64(&mut w, db.fai.map.len() as u64)?;
    for (k, v) in &db.fai.map { w_str(&mut w, k)?; w_u64(&mut w, *v as u64)?; }
    w_u64(&mut w, db.tx_to_gene.len() as u64)?;
    for (k, v) in &db.tx_to_gene { w_str(&mut w, k)?; w_str(&mut w, v)?; }
    w_u64(&mut w, db.gene_to_tx.len() as u64)?;
    for (k, vs) in &db.gene_to_tx {
        w_str(&mut w, k)?; w_u64(&mut w, vs.len() as u64)?;
        for t in vs { w_str(&mut w, t)?; }
    }
    w_u64(&mut w, db.isoforms.len() as u64)?;
    for (k, iso) in &db.isoforms {
        w_str(&mut w, k)?; w_str(&mut w, &iso.tx_name)?; w_str(&mut w, &iso.gene_key)?;
        w_str(&mut w, &iso.chrom)?; w_u64(&mut w, iso.start0)?; w_u64(&mut w, iso.end0)?;
        w_u8(&mut w, iso.strand as u8)?;
        w_u64(&mut w, iso.exons.len() as u64)?;
        for (s, e) in &iso.exons { w_u64(&mut w, *s)?; w_u64(&mut w, *e)?; }
        w_u64(&mut w, iso.cds_blocks.len() as u64)?;
        for (s, e) in &iso.cds_blocks { w_u64(&mut w, *s)?; w_u64(&mut w, *e)?; }
    }
    w_u64(&mut w, db.proteins.len() as u64)?;
    for (k, v) in &db.proteins {
        w_str(&mut w, k)?; w_u64(&mut w, v.len() as u64)?; w.write_all(v)?;
    }
    w_u64(&mut w, db.genes.len() as u64)?;
    for (k, g) in &db.genes {
        w_str(&mut w, k)?; w_str(&mut w, &g.gene_key)?; w_str(&mut w, &g.chrom)?;
        w_u64(&mut w, g.start1)?; w_u64(&mut w, g.end)?; w_u8(&mut w, g.strand as u8)?;
        w_u64(&mut w, g.transcripts.len() as u64)?;
        for t in &g.transcripts { w_str(&mut w, t)?; }
    }
    w.flush()
}

fn read_refdb_cache(path: &str) -> std::io::Result<RefDb> {
    let f = File::open(path)?;
    let mut r = BinReader::new(BufReader::new(f));
    let magic = r.take(8)?;
    if magic.as_slice() != b"QREFDB1\0" {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "bad magic"));
    }
    let dir = r.string()?;
    let genome_fa = r.string()?;
    let fai_path = r.string()?;
    let ne = r.u64()? as usize;
    if ne > 5_000_000 { return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "too many fai entries")); }
    let mut entries = Vec::with_capacity(ne);
    for _ in 0..ne {
        entries.push(crate::fasta::FaiEntry {
            name: r.string()?, len: r.u64()?, offset: r.u64()?,
            linebases: r.u64()?, linewidth: r.u64()?,
        });
    }
    let nm = r.u64()? as usize;
    if nm > 5_000_000 { return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "too many fai map entries")); }
    let mut fai_map = HashMap::new();
    for _ in 0..nm { let k = r.string()?; let v = r.u64()? as usize; fai_map.insert(k, v); }
    let fai = Fai { entries, map: fai_map, path: fai_path };
    let n = r.u64()? as usize;
    if n > 100_000_000 { return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "too many tx_to_gene")); }
    let mut tx_to_gene = HashMap::new();
    for _ in 0..n { let k = r.string()?; let v = r.string()?; tx_to_gene.insert(k, v); }
    let n = r.u64()? as usize;
    let mut gene_to_tx: HashMap<String, Vec<String>> = HashMap::new();
    for _ in 0..n {
        let k = r.string()?; let m = r.u64()? as usize;
        let mut vs = Vec::with_capacity(m.min(10_000));
        for _ in 0..m { vs.push(r.string()?); }
        gene_to_tx.insert(k, vs);
    }
    let n = r.u64()? as usize;
    let mut isoforms = HashMap::new();
    for _ in 0..n {
        let k = r.string()?;
        let tx_name = r.string()?; let gene_key = r.string()?; let chrom = r.string()?;
        let start0 = r.u64()?; let end0 = r.u64()?; let strand = r.u8()? as char;
        let ne = r.u64()? as usize;
        let mut exons = Vec::with_capacity(ne.min(100_000));
        for _ in 0..ne { let s = r.u64()?; let e = r.u64()?; exons.push((s, e)); }
        let nc = r.u64()? as usize;
        let mut cds_blocks = Vec::with_capacity(nc.min(100_000));
        for _ in 0..nc { let s = r.u64()?; let e = r.u64()?; cds_blocks.push((s, e)); }
        isoforms.insert(k, Isoform { tx_name, gene_key, chrom, start0, end0, strand, exons, cds_blocks });
    }
    let n = r.u64()? as usize;
    let mut proteins = HashMap::new();
    for _ in 0..n { let k = r.string()?; let v = r.bytes()?; proteins.insert(k, v); }
    let n = r.u64()? as usize;
    let mut genes = HashMap::new();
    for _ in 0..n {
        let k = r.string()?; let gene_key = r.string()?; let chrom = r.string()?;
        let start1 = r.u64()?; let end = r.u64()?; let strand = r.u8()? as char;
        let nt = r.u64()? as usize;
        let mut transcripts = Vec::with_capacity(nt.min(10_000));
        for _ in 0..nt { transcripts.push(r.string()?); }
        genes.insert(k, GeneMeta { gene_key, chrom, start1, end, strand, transcripts });
    }
    Ok(RefDb { dir, genome_fa, fai, tx_to_gene, gene_to_tx, isoforms, proteins, genes })
}

/// Build sorted unique 5-mer list from an amino-acid sequence (20-letter alphabet).
pub fn aa5_set(seq: &[u8]) -> Vec<u32> {
    fn code(b: u8) -> Option<u32> {
        match b.to_ascii_uppercase() {
            b'A' => Some(0), b'R' => Some(1), b'N' => Some(2), b'D' => Some(3), b'C' => Some(4),
            b'Q' => Some(5), b'E' => Some(6), b'G' => Some(7), b'H' => Some(8), b'I' => Some(9),
            b'L' => Some(10), b'K' => Some(11), b'M' => Some(12), b'F' => Some(13), b'P' => Some(14),
            b'S' => Some(15), b'T' => Some(16), b'W' => Some(17), b'Y' => Some(18), b'V' => Some(19),
            _ => None,
        }
    }
    let mut v5: Vec<u32> = Vec::with_capacity(seq.len());
    let mut v: u32 = 0; let mut n = 0usize;
    for &b in seq {
        if let Some(x) = code(b) {
            v = (v * 20 + x) & ((1u32 << 22) - 1);
            n += 1;
            if n >= 5 { v5.push(v); }
        } else { v = 0; n = 0; }
    }
    v5.sort_unstable();
    v5.dedup();
    v5
}

pub fn aa5_overlap(a: &[u32], b: &[u32]) -> f64 {
    if a.is_empty() || b.is_empty() { return 0.0; }
    let (mut i, mut j, mut shared) = (0usize, 0usize, 0usize);
    while i < a.len() && j < b.len() {
        if a[i] == b[j] { shared += 1; i += 1; j += 1; }
        else if a[i] < b[j] { i += 1; } else { j += 1; }
    }
    shared as f64 / std::cmp::min(a.len(), b.len()) as f64
}

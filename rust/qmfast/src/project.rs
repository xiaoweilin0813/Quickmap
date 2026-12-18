use crate::align::{detect_nt_mutations, format_codon_alignment, global_align, NtMutation};
use crate::fasta::{codon_aa, read_fasta, revcomp, translate, Fai};
use crate::json::J;
use crate::miniprot::{ensure_canonical_proteins, parse_miniprot_output, run_miniprot, Alignment};
use crate::refdb::{aa5_overlap, aa5_set, Isoform, RefDb};
use crate::util::Timer;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct Mutation {
    pub exon: String,
    pub triplet: String,
    pub ref_codon: String,
    pub chrom: String,
    pub start0: Option<u64>,
    pub end0: Option<u64>,
    pub mut_type: String,
    pub category: String,
    pub description: String,
    pub is_masked: String,
    pub masking_reason: String,
    pub mut_id: String,
    pub coordinate_type: String,
}

#[derive(Clone, Debug)]
pub struct ExonInfo {
    pub exon: i32,
    pub chrom: String,
    pub start0: Option<u64>,
    pub end0: Option<u64>,
    pub presence: String,
    pub was_aligned: String,
    pub alignment_class: String,
    pub identity: f64,
    pub acceptor_support: String,
    pub donor_support: String,
    pub found_in_expected_locus: String,
    pub ref_start0: u64,
    pub ref_end0: u64,
    pub coordinate_type: String,
}

#[derive(Clone)]
pub struct QMap {
    pub seqs: HashMap<String, Vec<u8>>,
    pub map: HashMap<String, (String, u64)>, // contig -> (orig_chrom, offset0)
}

impl QMap {
    pub fn orig(&self, contig: &str, pos: u64) -> (String, u64) {
        match self.map.get(contig) {
            Some((c, off)) => (c.clone(), pos + *off),
            None => (contig.to_string(), pos),
        }
    }
    pub fn orig_chrom(&self, contig: &str) -> String {
        self.map.get(contig).map(|(c, _)| c.clone()).unwrap_or_else(|| contig.to_string())
    }
}

#[derive(Clone, Debug)]
pub struct Locus {
    pub chrom: String,
    pub start0: u64,
    pub end0: u64,
    pub best_gene: String,
    pub best_q: f64,
    pub gene_best: Vec<(String, f64, usize)>, // gene, quality, alignment index
}

fn aln_coverage(a: &Alignment) -> f64 {
    if a.qlen == 0 { return 0.0; }
    let d = if a.qend > a.qstart { a.qend - a.qstart } else { 0 };
    d as f64 / a.qlen as f64
}

fn aln_quality(a: &Alignment) -> f64 { a.score * a.identity.max(0.05) }

fn screen_gene_name(a: &Alignment, db: &RefDb) -> String {
    if let Some((g, _)) = a.protein.split_once('|') { g.to_string() } else { db.gene_of_tx(&a.protein) }
}

fn build_loci(alns: &[Alignment], db: &RefDb) -> Vec<Locus> {
    let mut good: Vec<usize> = Vec::new();
    let mut max_q = 0.0f64;
    for a in alns.iter() {
        let cov = aln_coverage(a);
        if a.score >= 100.0 && a.identity >= 0.45 && cov >= 0.40 && a.t_end0 > a.t_start0 {
            let q = aln_quality(a);
            if q > max_q { max_q = q; }
        }
    }
    let min_q = (0.08 * max_q).max(80.0);
    for (i, a) in alns.iter().enumerate() {
        let cov = aln_coverage(a);
        if a.score >= 100.0 && a.identity >= 0.45 && cov >= 0.40 && a.t_end0 > a.t_start0 && aln_quality(a) >= min_q {
            good.push(i);
        }
    }
    good.sort_by_key(|&i| (alns[i].chrom.clone(), alns[i].t_start0));
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    let mut cur_end = 0u64; let mut cur_chrom = String::new();
    for i in good {
        let a = &alns[i];
        if !cur.is_empty() && a.chrom == cur_chrom && a.t_start0 <= cur_end + 500 {
            cur.push(i);
            cur_end = std::cmp::max(cur_end, a.t_end0);
        } else {
            if !cur.is_empty() { clusters.push(cur); }
            cur_chrom = a.chrom.clone();
            cur_end = a.t_end0;
            cur = vec![i];
        }
    }
    if !cur.is_empty() { clusters.push(cur); }
    let mut loci = Vec::new();
    for cl in clusters {
        let mut gene_best: HashMap<String, (f64, usize)> = HashMap::new();
        let mut start0 = u64::MAX; let mut end0 = 0u64; let mut chrom = String::new();
        for i in cl {
            let a = &alns[i];
            chrom = a.chrom.clone();
            start0 = std::cmp::min(start0, a.t_start0);
            end0 = std::cmp::max(end0, a.t_end0);
            let g = screen_gene_name(a, db);
            let q = aln_quality(a);
            let e = gene_best.entry(g).or_insert((q, i));
            if q > e.0 { *e = (q, i); }
        }
        let mut v: Vec<(String, f64, usize)> = gene_best.into_iter().map(|(g, (q, i))| (g, q, i)).collect();
        v.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        if v.is_empty() { continue; }
        let best_gene = v[0].0.clone(); let best_q = v[0].1;
        loci.push(Locus { chrom, start0, end0, best_gene, best_q, gene_best: v });
    }
    loci.sort_by(|a, b| (a.chrom.clone(), a.start0).cmp(&(b.chrom.clone(), b.start0)));
    loci
}

fn auto_detect_genes(loci: &[Locus]) -> Vec<String> {
    let mut cand: Vec<(String, f64)> = Vec::new();
    let max_q = loci.iter().map(|l| l.best_q).fold(0.0f64, f64::max);
    for l in loci {
        if l.best_q < 150.0 { continue; }
        if l.best_q < 0.06 * max_q { continue; }
        cand.push((l.best_gene.clone(), l.best_q));
    }
    cand.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for (g, _) in cand { if seen.insert(g.clone()) { out.push(g); } }
    out
}

fn accepted_loci_for_gene(gene: &str, loci: &[Locus]) -> Vec<usize> {
    let mut out = Vec::new();
    for (i, l) in loci.iter().enumerate() {
        if let Some((_, q, _)) = l.gene_best.iter().find(|(g, _, _)| g == gene) {
            if *q >= 0.90 * l.best_q { out.push(i); }
        }
    }
    out
}

fn tx_order_blocks(blocks_asc: &[(u64, u64)], strand: char) -> Vec<(u64, u64)> {
    let mut v = blocks_asc.to_vec();
    if strand == '-' { v.reverse(); }
    v
}

fn classify_status(identity: f64, coverage: f64, muts: &[Mutation], ref_len_nt: usize) -> String {
    let has_ptc = muts.iter().any(|m| m.category == "premature_stop");
    let has_fs = muts.iter().any(|m| m.category == "frameshift");
    let has_splice = muts.iter().any(|m| m.category == "splice_site");
    let has_exon_loss = muts.iter().any(|m| m.category == "exon_loss" || m.category == "exon_missing");
    let has_start_stop = muts.iter().any(|m| m.category == "start_loss" || m.category == "stop_loss");
    let early_stop = has_ptc || has_fs || has_start_stop;
    if coverage < 0.5 { return "L".to_string(); }
    if early_stop || has_splice || has_exon_loss {
        if early_stop || coverage < 0.85 || has_exon_loss { return "L".to_string(); }
        return "UL".to_string();
    }
    if coverage < 0.9 { return "PI".to_string(); }
    if coverage >= 0.98 && identity >= 0.85 { return "FI".to_string(); }
    if identity >= 0.55 { return "I".to_string(); }
    "UL".to_string()
}

fn make_mutation(exon: String, triplet: String, ref_codon: String, chrom: String,
                 start0: Option<u64>, end0: Option<u64>, mut_type: &str, category: &str,
                 description: String, mut_id: String) -> Mutation {
    Mutation { exon, triplet, ref_codon, chrom, start0, end0,
        mut_type: mut_type.to_string(), category: category.to_string(), description,
        is_masked: "NOT_MASKED".to_string(), masking_reason: "-".to_string(), mut_id,
        coordinate_type: "query_observed".to_string() }
}

struct ProjectionOut {
    json: J,
    codon_ref: Option<String>,
    codon_query: Option<String>,
    prot_ref: Option<String>,
    prot_query: Option<String>,
    tx_name: String,
    query_tx: String,
}

#[allow(clippy::too_many_arguments)]
fn project_alignment(iso: &Isoform, ref_cds: &[u8], aln: &Alignment, qmap: &QMap,
                     gene_key: &str, proj_idx: usize, is_paralog: bool,
                     ref_protein_len: usize) -> ProjectionOut {
    let qseq = qmap.seqs.get(&aln.chrom).cloned().unwrap_or_default();
    let blocks_asc: Vec<(u64, u64)> = aln.cds_blocks.iter().map(|b| (b.start0, b.end0)).collect();
    // Query orientation comes from the miniprot alignment strand, NOT the reference strand:
    // orthologous loci can be inverted between reference and query assemblies.
    let qstrand = aln.strand;
    let blocks_tx = tx_order_blocks(&blocks_asc, qstrand);
    // ---- query CDS extraction + genomic coordinate map ----
    let mut qcds: Vec<u8> = Vec::new();
    let mut qcoords: Vec<u64> = Vec::new();
    for &(s, e) in &blocks_tx {
        let s = s as usize; let e = std::cmp::min(e as usize, qseq.len());
        if e <= s { continue; }
        let sl = &qseq[s..e];
        if qstrand == '-' {
            let rc = revcomp(sl);
            for &b in &rc { qcds.push(b.to_ascii_uppercase()); }
            for pos in (s..e).rev() { qcoords.push(pos as u64); }
        } else {
            for &b in sl { qcds.push(b.to_ascii_uppercase()); }
            for pos in s..e { qcoords.push(pos as u64); }
        }
    }
    let qprot = translate(&qcds);
    let qtx_name = format!("{}#{}", iso.tx_name, proj_idx);
    let (qorig_chrom, _) = qmap.orig(&aln.chrom, 0);
    let offset = qmap.map.get(&aln.chrom).map(|(_, o)| *o).unwrap_or(0);
    let map_pos = |local: u64| -> (String, u64) { qmap.orig(&aln.chrom, local) };
    // mapped blocks
    let mapped_blocks: Vec<(String, u64, u64)> = blocks_asc.iter().map(|&(s, e)| {
        let (c, os) = map_pos(s); (c, os, os + (e - s))
    }).collect();
    let orig_chrom = qmap.orig_chrom(&aln.chrom);
    let q_start0 = blocks_asc.iter().map(|(s, _)| *s).min().unwrap_or(0) + offset;
    let q_end0 = blocks_asc.iter().map(|(_, e)| *e).max().unwrap_or(0) + offset;
    let q_exons_mapped: Vec<(u64, u64)> = mapped_blocks.iter().map(|(_, s, e)| (*s, *e)).collect();

    // ---- reference blocks in transcript order & exon aa ranges ----
    let ref_blocks_tx = tx_order_blocks(&iso.cds_blocks, iso.strand);
    let ref_len = std::cmp::min(ref_cds.len(), iso.cds_blocks.iter().map(|(s, e)| (e - s) as usize).sum::<usize>().max(ref_cds.len()));
    let mut ref_exons_nt: Vec<(usize, usize)> = Vec::new(); // cumulative nt start/end in transcript CDS
    let mut cum = 0usize;
    for &(s, e) in &ref_blocks_tx {
        let l = (e - s) as usize;
        ref_exons_nt.push((cum, cum + l));
        cum += l;
    }
    let n_ref_exons = ref_blocks_tx.len();
    // ---- query blocks aa ranges from miniprot Target attributes ----
    // map each query block (ascending or descending order matches Target aa) to aa range 0-based half-open
    let mut qaa: Vec<(usize, usize)> = Vec::new();
    if aln.strand == '-' {
        // miniprot Target ranges: build from block attributes; blocks may be genomic ascending; use target ranges directly
        for b in &aln.cds_blocks {
            let a0 = if b.target_start > 0 { (b.target_start - 1) as usize } else { 0 };
            let a1 = if b.target_end > 0 { b.target_end as usize } else { a0 };
            qaa.push((a0, a1));
        }
        qaa.sort_unstable();
    } else {
        for b in &aln.cds_blocks {
            let a0 = if b.target_start > 0 { (b.target_start - 1) as usize } else { 0 };
            let a1 = if b.target_end > 0 { b.target_end as usize } else { a0 };
            qaa.push((a0, a1));
        }
        qaa.sort_unstable();
    }
    let qbounds: Vec<usize> = {
        let mut v: Vec<usize> = Vec::new();
        for &(a, b) in &qaa { v.push(a); v.push(b); }
        v.sort_unstable(); v.dedup(); v
    };
    let aa_near_boundary = |x: usize| -> bool { qbounds.iter().any(|&b| (b as i64 - x as i64).abs() <= 4) };

    // ---- mutations ----
    let mut muts: Vec<Mutation> = Vec::new();
    let mut exon_presence: Vec<String> = vec!["I".to_string(); n_ref_exons];
    let mut exon_ident: Vec<f64> = vec![aln.identity; n_ref_exons];
    let mut exon_qcoords: Vec<Option<(String, u64, u64)>> = vec![None; n_ref_exons];
    let mut exon_coord_type: Vec<String> = vec!["query_observed".to_string(); n_ref_exons];
    // find query block overlapping each ref exon aa range
    let total_ref_aa = ref_cds.len() / 3;
    let mut used_exon_loss: HashSet<usize> = HashSet::new();
    for i in 0..n_ref_exons {
        let (ns, ne) = ref_exons_nt[i];
        let a0 = ns / 3;
        let a1 = std::cmp::max(a0 + 1, (ne + 2) / 3);
        let alen = std::cmp::max(1, a1 - a0) as f64;
        let mut best_ov = 0.0f64;
        let mut best_qaa: Option<(usize, usize)> = None;
        for &(qa, qb) in &qaa {
            let ov = std::cmp::min(a1, qb).saturating_sub(std::cmp::max(a0, qa)) as f64;
            if ov > best_ov { best_ov = ov; best_qaa = Some((qa, qb)); }
        }
        let frac = best_ov / alen;
        // map best query aa range to genomic block coords (approx): find query block index with that aa range
        if let Some((qa, qb)) = best_qaa {
            let mut bi = 0usize;
            for (idx, b) in aln.cds_blocks.iter().enumerate() {
                let bs = if b.target_start > 0 { (b.target_start - 1) as usize } else { 0 };
                let be = if b.target_end > 0 { b.target_end as usize } else { bs };
                if bs == qa && be == qb { bi = idx; break; }
            }
            if bi < mapped_blocks.len() {
                let (c, s, e) = &mapped_blocks[bi];
                exon_qcoords[i] = Some((c.clone(), *s, *e));
            }
        }
        let mut lost = frac < 0.15;
        let mut boundary_lost = false;
        if a0 > 4 && a0 + 4 < total_ref_aa && !aa_near_boundary(a0) && frac >= 0.15 {
            boundary_lost = true;
        }
        if lost {
            exon_coord_type[i] = "reference_only".to_string();
            exon_qcoords[i] = None;
        } else if boundary_lost {
            exon_coord_type[i] = "query_inferred".to_string();
        } else if exon_qcoords[i].is_none() {
            exon_coord_type[i] = "unresolved".to_string();
        }
        if lost || boundary_lost {
            if used_exon_loss.insert(i) {
                exon_presence[i] = "D".to_string();
                let cat = if i == 0 || i + 1 == n_ref_exons { "exon_missing" } else { "exon_loss" };
                // A completely lost exon has no reliable query interval: do NOT reuse a
                // neighbouring observed block as if it were the deleted exon. Boundary-lost
                // exons keep an approximate (query_inferred) interval for display only.
                let (mchrom, ms, me) = if lost {
                    (String::new(), None, None)
                } else if let Some((c, s, e)) = &exon_qcoords[i] {
                    (c.clone(), Some(*s), Some(*e))
                } else {
                    let (cc, oo) = map_pos(aln.t_start0); (cc, Some(oo), Some(oo + 1))
                };
                let desc = if boundary_lost && !lost {
                    format!("Exon {} boundary lost/merged (exon loss, inferred query position)", i + 1)
                } else if lost {
                    format!("Exon {} lost in query (no aligned query exon; reference-only)", i + 1)
                } else { format!("Exon {} loss", i + 1) };
                let mut mm = make_mutation(format!("{}", i + 1), "-".to_string(), "-".to_string(),
                    mchrom, ms, me, "Deleted exon", cat, desc, format!("EXON_{}", i + 1));
                mm.coordinate_type = if lost { "reference_only".to_string() } else { "query_inferred".to_string() };
                muts.push(mm);
            }
        }
    }

    // ---- splice site check ----
    let canon_donor = |s: &str| s == "GT" || s == "GC";
    let mut splice_issues: HashSet<usize> = HashSet::new();
    let mut get2 = |pos: usize| -> String {
        if pos + 2 <= qseq.len() { String::from_utf8_lossy(&qseq[pos..pos + 2]).to_uppercase() } else { String::new() }
    };
    for i in 0..blocks_tx.len().saturating_sub(1) {
        let (bs1, be1) = blocks_tx[i];
        let (bs2, be2) = blocks_tx[i + 1];
        let (donor, acceptor, dpos, apos) = if qstrand == '+' {
            let d = get2(be1 as usize);
            let a = if bs2 >= 2 { get2(bs2 as usize - 2) } else { String::new() };
            (d, a, be1, if bs2 >= 2 { bs2 - 2 } else { bs2 })
        } else {
            // intron between be2..bs1 ; donor at genomic bs1-2..bs1 revcomp ; acceptor at be2..be2+2 revcomp
            let dseq = if bs1 >= 2 { revcomp(&qseq[bs1 as usize - 2..bs1 as usize]) } else { Vec::new() };
            let aseq = if (be2 as usize + 2) <= qseq.len() { revcomp(&qseq[be2 as usize..be2 as usize + 2]) } else { Vec::new() };
            (String::from_utf8_lossy(&dseq).to_uppercase().to_string(),
             String::from_utf8_lossy(&aseq).to_uppercase().to_string(),
             bs1.saturating_sub(2), be2)
        };
        if !canon_donor(&donor) && !donor.is_empty() {
            splice_issues.insert(i);
            let (c, os) = map_pos(dpos);
            muts.push(make_mutation(format!("{}", i + 1), "-".to_string(), "-".to_string(), c,
                Some(os), Some(os + 2), "SSMD", "splice_site",
                format!("Non-canonical splice donor {} at exon {} (expected GT/GC)", donor, i + 1),
                format!("SPLICE_D_{}", i + 1)));
        }
        if acceptor != "AG" && !acceptor.is_empty() {
            splice_issues.insert(i);
            let (c, os) = map_pos(apos);
            muts.push(make_mutation(format!("{}", i + 2), "-".to_string(), "-".to_string(), c,
                Some(os), Some(os + 2), "SSMA", "splice_site",
                format!("Non-canonical splice acceptor {} at exon {} (expected AG)", acceptor, i + 2),
                format!("SPLICE_A_{}", i + 2)));
        }
    }

    // ---- nucleotide alignment & sequence mutations ----
    let mut codon_ref_s: Option<String> = None;
    let mut codon_query_s: Option<String> = None;
    let mut prot_ref_s: Option<String> = None;
    let mut prot_query_s: Option<String> = None;
    // Frameshift / premature-stop calls are trusted from miniprot's own alignment (fs/st),
    // which is frameshift-aware; the nucleotide global aligner below is used for codon
    // alignment, in-frame indels and start/stop-loss details, and can scatter a single
    // in-frame insertion across divergent orthologs into spurious 1-2 bp gaps.
    let mut added_fs_event = false;
    let mut added_stop_event = false;
    let add_mp_events = |muts: &mut Vec<Mutation>, added_fs: &mut bool, added_stop: &mut bool| {
        let (c, o) = map_pos(aln.t_start0);
        if aln.fs > 0 && !*added_fs {
            muts.push(make_mutation("1".to_string(), "-".to_string(), "-".to_string(), c.clone(), Some(o), Some(o + 1),
                "FS", "frameshift", format!("Frameshift reported by miniprot (count={})", aln.fs), "FS_MP".to_string()));
            *added_fs = true;
        }
        if aln.st > 0 && !*added_stop {
            muts.push(make_mutation("1".to_string(), "-".to_string(), "-".to_string(), c, Some(o), Some(o + 1),
                "STOP", "premature_stop", format!("Stop codon reported by miniprot (count={})", aln.st), "STOP_MP".to_string()));
            *added_stop = true;
        }
    };
    if let Some(aln_nt) = global_align(ref_cds, &qcds) {
        let nt_muts = detect_nt_mutations(ref_cds, &qcds, &aln_nt);
        for nm in nt_muts {
            let cat = nm.category.clone();
            if cat == "frameshift" {
                if aln.fs == 0 { continue; }
                added_fs_event = true;
            }
            if cat == "premature_stop" {
                if aln.st == 0 { continue; }
                added_stop_event = true;
            }
            // determine exon number from ref_pos
            let mut exon_no = 1usize;
            for (ei, &(ns, ne)) in ref_exons_nt.iter().enumerate() {
                if nm.ref_pos >= ns && nm.ref_pos < ne { exon_no = ei + 1; break; }
                if nm.ref_pos >= ne { exon_no = ei + 1; }
            }
            let qpos_local = nm.query_pos.and_then(|i| qcoords.get(i).cloned());
            let (chrom, start0, end0) = match qpos_local {
                Some(p) => { let (c, o) = map_pos(p); (c, Some(o), Some(o + 1)) }
                None => { let (c, o) = map_pos(aln.t_start0); (c, Some(o), Some(o + 1)) }
            };
            let mtype = nm.kind.clone();
            // avoid duplicate start/stop/frameshift when coverage very low
            muts.push(make_mutation(format!("{}", exon_no), if nm.ref_pos < ref_cds.len() / 3 { format!("{}", nm.ref_pos / 3 + 1) } else { "-".to_string() },
                nm.codon_ref.clone(), chrom, start0, end0, &mtype, &cat, nm.description.clone(),
                format!("{}_{}", mtype.to_uppercase(), muts.len() + 1)));
        }
        add_mp_events(&mut muts, &mut added_fs_event, &mut added_stop_event);
        let (cr, cq) = format_codon_alignment(&aln_nt);
        codon_ref_s = Some(cr);
        codon_query_s = Some(cq);
        // simple protein alignment derived from codon chunks
        let r_tokens: Vec<&str> = codon_ref_s.as_ref().unwrap().split(' ').collect();
        let q_tokens: Vec<&str> = codon_query_s.as_ref().unwrap().split(' ').collect();
        let mut pr = String::new(); let mut pq = String::new();
        for (rt, qt) in r_tokens.iter().zip(q_tokens.iter()) {
            let rb = rt.as_bytes(); let qb = qt.as_bytes();
            if rb.len() == 3 && rb.iter().all(|&b| b != b'-') { pr.push(codon_aa(rb) as char); } else { pr.push('X'); }
            if qb.len() == 3 && qb.iter().all(|&b| b != b'-') { pq.push(codon_aa(qb) as char); } else { pq.push('X'); }
        }
        prot_ref_s = Some(pr); prot_query_s = Some(pq);
    } else {
        // huge alignment fallback: use miniprot attributes
        add_mp_events(&mut muts, &mut added_fs_event, &mut added_stop_event);
    }

    // ---- exon info ----
    let mut exon_infos: Vec<ExonInfo> = Vec::new();
    for i in 0..n_ref_exons {
        let pres = exon_presence[i].clone();
        let ctype = exon_coord_type[i].clone();
        let (chrom, s0, e0) = if ctype == "reference_only" {
            (String::new(), None, None)
        } else {
            match &exon_qcoords[i] {
                Some((c, s, e)) => (c.clone(), Some(*s), Some(*e)),
                None => { let (c, o) = map_pos(aln.t_start0); (c, Some(o), Some(o + 1)) }
            }
        };
        let acc = if i == 0 { "FIRST_EXON".to_string() } else if splice_issues.contains(&(i - 1)) { "ACC_UNSUPPORTED".to_string() } else { "ACC_SUPPORTED".to_string() };
        let don = if i + 1 == n_ref_exons { "LAST_EXON".to_string() } else if splice_issues.contains(&i) { "DONOR_UNSUPPORTED".to_string() } else { "DONOR_SUPPORTED".to_string() };
        let (ref_s, ref_e) = ref_blocks_tx.get(i).cloned().unwrap_or((0, 0));
        exon_infos.push(ExonInfo { exon: (i + 1) as i32, chrom, start0: s0, end0: e0, presence: pres,
            was_aligned: if exon_qcoords[i].is_some() { "ALIGNED".to_string() } else { "UNALIGNED".to_string() },
            alignment_class: if aln.identity >= 0.7 { "HQ".to_string() } else if aln.identity >= 0.5 { "LQ".to_string() } else { "NA".to_string() },
            identity: exon_ident[i], acceptor_support: acc, donor_support: don,
            found_in_expected_locus: "INCL".to_string(),
            ref_start0: ref_s, ref_end0: ref_e, coordinate_type: ctype });
    }

    // ---- classify ----
    let coverage = aln_coverage(aln);
    let mut status = classify_status(aln.identity, coverage, &muts, ref_cds.len());
    if is_paralog { status = "PG".to_string(); }

    // ---- JSON ----
    let mut mvals: Vec<J> = Vec::new();
    for m in &muts {
        mvals.push(J::Obj(vec![
            ("exon".to_string(), J::Str(m.exon.clone())),
            ("triplet".to_string(), J::Str(m.triplet.clone())),
            ("ref_codon".to_string(), J::Str(m.ref_codon.clone())),
            ("chrom".to_string(), J::Str(m.chrom.clone())),
            ("start".to_string(), m.start0.map(|x| J::Int(x as i64)).unwrap_or(J::Null)),
            ("end".to_string(), m.end0.map(|x| J::Int(x as i64)).unwrap_or(J::Null)),
            ("type".to_string(), J::Str(m.mut_type.clone())),
            ("category".to_string(), J::Str(m.category.clone())),
            ("description".to_string(), J::Str(m.description.clone())),
            ("is_masked".to_string(), J::Str(m.is_masked.clone())),
            ("masking_reason".to_string(), J::Str(m.masking_reason.clone())),
            ("mut_id".to_string(), J::Str(m.mut_id.clone())),
            ("coordinate_type".to_string(), J::Str(m.coordinate_type.clone())),
        ]));
    }
    let mut evals: Vec<J> = Vec::new();
    for e in &exon_infos {
        evals.push(J::Obj(vec![
            ("exon".to_string(), J::Int(e.exon as i64)),
            ("chrom".to_string(), J::Str(e.chrom.clone())),
            ("start".to_string(), e.start0.map(|x| J::Int(x as i64)).unwrap_or(J::Null)),
            ("end".to_string(), e.end0.map(|x| J::Int(x as i64)).unwrap_or(J::Null)),
            ("exon_presence".to_string(), J::Str(e.presence.clone())),
            ("was_aligned".to_string(), J::Str(e.was_aligned.clone())),
            ("alignment_class".to_string(), J::Str(e.alignment_class.clone())),
            ("identity".to_string(), J::Num(e.identity)),
            ("acceptor_support".to_string(), J::Str(e.acceptor_support.clone())),
            ("donor_support".to_string(), J::Str(e.donor_support.clone())),
            ("found_in_expected_locus".to_string(), J::Str(e.found_in_expected_locus.clone())),
            ("ref_start0".to_string(), J::Int(e.ref_start0 as i64)),
            ("ref_end0".to_string(), J::Int(e.ref_end0 as i64)),
            ("coordinate_type".to_string(), J::Str(e.coordinate_type.clone())),
        ]));
    }
    let blocks_json = |bl: &[(String, u64, u64)]| -> J {
        J::Arr(bl.iter().map(|(c, s, e)| J::Arr(vec![J::Str(c.clone()), J::Int(*s as i64), J::Int(*e as i64)])).collect())
    };
    let ref_exons_mapped: Vec<(String, u64, u64)> = {
        let mut v = Vec::new();
        let mut cum_off = 0u64;
        let _ = cum_off;
        for &(s, e) in &iso.exons {
            // reference exons in original genome coords (bed 0-based); isoform strand kept separately
            v.push((iso.chrom.clone(), s, e));
        }
        v
    };
    let ref_cds_blocks_mapped: Vec<(String, u64, u64)> = iso.cds_blocks.iter().map(|&(s, e)| (iso.chrom.clone(), s, e)).collect();
    let mut obj_fields: Vec<(String, J)> = vec![
        ("tx_name".to_string(), J::Str(iso.tx_name.clone())),
        ("query_tx".to_string(), J::Str(qtx_name.clone())),
        ("ref_gene".to_string(), J::Str(gene_key.to_string())),
        ("has_query".to_string(), J::Bool(true)),
        ("is_paralog".to_string(), J::Bool(is_paralog)),
        ("query_chrom".to_string(), J::Str(orig_chrom.clone())),
        ("query_start0".to_string(), J::Int(q_start0 as i64)),
        ("query_end0".to_string(), J::Int(q_end0 as i64)),
        ("query_start1".to_string(), J::Int(q_start0 as i64 + 1)),
        ("query_end".to_string(), J::Int(q_end0 as i64)),
        ("strand".to_string(), J::Str(aln.strand.to_string())),
        ("query_exons".to_string(), blocks_json(&mapped_blocks)),
        ("query_cds_blocks".to_string(), blocks_json(&mapped_blocks)),
        ("ref_exons".to_string(), blocks_json(&ref_exons_mapped)),
        ("ref_cds_blocks".to_string(), blocks_json(&ref_cds_blocks_mapped)),
        ("ref_chrom".to_string(), J::Str(iso.chrom.clone())),
        ("ref_start1".to_string(), J::Int(iso.start0 as i64 + 1)),
        ("ref_end".to_string(), J::Int(iso.end0 as i64)),
        ("ref_strand".to_string(), J::Str(iso.strand.to_string())),
        ("loss_status".to_string(), J::Str(status.clone())),
        ("orthology_class".to_string(), J::Str(if is_paralog { "paralog" } else if status == "L" || status == "M" { "one2zero" } else { "one2one" }.to_string())),
        ("orthology_score".to_string(), J::Num(aln.identity * coverage)),
        ("identity".to_string(), J::Num(aln.identity)),
        ("coverage".to_string(), J::Num(coverage)),
        ("score".to_string(), J::Num(aln.score)),
        ("cds_seq".to_string(), J::Str(String::from_utf8_lossy(&qcds).to_string())),
        ("protein_seq".to_string(), J::Str(String::from_utf8_lossy(&qprot).to_string())),
        ("ref_protein_len".to_string(), J::Int(ref_protein_len as i64)),
        ("ref_cds_len".to_string(), J::Int(ref_cds.len() as i64)),
        ("mutations".to_string(), J::Arr(mvals)),
        ("exons".to_string(), J::Arr(evals)),
    ];
    ProjectionOut {
        json: J::Obj(std::mem::take(&mut obj_fields)),
        codon_ref: codon_ref_s, codon_query: codon_query_s,
        prot_ref: prot_ref_s, prot_query: prot_query_s,
        tx_name: iso.tx_name.clone(), query_tx: qtx_name,
    }
}

fn missing_projection_json(iso: &Isoform, ref_cds_len: usize, ref_protein_len: usize, gene_key: &str,
                           status: &str, orth_class: &str, reason: &str) -> J {
    let blocks_json = |bl: &[(u64, u64)]| -> J {
        J::Arr(bl.iter().map(|(s, e)| J::Arr(vec![J::Str(iso.chrom.clone()), J::Int(*s as i64), J::Int(*e as i64)])).collect())
    };
    J::Obj(vec![
        ("tx_name".to_string(), J::Str(iso.tx_name.clone())),
        ("query_tx".to_string(), J::Str(String::new())),
        ("ref_gene".to_string(), J::Str(gene_key.to_string())),
        ("has_query".to_string(), J::Bool(false)),
        ("is_paralog".to_string(), J::Bool(false)),
        ("query_chrom".to_string(), J::Str(String::new())),
        ("query_start0".to_string(), J::Null),
        ("query_end0".to_string(), J::Null),
        ("query_start1".to_string(), J::Null),
        ("query_end".to_string(), J::Null),
        ("strand".to_string(), J::Str(iso.strand.to_string())),
        ("query_exons".to_string(), J::Arr(vec![])),
        ("query_cds_blocks".to_string(), J::Arr(vec![])),
        ("ref_exons".to_string(), blocks_json(&iso.exons)),
        ("ref_cds_blocks".to_string(), blocks_json(&iso.cds_blocks)),
        ("ref_chrom".to_string(), J::Str(iso.chrom.clone())),
        ("ref_start1".to_string(), J::Int(iso.start0 as i64 + 1)),
        ("ref_end".to_string(), J::Int(iso.end0 as i64)),
        ("ref_strand".to_string(), J::Str(iso.strand.to_string())),
        ("loss_status".to_string(), J::Str(status.to_string())),
        ("orthology_class".to_string(), J::Str(orth_class.to_string())),
        ("orthology_score".to_string(), J::Num(0.0)),
        ("identity".to_string(), J::Num(0.0)),
        ("coverage".to_string(), J::Num(0.0)),
        ("score".to_string(), J::Num(0.0)),
        ("cds_seq".to_string(), J::Str(String::new())),
        ("protein_seq".to_string(), J::Str(String::new())),
        ("ref_protein_len".to_string(), J::Int(ref_protein_len as i64)),
        ("ref_cds_len".to_string(), J::Int(ref_cds_len as i64)),
        ("mutations".to_string(), J::Arr(vec![])),
        ("exons".to_string(), J::Arr(vec![])),
        ("status_reason".to_string(), J::Str(reason.to_string())),
    ])
}

pub struct ProjectConfig {
    pub mode: String,
    pub input: String,
    pub refdir: String,
    pub species: String,
    pub outdir: String,
    pub json_path: String,
    pub query_name: String,
    pub genes: Vec<String>,
    pub protein: Option<String>,
    pub threads: usize,
    pub cache_dir: String,
}

fn write_iso_protein_fasta(db: &RefDb, genes: &[String], path: &str) -> Result<(), String> {
    let mut f = File::create(path).map_err(|e| e.to_string())?;
    let mut n = 0;
    for g in genes {
        if let Some(txs) = db.gene_to_tx.get(g) {
            for tx in txs {
                if let Some(seq) = db.proteins.get(tx) {
                    writeln!(f, ">{}", tx).map_err(|e| e.to_string())?;
                    let s = String::from_utf8_lossy(seq);
                    let b = s.as_bytes();
                    let mut i = 0;
                    while i < b.len() {
                        let e = std::cmp::min(i + 60, b.len());
                        f.write_all(&b[i..e]).map_err(|e| e.to_string())?;
                        f.write_all(b"\n").map_err(|e| e.to_string())?;
                        i = e;
                    }
                    n += 1;
                }
            }
        }
    }
    if n == 0 { return Err(format!("no isoform proteins found for genes {:?}", genes)); }
    Ok(())
}

fn write_protein_file(seqs: &[(String, Vec<u8>)], path: &str) -> Result<(), String> {
    let mut f = File::create(path).map_err(|e| e.to_string())?;
    for (name, seq) in seqs {
        writeln!(f, ">{}", name).map_err(|e| e.to_string())?;
        let s = String::from_utf8_lossy(seq);
        let b = s.as_bytes();
        let mut i = 0;
        while i < b.len() {
            let e = std::cmp::min(i + 60, b.len());
            f.write_all(&b[i..e]).map_err(|e| e.to_string())?;
            f.write_all(b"\n").map_err(|e| e.to_string())?;
            i = e;
        }
    }
    Ok(())
}

fn match_proteins_to_genes(db: &RefDb, prot_path: &str) -> Result<Vec<String>, String> {
    let prots = read_fasta(prot_path).map_err(|e| e.to_string())?;
    let mut best_prot_per_gene: HashMap<String, (String, Vec<u8>)> = HashMap::new();
    for (tx, seq) in &db.proteins {
        let g = db.gene_of_tx(tx);
        let better = match best_prot_per_gene.get(&g) { Some((_, s)) => seq.len() > s.len(), None => true };
        if better { best_prot_per_gene.insert(g, (tx.clone(), seq.clone())); }
    }
    let mut gene_sets: Vec<(String, Vec<u32>)> = best_prot_per_gene.iter().map(|(g, (_, s))| (g.clone(), aa5_set(s))).collect();
    gene_sets.sort_by(|a, b| a.0.cmp(&b.0));
    let mut out: Vec<String> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    for p in prots {
        let ps = aa5_set(&p.seq);
        let mut best: Option<(String, f64)> = None;
        for (g, gs) in &gene_sets {
            let ov = aa5_overlap(&ps, gs);
            if best.is_none() || ov > best.as_ref().unwrap().1 { best = Some((g.clone(), ov)); }
        }
        if let Some((g, ov)) = best {
            eprintln!("[qmfast] input protein {} -> reference gene {} (aa5 overlap {:.2})", p.name, g, ov);
            if ov >= 0.06 && seen.insert(g.clone()) { out.push(g); }
            else if ov < 0.06 { eprintln!("[qmfast] warn: weak match for {} (overlap {:.2})", p.name, ov); }
        }
    }
    if out.is_empty() { return Err("Could not match input protein(s) to any reference gene".to_string()); }
    Ok(out)
}

fn paralog_panel(db: &RefDb, genes: &[String], path: &str, max_related: usize) -> Result<(), String> {
    // select target canonical + top related genes by 5-mer overlap
    let mut best_gene_prot: HashMap<String, Vec<u8>> = HashMap::new();
    for (tx, seq) in &db.proteins {
        let g = db.gene_of_tx(tx);
        let better = match best_gene_prot.get(&g) { Some(s) => seq.len() > s.len(), None => true };
        if better { best_gene_prot.insert(g, seq.clone()); }
    }
    // Precompute 5-mer sets once per protein (avoids recomputing them per candidate gene).
    let set_cache: Vec<(String, Vec<u32>)> = best_gene_prot.iter()
        .map(|(g, s)| (g.clone(), aa5_set(s))).collect();
    let mut chosen: HashSet<String> = genes.iter().cloned().collect();
    for g in genes {
        if let Some(ts) = set_cache.iter().find(|(g2, _)| g2 == g).map(|(_, s)| s) {
            let mut sims: Vec<(f64, String)> = Vec::new();
            for (g2, s2) in &set_cache {
                if g2 == g { continue; }
                let ov = aa5_overlap(ts, s2);
                if ov >= 0.12 { sims.push((ov, g2.clone())); }
            }
            sims.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
            for (_, g2) in sims.into_iter().take(max_related) { chosen.insert(g2); }
        }
    }
    let mut seqs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut keys: Vec<String> = chosen.into_iter().collect();
    keys.sort();
    for g in keys {
        if let Some(s) = best_gene_prot.get(&g) { seqs.push((format!("{}|canon", g), s.clone())); }
    }
    write_protein_file(&seqs, path)
}

struct GeneOutcome {
    gene_json: J,
    projs: Vec<ProjectionOut>,
}

#[allow(clippy::too_many_arguments)]
fn project_genes(db: &RefDb, genes: &[String], loci: &[Locus], iso_alns: &[Alignment],
                 screen_alns: &[Alignment], qmap: &QMap, timer: &mut Timer) -> Result<Vec<GeneOutcome>, String> {
    let mut outcomes = Vec::new();
    for gene in genes {
        let meta = db.genes.get(gene).cloned();
        let txs = db.gene_to_tx.get(gene).cloned().unwrap_or_default();
        let accepted = accepted_loci_for_gene(gene, loci);
        // raw hits in screen for gene
        let raw_hits: Vec<&Alignment> = screen_alns.iter().filter(|a| screen_gene_name(a, db) == *gene && aln_coverage(a) >= 0.30 && a.score >= 80.0).collect();
        let mut projs: Vec<ProjectionOut> = Vec::new();
        let mut has_any_query = false;
        let mut gene_status: Option<String> = None;
        // paralog notes
        let mut paralog_hits: Vec<J> = Vec::new();
        for li in 0..loci.len() {
            let l = &loci[li];
            if !accepted.contains(&li) {
                if let Some((_, q, ai)) = l.gene_best.iter().find(|(g, _, _)| g == gene) {
                    let comp = if l.best_gene == *gene { "" } else { &l.best_gene };
                    if !comp.is_empty() {
                        let ca = &screen_alns[*ai];
                        let ba = l.gene_best.first().and_then(|(_, _, bi)| screen_alns.get(*bi));
                        paralog_hits.push(J::Obj(vec![
                            ("gene".to_string(), J::Str(l.best_gene.clone())),
                            ("chrom".to_string(), J::Str(qmap.orig_chrom(&l.chrom))),
                            ("start0".to_string(), J::Int((l.start0 + qmap.map.get(&l.chrom).map(|x| x.1).unwrap_or(0)) as i64)),
                            ("end0".to_string(), J::Int((l.end0 + qmap.map.get(&l.chrom).map(|x| x.1).unwrap_or(0)) as i64)),
                            ("best_gene_identity".to_string(), J::Num(ba.map(|x| x.identity).unwrap_or(0.0))),
                            ("best_gene_score".to_string(), J::Num(ba.map(|x| x.score).unwrap_or(0.0))),
                            ("target_gene_identity".to_string(), J::Num(ca.identity)),
                            ("target_gene_score".to_string(), J::Num(ca.score)),
                            ("target_gene_quality".to_string(), J::Num(*q)),
                            ("best_gene_quality".to_string(), J::Num(l.best_q)),
                        ]));
                    }
                }
            }
        }
        if accepted.is_empty() {
            let st = if raw_hits.is_empty() && paralog_hits.is_empty() { "M" } else { "L" };
            let orth = "one2zero";
            let reason = if st == "L" {
                let comps: Vec<String> = paralog_hits.iter().filter_map(|j| if let J::Obj(v) = j {
                    v.iter().find(|(k, _)| k == "gene").and_then(|(_, val)| if let J::Str(s) = val { Some(s.clone()) } else { None })
                } else { None }).collect();
                format!("Paralogous-only hits detected; best-matching reference gene(s) at this locus: {}", comps.join(", "))
            } else { "No significant protein alignment to query".to_string() };
            for tx in &txs {
                let iso = match db.isoforms.get(tx) { Some(x) => x.clone(), None => continue };
                let ref_cds = db.cds_seq(&iso);
                let plen = db.proteins.get(tx).map(|s| s.len()).unwrap_or(0);
                projs.push(ProjectionOut { json: missing_projection_json(&iso, ref_cds.len(), plen, gene, st, orth, &reason),
                    codon_ref: None, codon_query: None, prot_ref: None, prot_query: None,
                    tx_name: tx.clone(), query_tx: String::new() });
            }
            gene_status = Some(st.to_string());
            let gene_json = build_gene_json(gene, meta.as_ref(), gene_status.unwrap_or("M".to_string()), &reason, &projs, &paralog_hits);
            outcomes.push(GeneOutcome { gene_json, projs });
            continue;
        }
        // accepted loci: project each isoform against best alignment in each accepted locus
        for tx in &txs {
            let iso = match db.isoforms.get(tx) { Some(x) => x.clone(), None => continue };
            let ref_cds = db.cds_seq(&iso);
            let plen = db.proteins.get(tx).map(|s| s.len()).unwrap_or(0);
            let mut iso_hits: Vec<&Alignment> = iso_alns.iter().filter(|a| a.protein == *tx).collect();
            let mut produced = false;
            for (pi, &li) in accepted.iter().enumerate() {
                let l = &loci[li];
                // choose best isoform alignment overlapping this locus
                let mut cand: Vec<&Alignment> = iso_hits.iter().cloned()
                    .filter(|a| a.chrom == l.chrom && a.t_start0 <= l.end0 + 2000 && a.t_end0 + 2000 >= l.start0)
                    .collect();
                cand.sort_by(|a, b| aln_quality(b).partial_cmp(&aln_quality(a)).unwrap_or(std::cmp::Ordering::Equal));
                if let Some(a) = cand.first() {
                    // skip duplicates if isoform already projected at nearly identical coords
                    let dup = projs.iter().any(|p| { let _ = p; false });
                    let _ = dup;
                    let out = project_alignment(&iso, &ref_cds, a, qmap, gene, pi + 1, false, plen);
                    projs.push(out);
                    produced = true;
                    has_any_query = true;
                }
            }
            if !produced {
                // isoform not found in accepted loci
                let st = if !raw_hits.is_empty() || !paralog_hits.is_empty() { "L" } else { "M" };
                projs.push(ProjectionOut { json: missing_projection_json(&iso, ref_cds.len(), plen, gene, st, "one2zero", "Isoform not projected in accepted ortholog locus"),
                    codon_ref: None, codon_query: None, prot_ref: None, prot_query: None,
                    tx_name: tx.clone(), query_tx: String::new() });
            }
        }
        // aggregate gene status by priority FI > I > PI > UL > L > M
        let prio = |s: &str| -> i32 { match s { "FI" => 0, "I" => 1, "PI" => 2, "UL" => 3, "L" => 4, "M" => 5, _ => 6 } };
        let mut best_st = "M".to_string();
        for p in &projs {
            let st = p.json_obj_get("loss_status").unwrap_or_default();
            if prio(&st) < prio(&best_st) { best_st = st; }
        }
        if !has_any_query && raw_hits.is_empty() { best_st = "M".to_string(); }
        let reason = if best_st == "FI" || best_st == "I" { "Orthologous projection accepted".to_string() } else { format!("Projection status {} from alignment/mutation classification", best_st) };
        let gene_json = build_gene_json(gene, meta.as_ref(), best_st.clone(), &reason, &projs, &paralog_hits);
        outcomes.push(GeneOutcome { gene_json, projs });
    }
    Ok(outcomes)
}

trait JsonObjGet { fn json_obj_get(&self, key: &str) -> Option<String>; }
impl JsonObjGet for ProjectionOut {
    fn json_obj_get(&self, key: &str) -> Option<String> {
        if let J::Obj(v) = &self.json {
            for (k, val) in v {
                if k == key {
                    return match val { J::Str(s) => Some(s.clone()), _ => None };
                }
            }
        }
        None
    }
}

fn build_gene_json(gene: &str, meta: Option<&crate::refdb::GeneMeta>, status: String, reason: &str,
                   projs: &[ProjectionOut], paralog_hits: &[J]) -> J {
    let tx_json: Vec<J> = projs.iter().map(|p| p.json.clone()).collect();
    let mut fields = vec![
        ("gene_key".to_string(), J::Str(gene.to_string())),
        ("gene_name".to_string(), J::Str(gene.to_string())),
        ("status".to_string(), J::Str(status)),
        ("status_reason".to_string(), J::Str(reason.to_string())),
        ("transcripts".to_string(), J::Arr(tx_json)),
        ("paralog_hits".to_string(), J::Arr(paralog_hits.to_vec())),
    ];
    if let Some(m) = meta {
        fields.push(("ref_chrom".to_string(), J::Str(m.chrom.clone())));
        fields.push(("ref_start1".to_string(), J::Int(m.start1 as i64)));
        fields.push(("ref_end".to_string(), J::Int(m.end as i64)));
        fields.push(("ref_strand".to_string(), J::Str(m.strand.to_string())));
    }
    J::Obj(fields)
}

fn write_codon_outputs(outdir: &str, outcomes: &[GeneOutcome]) -> std::io::Result<()> {
    let cdir = format!("{}/codon_alignment", outdir);
    std::fs::create_dir_all(&cdir)?;
    let mut fcod = File::create(format!("{}/all_codon_alignment.fa", cdir))?;
    let mut fpro = File::create(format!("{}/all_protein_alignment.fa", cdir))?;
    for g in outcomes {
        for p in &g.projs {
            if let (Some(cr), Some(cq)) = (&p.codon_ref, &p.codon_query) {
                let hdr = format!("{}| 1 | CODON", p.query_tx.replace('#', "_"));
                writeln!(fcod, ">{} | REFERENCE", hdr)?;
                for chunk in cr.as_bytes().chunks(60) { fcod.write_all(chunk)?; fcod.write_all(b"\n")?; }
                writeln!(fcod, ">{} | QUERY", hdr)?;
                for chunk in cq.as_bytes().chunks(60) { fcod.write_all(chunk)?; fcod.write_all(b"\n")?; }
            }
            if let (Some(pr), Some(pq)) = (&p.prot_ref, &p.prot_query) {
                let hdr = format!("{} | PROT", p.query_tx.replace('#', "_"));
                writeln!(fpro, ">{} | REFERENCE\n{}", hdr, pr)?;
                writeln!(fpro, ">{} | QUERY\n{}", hdr, pq)?;
            }
        }
    }
    Ok(())
}

pub fn cmd_project(cfg: &ProjectConfig) -> Result<(), String> {
    let mut timer = Timer::new();
    let outdir = cfg.outdir.trim_end_matches('/').to_string();
    let workdir = format!("{}/work", outdir);
    std::fs::create_dir_all(&workdir).map_err(|e| e.to_string())?;
    let db = RefDb::load_cached(&cfg.refdir, &cfg.cache_dir)?;
    timer.mark("reference models loaded");
    let canon = ensure_canonical_proteins(&cfg.refdir)?;
    timer.mark("canonical proteins ready");
    // Pre-resolve explicitly requested genes or input proteins before any miniprot run
    let mut pre_genes: Vec<String> = Vec::new();
    for g in &cfg.genes {
        if db.gene_to_tx.contains_key(g) { pre_genes.push(g.clone()); }
        else {
            let hits = db.find_gene_by_name(g);
            if hits.is_empty() { eprintln!("[qmfast] warn: gene {} not found in reference", g); }
            else { for h in hits { if !pre_genes.contains(&h) { pre_genes.push(h); } } }
        }
    }
    if pre_genes.is_empty() {
        if let Some(ref pp) = cfg.protein {
            pre_genes = match_proteins_to_genes(&db, pp)?;
        }
    }
    if !pre_genes.is_empty() { eprintln!("[qmfast] pre-resolved target genes: {}", pre_genes.join(", ")); }
    let mut logs: Vec<J> = Vec::new();
    let mut windows_json: Vec<J> = Vec::new();

    // ---------------- prepare query QMap ----------------
    let (qmap, screen_target, isoform_target, screen_gff_path, iso_gff_path, genome_fai_opt) = if cfg.mode == "window" {
        let recs = read_fasta(&cfg.input).map_err(|e| e.to_string())?;
        if recs.is_empty() { return Err("empty window FASTA".to_string()); }
        let mut seqs = HashMap::new();
        let mut map = HashMap::new();
        for r in recs {
            let seq = r.seq.into_iter().map(|b| b.to_ascii_uppercase()).collect::<Vec<u8>>();
            map.insert(r.name.clone(), (r.name.clone(), 0u64));
            seqs.insert(r.name, seq);
        }
        let qmap = QMap { seqs, map };
        let screen_file = if pre_genes.is_empty() {
            // Fast auto gene identification: use protein 6-mer k-mer matching to propose
            // candidate genes, then run miniprot only on this small panel (+ paralogs)
            // instead of scanning the whole reference proteome.
            let cands: Vec<String> = match crate::aa_kmer::top_genes_for_window(&cfg.refdir, &canon, &cfg.input, 20) {
                Ok(rows) => {
                    let top_score = rows.iter().map(|r| r.1).fold(0.0f64, f64::max);
                    rows.into_iter()
                        .filter(|(g, score, matched)| *matched >= 10 && *score >= 0.12 * top_score && db.gene_to_tx.contains_key(g))
                        .take(6)
                        .map(|(g, _, _)| g)
                        .collect()
                }
                Err(_) => Vec::new(),
            };
            if !cands.is_empty() {
                let panel = format!("{}/screen_panel.fa", workdir);
                paralog_panel(&db, &cands, &panel, 25)?;
                eprintln!("[qmfast] protein 6-mer candidate genes: {}", cands.join(", "));
                panel
            } else { canon.clone() }
        } else {
            let panel = format!("{}/screen_panel.fa", workdir);
            paralog_panel(&db, &pre_genes, &panel, 25)?;
            panel
        };
        (qmap, screen_file, String::new(), format!("{}/screen.gff", workdir), format!("{}/isoforms_mp.gff", workdir), None)
    } else {
        // genome mode: build index/windows first
        let cache_fai = format!("{}/query.qfai", workdir);
        let fai = Fai::load_or_build(&cfg.input, &cache_fai).map_err(|e| format!("cannot index query genome: {}", e))?;
        // target genes were pre-resolved above
        let genes = pre_genes.clone();
        if genes.is_empty() {
            return Err("Genome mode requires target genes (-gene) or a protein FASTA".to_string());
        }
        // target proteins: longest per gene
        let mut tseq: Vec<(String, Vec<u8>)> = Vec::new();
        for g in &genes {
            if let Some(txs) = db.gene_to_tx.get(g) {
                let mut best: Option<&Vec<u8>> = None;
                for tx in txs {
                    if let Some(s) = db.proteins.get(tx) {
                        if best.is_none() || s.len() > best.unwrap().len() { best = Some(s); }
                    }
                }
                if let Some(s) = best { tseq.push((format!("{}|canon", g), s.clone())); }
            }
        }
        let target_fa = format!("{}/targets.fa", workdir);
        write_protein_file(&tseq, &target_fa)?;
        // cached miniprot genome index
        let meta = std::fs::metadata(&cfg.input).map_err(|e| e.to_string())?;
        let mut key: u64 = 1469598103934665603;
        for b in cfg.input.as_bytes() { key ^= *b as u64; key = key.wrapping_mul(1099511628211); }
        key ^= meta.len(); key = key.wrapping_mul(1099511628211);
        let mpi_dir = format!("{}/mpi", cfg.cache_dir);
        std::fs::create_dir_all(&mpi_dir).map_err(|e| e.to_string())?;
        let idx_path = format!("{}/{:016x}.mpi", mpi_dir, key);
        if !Path::new(&idx_path).exists() || std::fs::metadata(&idx_path).map(|m| m.len()).unwrap_or(0) < 1000 {
            eprintln!("[qmfast] building miniprot genome index (cached for reuse): {}", cfg.input);
            let mut cmd = std::process::Command::new("miniprot");
            cmd.arg("-d").arg(&idx_path).arg(&cfg.input)
               .stdout(std::process::Stdio::null())
               .stderr(std::process::Stdio::from(File::create(format!("{}/index.log", workdir)).map_err(|e| e.to_string())?));
            let st = cmd.status().map_err(|e| format!("miniprot index build failed: {}", e))?;
            if !st.success() { return Err("miniprot index build failed".to_string()); }
        }
        timer.mark("query miniprot index ready");
        let hits_gff = format!("{}/genome_hits.gff", workdir);
        run_miniprot(&idx_path, &target_fa, &hits_gff, &format!("{}/genome_hits.log", workdir),
                     cfg.threads, false, 50, 0.4, 0.25)?;
        timer.mark("genome target segmentation done");
        let hits = parse_miniprot_output(&hits_gff).map_err(|e| e.to_string())?;
        // build windows
        let mut best_score_per_gene: HashMap<String, f64> = HashMap::new();
        for a in &hits {
            let g = screen_gene_name(a, &db);
            let s = *best_score_per_gene.get(&g).unwrap_or(&0.0);
            if a.score > s { best_score_per_gene.insert(g, a.score); }
        }
        let mut regions: Vec<(String, u64, u64)> = Vec::new();
        let chrom_len = |c: &str| -> u64 { fai.map.get(c).map(|&i| fai.entries[i].len).unwrap_or(0) };
        for a in &hits {
            let g = screen_gene_name(a, &db);
            let best = *best_score_per_gene.get(&g).unwrap_or(&a.score);
            let cov = aln_coverage(a);
            if cov < 0.15 || a.score < 40.0 || a.score < 0.12 * best { continue; }
            let clen = chrom_len(&a.chrom);
            let s = a.t_start0.saturating_sub(20000);
            let e = std::cmp::min(clen, a.t_end0 + 20000);
            regions.push((a.chrom.clone(), s, e));
        }
        regions.sort();
        let mut merged: Vec<(String, u64, u64)> = Vec::new();
        for (c, s, e) in regions {
            if let Some(last) = merged.last_mut() {
                if last.0 == c && s <= last.2 + 5000 { last.2 = std::cmp::max(last.2, e); continue; }
            }
            merged.push((c, s, e));
        }
        let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
        let mut map: HashMap<String, (String, u64)> = HashMap::new();
        let mut win_fa_path = format!("{}/windows.fa", workdir);
        let mut wf = File::create(&win_fa_path).map_err(|e| e.to_string())?;
        for (i, (c, s, e)) in merged.iter().enumerate() {
            let wid = format!("w{:04}", i + 1);
            let seq = fai.fetch(&cfg.input, c, *s, *e).map_err(|e| e.to_string())?;
            let seq_up: Vec<u8> = seq.into_iter().map(|b| b.to_ascii_uppercase()).collect();
            writeln!(wf, ">{}", wid).map_err(|e| e.to_string())?;
            for chunk in seq_up.chunks(60) { wf.write_all(chunk).map_err(|e| e.to_string())?; wf.write_all(b"\n").map_err(|e| e.to_string())?; }
            map.insert(wid.clone(), (c.clone(), *s));
            seqs.insert(wid.clone(), seq_up);
            windows_json.push(J::Obj(vec![
                ("id".to_string(), J::Str(wid.clone())), ("chrom".to_string(), J::Str(c.clone())),
                ("start0".to_string(), J::Int(*s as i64)), ("end0".to_string(), J::Int(*e as i64)),
                ("length".to_string(), J::Int((e - s) as i64)),
            ]));
        }
        drop(wf);
        if seqs.is_empty() { return Err("No target gene windows found on query genome".to_string()); }
        timer.mark(&format!("{} query windows prepared", seqs.len()));
        let qmap = QMap { seqs, map };
        // screen on windows
        let screen_fa = {
            let panel = format!("{}/screen_panel.fa", workdir);
            paralog_panel(&db, &genes, &panel, 30)?;
            panel
        };
        let iso_fa = format!("{}/isoform_proteins.fa", workdir);
        write_iso_protein_fasta(&db, &genes, &iso_fa)?;
        (qmap, screen_fa, iso_fa, format!("{}/screen.gff", workdir), format!("{}/isoforms_mp.gff", workdir), Some(cache_fai))
    };

    // ---------------- screen whole-proteome / panel ----------------
    let screen_target_path = &screen_target;
    let iso_target_path = &isoform_target;
    // For genome mode, screen target must be windows.fa; for window mode input fasta
    let screen_target_arg = if cfg.mode == "window" { cfg.input.clone() } else { format!("{}/windows.fa", workdir) };
    let iso_target_arg = screen_target_arg.clone();
    let _ = (screen_target_path, iso_target_path);
    run_miniprot(&screen_target_arg, &screen_target, &screen_gff_path, &format!("{}/screen.log", workdir),
                 cfg.threads, false, 5, 0.4, 0.2)?;
    let screen_alns = parse_miniprot_output(&screen_gff_path).map_err(|e| e.to_string())?;
    let loci = build_loci(&screen_alns, &db);
    timer.mark(&format!("screen miniprot done ({} hits, {} loci)", screen_alns.len(), loci.len()));

    // ---------------- determine target genes ----------------
    let mut auto_identified = false;
    let mut genes: Vec<String> = pre_genes.clone();
    if genes.is_empty() {
        genes = auto_detect_genes(&loci);
        auto_identified = true;
    }
    let mut resolved: Vec<String> = Vec::new();
    for g in &genes {
        if db.gene_to_tx.contains_key(g) { resolved.push(g.clone()); }
        else { let hits = db.find_gene_by_name(g); if hits.is_empty() { eprintln!("[qmfast] warn: gene {} not found in reference", g); } else { resolved.extend(hits); } }
    }
    genes = resolved;
    if genes.is_empty() { return Err("No target genes determined".to_string()); }
    eprintln!("[qmfast] target genes: {}", genes.join(", "));
    let screen_top: Vec<J> = loci.iter().take(12).map(|l| {
        let (oc, os) = qmap.orig(&l.chrom, l.start0);
        let (_, oe) = qmap.orig(&l.chrom, l.end0);
        J::Obj(vec![
            ("gene".to_string(), J::Str(l.best_gene.clone())),
            ("chrom".to_string(), J::Str(oc)),
            ("start0".to_string(), J::Int(os as i64)),
            ("end0".to_string(), J::Int(oe as i64)),
            ("quality".to_string(), J::Num(l.best_q)),
        ])
    }).collect();

    // ---------------- isoform-level miniprot ----------------
    let iso_fa_path = format!("{}/isoform_proteins.fa", workdir);
    write_iso_protein_fasta(&db, &genes, &iso_fa_path)?;
    run_miniprot(&iso_target_arg, &iso_fa_path, &iso_gff_path, &format!("{}/isoforms_mp.log", workdir),
                 cfg.threads, true, 10, 0.3, 0.2)?;
    let iso_alns = parse_miniprot_output(&iso_gff_path).map_err(|e| e.to_string())?;
    timer.mark(&format!("isoform miniprot done ({} alignments)", iso_alns.len()));

    // ---------------- project genes ----------------
    let outcomes = project_genes(&db, &genes, &loci, &iso_alns, &screen_alns, &qmap, &mut timer)?;
    write_codon_outputs(&outdir, &outcomes).map_err(|e| e.to_string())?;
    timer.mark("projection & outputs written");

    // ---------------- write JSON ----------------
    let mut genes_json: Vec<J> = Vec::new();
    for o in &outcomes { genes_json.push(o.gene_json.clone()); }
    let marks: Vec<J> = timer.marks.iter().map(|(k, v)| J::Obj(vec![
        ("step".to_string(), J::Str(k.clone())), ("t".to_string(), J::Num(*v))])).collect();
    let root = J::Obj(vec![
        ("version".to_string(), J::Str("3.5.3".to_string())),
        ("mode".to_string(), J::Str(cfg.mode.clone())),
        ("query_name".to_string(), J::Str(cfg.query_name.clone())),
        ("input_path".to_string(), J::Str(cfg.input.clone())),
        ("ref_species".to_string(), J::Str(cfg.species.clone())),
        ("ref_dir".to_string(), J::Str(cfg.refdir.clone())),
        ("auto_identified".to_string(), J::Bool(auto_identified)),
        ("genes".to_string(), J::Arr(genes_json)),
        ("screen_top".to_string(), J::Arr(screen_top)),
        ("windows".to_string(), J::Arr(windows_json)),
        ("timings".to_string(), J::Arr(marks)),
        ("engine".to_string(), J::Str("qmfast-rust-miniprot".to_string())),
    ]);
    crate::util::write_file(&cfg.json_path, &root.to_string()).map_err(|e| e.to_string())?;
    timer.mark(&format!("done, total {:.2}s", timer.total()));
    Ok(())
}

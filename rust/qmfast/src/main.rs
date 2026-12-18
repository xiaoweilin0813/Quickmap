mod aa_kmer;
mod align;
mod fasta;
mod json;
mod miniprot;
mod project;
mod refdb;
mod sketch;
mod util;

use crate::fasta::read_fasta;
use crate::project::{cmd_project, ProjectConfig};
use crate::sketch::{compute_sketch, containment_distance, load_sketch, save_sketch, merge_sketches, SKETCH_SIZE};
use crate::util::Timer;
use std::collections::HashMap;
use std::path::Path;
use std::process::Command;

fn arg_val(args: &[String], flag: &str) -> Option<String> {
    let mut i = 0;
    while i < args.len() {
        if args[i] == flag {
            if i + 1 < args.len() { return Some(args[i + 1].clone()); }
            return Some(String::new());
        }
        i += 1;
    }
    None
}

fn has_flag(args: &[String], flag: &str) -> bool { args.iter().any(|a| a == flag) }

fn installed_refs(root: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    if let Ok(rd) = std::fs::read_dir(root) {
        for e in rd.flatten() {
            let p = e.path();
            if p.is_dir() && p.join("genome.fa").exists() && p.join("proteins.faa").exists() && p.join("transcripts.bed").exists() {
                // custom user references are used only when explicitly requested via --ref
                if let Ok(m) = std::fs::read_to_string(p.join("meta.json")) {
                    if m.contains("\"custom\": true") { continue; }
                }
                let name = e.file_name().to_string_lossy().to_string();
                out.push((name, p.to_string_lossy().to_string()));
            }
        }
    }
    out.sort();
    out
}

fn cmd_sketch(args: &[String]) -> Result<(), String> {
    let input = arg_val(args, "--input").ok_or("--input required")?;
    let refs_root = arg_val(args, "--refs").ok_or("--refs required")?;
    let threads: usize = arg_val(args, "--threads").and_then(|x| x.parse().ok()).unwrap_or(0);
    let threads = if threads == 0 { std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4) } else { threads };
    let mut timer = Timer::new();
    let recs = read_fasta(&input).map_err(|e| e.to_string())?;
    let qsk = compute_sketch(&recs, SKETCH_SIZE, threads);
    timer.mark(&format!("query sketch {} hashes ({} seqs)", qsk.len(), recs.len()));
    let mut rows: Vec<(f64, f64, f64, usize, String, usize, String)> = Vec::new();
    for (sp, dir) in installed_refs(&refs_root) {
        let sk_path = format!("{}/sketch.bin", dir);
        let sk = if Path::new(&sk_path).exists() {
            load_sketch(&sk_path).unwrap_or_else(|_| Vec::new())
        } else { Vec::new() };
        let sk = if sk.is_empty() {
            let gfa = format!("{}/genome.fa", dir);
            let grecs = read_fasta(&gfa).map_err(|e| format!("read {}: {}", gfa, e))?;
            let s = compute_sketch(&grecs, SKETCH_SIZE, threads);
            let _ = save_sketch(&sk_path, &s);
            s
        } else { sk };
        let (d, jac, cont, shared) = containment_distance(&qsk, &sk);
        rows.push((d, jac, cont, shared, sp, sk.len(), format!("{}/genome.fa", dir)));
    }
    rows.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    println!("species\tmash_distance\tjaccard\tcontainment\tshared_hashes\tquery_hashes\tref_hashes\tgenome_fa");
    for (d, jac, cont, shared, sp, rn, gfa) in &rows {
        println!("{}\t{:.5}\t{:.5}\t{:.5}\t{}\t{}\t{}\t{}", sp, d, jac, cont, *shared, qsk.len(), rn, gfa);
    }
    if let Some((_, _, _, _, sp, _, _)) = rows.first() {
        println!("SELECTED\t{}", sp);
    } else {
        return Err(format!("No installed reference genomes found under {}", refs_root));
    }
    Ok(())
}

fn screen_species_score(gff_path: &str) -> (f64, f64, usize, String) {
    // quick screen score without full RefDb dependency: parse alignments and cluster by interval
    let alns = match miniprot::parse_miniprot_output(gff_path) { Ok(a) => a, Err(_) => return (0.0, 0.0, 0, String::new()) };
    let mut good: Vec<(String, u64, u64, f64, String)> = Vec::new();
    for a in &alns {
        let cov = if a.qlen > 0 { (a.qend.saturating_sub(a.qstart)) as f64 / a.qlen as f64 } else { 0.0 };
        if a.score < 80.0 || a.identity < 0.40 || cov < 0.30 { continue; }
        let gene = a.protein.split_once('|').map(|(g, _)| g.to_string()).unwrap_or_else(|| a.protein.rsplit_once('#').map(|(_, g)| g.to_string()).unwrap_or_else(|| a.protein.clone()));
        let q = a.score * a.identity.max(0.05);
        good.push((a.chrom.clone(), a.t_start0, a.t_end0, q, gene));
    }
    good.sort_by_key(|x| (x.0.clone(), x.1));
    let mut loci: Vec<(String, u64, u64, Vec<(f64, String)>)> = Vec::new();
    for (c, s, e, q, g) in good {
        if let Some(last) = loci.last_mut() {
            if last.0 == c && s <= last.2 + 500 {
                last.2 = std::cmp::max(last.2, e);
                last.3.push((q, g));
                continue;
            }
        }
        loci.push((c, s, e, vec![(q, g)]));
    }
    let mut best_per_locus: Vec<(f64, String)> = Vec::new();
    for (_, _, _, v) in loci {
        let mut by_gene: HashMap<String, f64> = HashMap::new();
        for (q, g) in v { let e = by_gene.entry(g).or_insert(0.0); if q > *e { *e = q; } }
        let mut items: Vec<(f64, String)> = by_gene.into_iter().map(|(g, q)| (q, g)).collect();
        items.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
        if let Some((q, g)) = items.first().cloned() { best_per_locus.push((q, g)); }
    }
    best_per_locus.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    let max_q = best_per_locus.first().map(|x| x.0).unwrap_or(0.0);
    let mut score = 0.0; let mut n = 0;
    for (q, _) in &best_per_locus { if *q >= 0.15 * max_q && n < 20 { score += *q; n += 1; } }
    let best_gene = best_per_locus.first().map(|x| x.1.clone()).unwrap_or_default();
    (score, max_q, n, best_gene)
}

fn cmd_screen(args: &[String]) -> Result<(), String> {
    let input = arg_val(args, "--input").ok_or("--input required")?;
    let refs_root = arg_val(args, "--refs").ok_or("--refs required")?;
    let full = has_flag(args, "--full");
    let mut max_threads: usize = arg_val(args, "--threads").and_then(|x| x.parse().ok()).unwrap_or(0);
    if max_threads == 0 { max_threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4); }
    let mut timer = Timer::new();
    if !full {
        // Fast prefilter: protein 6-mer containment of the query's six-frame translation.
        let mut rows = aa_kmer::rank_species_by_protein_kmer(&refs_root, &input)?;
        timer.mark("protein 6-mer prefilter");
        if rows.is_empty() { return Err(format!("No installed references under {}", refs_root)); }
        let best_gene = {
            let top_dir = rows[0].1.clone();
            let canon = format!("{}/canonical_proteins.faa", top_dir);
            aa_kmer::top_genes_for_window(&top_dir, &canon, &input, 5).unwrap_or_default()
        };
        let top_gene = best_gene.first().map(|x| x.0.clone()).unwrap_or_default();
        println!("species\tkmer_score\tcontainment\tshared_kmers\tquery_kmers\tref_kmers\tbest_gene");
        for (i, (sp, _dir, cosine, shared, qn, rn)) in rows.iter().enumerate() {
            let cont = if *qn > 0 { *shared as f64 / *qn as f64 } else { 0.0 };
            let bg = if i == 0 { top_gene.clone() } else { String::new() };
            println!("{}\t{:.5}\t{:.5}\t{}\t{}\t{}\t{}", sp, cosine, cont, shared, qn, rn, bg);
        }
        println!("SELECTED\t{}", rows[0].0);
        if !best_gene.is_empty() {
            let gs: Vec<String> = best_gene.iter().map(|(g, s, m)| format!("{}:{:.1}({} kmers)", g, s, m)).collect();
            eprintln!("[qmfast] top protein 6-mer genes for {}: {}", rows[0].0, gs.join(", "));
        }
        return Ok(());
    }
    let tmpdir = arg_val(args, "--tmpdir").unwrap_or_else(|| "/tmp".to_string());
    std::fs::create_dir_all(&tmpdir).map_err(|e| e.to_string())?;
    let refs = installed_refs(&refs_root);
    if refs.is_empty() { return Err(format!("No installed references under {}", refs_root)); }
    let n = refs.len();
    let per_threads = std::cmp::max(1, std::cmp::min(16, max_threads / n));
    let results: Vec<(String, Result<(f64, f64, usize, String), String>)> = std::thread::scope(|scope| {
        let handles: Vec<_> = refs.iter().map(|(sp, dir)| {
            let dir = dir.clone();
            let input = input.clone();
            let tmpdir = tmpdir.clone();
            let sp = sp.clone();
            scope.spawn(move || {
                let canon = match miniprot::ensure_canonical_proteins(&dir) {
                    Ok(p) => p,
                    Err(e) => return (sp, Err(format!("canonical proteins: {}", e))),
                };
                let out = format!("{}/qm_screen_{}.gff", tmpdir, sp.replace('/', "_"));
                let log = format!("{}/qm_screen_{}.log", tmpdir, sp.replace('/', "_"));
                let r = miniprot::run_miniprot(&input, &canon, &out, &log, per_threads, false, 5, 0.4, 0.2);
                let res = match r { Ok(()) => Ok(screen_species_score(&out)), Err(e) => Err(e) };
                (sp, res)
            })
        }).collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    timer.mark(&format!("screened {} species (per-species threads={})", n, per_threads));
    let mut rows: Vec<(f64, f64, String, usize, String)> = Vec::new();
    for (sp, res) in results {
        match res {
            Ok((score, maxq, nl, best)) => rows.push((score, maxq, sp, nl, best)),
            Err(e) => eprintln!("[qmfast] screen failed for {}: {}", sp, e),
        }
    }
    rows.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    println!("species\tscreen_score\tmax_locus_quality\tn_loci\tbest_gene");
    for (sc, mq, sp, nl, bg) in &rows {
        println!("{}\t{:.1}\t{:.1}\t{}\t{}", sp, sc, mq, nl, bg);
    }
    if let Some((_, _, sp, _, _)) = rows.first() { println!("SELECTED\t{}", sp); }
    Ok(())
}

fn cmd_project_cli(args: &[String]) -> Result<(), String> {
    let mode = arg_val(args, "--mode").ok_or("--mode required")?;
    let input = arg_val(args, "--input").ok_or("--input required")?;
    let refdir = arg_val(args, "--refdir").ok_or("--refdir required")?;
    let species = arg_val(args, "--species").ok_or("--species required")?;
    let outdir = arg_val(args, "--outdir").ok_or("--outdir required")?;
    let json_path = arg_val(args, "--json").ok_or("--json required")?;
    let query_name = arg_val(args, "--query-name").unwrap_or_else(|| "query".to_string());
    let threads: usize = arg_val(args, "--threads").and_then(|x| x.parse().ok()).unwrap_or(0);
    let threads = if threads == 0 { std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4) } else { threads };
    let cache_dir = arg_val(args, "--cache-dir").unwrap_or_else(|| "/tmp/qmfast_cache".to_string());
    let genes = arg_val(args, "--gene").map(|s| s.split(',').map(|x| x.trim().to_string()).filter(|x| !x.is_empty()).collect()).unwrap_or_else(Vec::new);
    let protein = arg_val(args, "--protein");
    let cfg = ProjectConfig { mode, input, refdir, species, outdir, json_path, query_name, genes, protein, threads, cache_dir };
    cmd_project(&cfg)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage: qmfast <sketch|screen|project> [options]");
        std::process::exit(2);
    }
    let res = match args[1].as_str() {
        "sketch" => cmd_sketch(&args[2..]),
        "screen" => cmd_screen(&args[2..]),
        "project" => cmd_project_cli(&args[2..]),
        "version" => { println!("qmfast 3.5.3"); Ok(()) }
        other => Err(format!("unknown subcommand: {}", other)),
    };
    if let Err(e) = res {
        eprintln!("[qmfast] ERROR: {}", e);
        std::process::exit(1);
    }
}

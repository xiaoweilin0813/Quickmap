use crate::fasta::{codon_aa, translate};

#[derive(Clone, Debug)]
pub struct AlignResult {
    pub ref_aligned: Vec<u8>,
    pub query_aligned: Vec<u8>,
    pub score: i32,
}

/// Global affine-gap alignment (Gotoh) of reference CDS (a) vs query CDS (b).
/// Returns None when the DP matrix would be too large (> 120M cells).
pub fn global_align(a: &[u8], b: &[u8]) -> Option<AlignResult> {
    let n = a.len();
    let m = b.len();
    if n == 0 || m == 0 {
        return Some(AlignResult {
            ref_aligned: if n == 0 { vec![b'-'; m] } else { a.to_vec() },
            query_aligned: if m == 0 { vec![b'-'; n] } else { b.to_vec() },
            score: 0,
        });
    }
    if (n as u64).saturating_mul(m as u64) > 120_000_000 {
        // Too large for full Gotoh DP; return simplified direct alignment marker
        return None;
    }
    let cols = m + 1;
    let rows = n + 1;
    let mut trace = vec![0u8; rows * cols];
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -3;
    // Gap open must be > 2x mismatch so divergent orthologs do not scatter a single
    // in-frame codon insertion into multiple spurious 1-2 bp frameshift gaps.
    const GAP_OPEN: i32 = -8;
    const GAP_EXT: i32 = -1;
    const NEG: i32 = -1_000_000_000;
    let mut prev_m = vec![NEG; cols];
    let mut prev_d = vec![NEG; cols]; // gap in query (ref char vs '-')
    let mut prev_i = vec![NEG; cols]; // gap in ref ('-' vs query char)
    let mut cur_m = vec![NEG; cols];
    let mut cur_d = vec![NEG; cols];
    let mut cur_i = vec![NEG; cols];
    prev_m[0] = 0;
    for j in 1..cols {
        prev_i[j] = if j == 1 { GAP_OPEN } else { prev_i[j - 1] + GAP_EXT };
        // I state direction: bit4-5: 0=from M open, 1=from I extend
        trace[j] |= if j == 1 { 0 } else { 1 << 4 };
    }
    for i in 1..rows {
        cur_m[0] = NEG;
        cur_i[0] = NEG;
        cur_d[0] = if i == 1 { GAP_OPEN } else { cur_d_prev(&prev_d, i) };
        // Actually d boundary lives in cur_d[0]? previous row d[0] not carried; handle separately below
        // We need d[i][0] across rows: use prev_d[0] updated
        let d0 = if i == 1 { GAP_OPEN } else { prev_d[0] + GAP_EXT };
        cur_d[0] = d0;
        prev_d[0] = d0;
        let ai = a[i - 1];
        for j in 1..cols {
            let bj = b[j - 1];
            let sc = if ai.eq_ignore_ascii_case(&bj) || (ai == b'N' || bj == b'N') { MATCH } else { MISMATCH };
            // M from M, D, I
            let (mut best, mut dir) = (prev_m[j - 1], 0u8);
            if prev_d[j - 1] > best { best = prev_d[j - 1]; dir = 1; }
            if prev_i[j - 1] > best { best = prev_i[j - 1]; dir = 2; }
            cur_m[j] = best + sc;
            // D: gap in query, consume a[i-1]: from M[i-1][j] open or D[i-1][j] extend
            let mut dbest = prev_m[j] + GAP_OPEN;
            let mut ddir = 0u8;
            let dext = prev_d[j] + GAP_EXT;
            if dext > dbest { dbest = dext; ddir = 1; }
            cur_d[j] = dbest;
            // I: gap in ref, consume b[j-1]: from M[i][j-1] open or I[i][j-1] extend
            let mut ibest = cur_m[j - 1] + GAP_OPEN;
            let mut idir = 0u8;
            let iext = cur_i[j - 1] + GAP_EXT;
            if iext > ibest { ibest = iext; idir = 1; }
            cur_i[j] = ibest;
            let idx = i * cols + j;
            trace[idx] = (dir & 3) | ((ddir & 1) << 2) | ((idir & 1) << 4);
        }
        std::mem::swap(&mut prev_m, &mut cur_m);
        std::mem::swap(&mut prev_d, &mut cur_d);
        std::mem::swap(&mut prev_i, &mut cur_i);
    }
    // traceback
    let mut state = 0u8; // 0=M,1=D,2=I
    let mut best = prev_m[m];
    if prev_d[m] > best { best = prev_d[m]; state = 1; }
    if prev_i[m] > best { state = 2; }
    let mut i = n; let mut j = m;
    let mut ra = Vec::with_capacity(n + m);
    let mut qa = Vec::with_capacity(n + m);
    while i > 0 || j > 0 {
        if j == 0 {
            for kk in (0..i).rev() { ra.push(a[kk]); qa.push(b'-'); }
            break;
        }
        if i == 0 {
            for kk in (0..j).rev() { ra.push(b'-'); qa.push(b[kk]); }
            break;
        }
        let idx = i * cols + j;
        let t = trace[idx];
        match state {
            0 => {
                let dir = t & 3;
                if i > 0 && j > 0 {
                    ra.push(a[i - 1]);
                    qa.push(b[j - 1]);
                }
                i = i.saturating_sub(1);
                j = j.saturating_sub(1);
                state = dir;
            }
            1 => {
                let ddir = (t >> 2) & 1;
                if i > 0 { ra.push(a[i - 1]); qa.push(b'-'); i -= 1; }
                state = if ddir == 1 { 1 } else { 0 };
            }
            _ => {
                let idir = (t >> 4) & 1;
                if j > 0 { ra.push(b'-'); qa.push(b[j - 1]); j -= 1; }
                state = if idir == 1 { 2 } else { 0 };
            }
        }
        if state > 0 && i == 0 && j == 0 { break; }
    }
    ra.reverse(); qa.reverse();
    Some(AlignResult { ref_aligned: ra, query_aligned: qa, score: best })
}

fn cur_d_prev(prev_d: &[i32], _i: usize) -> i32 { let _ = prev_d; 0 }

#[derive(Clone, Debug)]
pub struct NtMutation {
    pub category: String,
    pub kind: String,
    pub ref_pos: usize,     // in reference CDS (nt index)
    pub query_pos: Option<usize>, // in query CDS (nt index)
    pub codon_ref: String,
    pub codon_query: String,
    pub description: String,
    pub length: usize,
}

/// Walk the alignment, group reference codons, and detect premature stops / frameshifts / indels / start-stop changes.
pub fn detect_nt_mutations(a: &[u8], b: &[u8], aln: &AlignResult) -> Vec<NtMutation> {
    let mut muts: Vec<NtMutation> = Vec::new();
    let ra = &aln.ref_aligned;
    let qa = &aln.query_aligned;
    let ncol = ra.len();
    // Build per-column ref/query original indices
    let mut ref_idx = vec![usize::MAX; ncol];
    let mut qry_idx = vec![usize::MAX; ncol];
    let (mut ri, mut qi) = (0usize, 0usize);
    for k in 0..ncol {
        if ra[k] != b'-' { ref_idx[k] = ri; ri += 1; }
        if qa[k] != b'-' { qry_idx[k] = qi; qi += 1; }
    }
    // Gap runs -> frameshift / indel
    let mut k = 0usize;
    while k < ncol {
        if qa[k] == b'-' || ra[k] == b'-' {
            let q_gap = qa[k] == b'-';
            let start_k = k;
            while k < ncol {
                if q_gap { if qa[k] != b'-' { break; } } else { if ra[k] != b'-' { break; } }
                k += 1;
            }
            let len = k - start_k;
            let rpos = ref_idx[start_k];
            let qpos = if q_gap {
                let mut v = qry_idx[start_k.saturating_sub(1)];
                if v == usize::MAX {
                    for kk in start_k..ncol { if qry_idx[kk] != usize::MAX { v = qry_idx[kk]; break; } }
                }
                v
            } else { qry_idx[start_k] };
            if len % 3 == 0 {
                let mut m = NtMutation { category: "indel".to_string(),
                    kind: if q_gap { "deletion".to_string() } else { "insertion".to_string() },
                    ref_pos: if rpos == usize::MAX { 0 } else { rpos },
                    query_pos: if qpos == usize::MAX { None } else { Some(qpos) },
                    codon_ref: "-".to_string(), codon_query: "-".to_string(),
                    description: format!("In-frame {} of {} bp", if q_gap { "deletion" } else { "insertion" }, len),
                    length: len };
                muts.push(m);
            } else {
                muts.push(NtMutation { category: "frameshift".to_string(),
                    kind: if q_gap { "FS_DEL".to_string() } else { "FS_INS".to_string() },
                    ref_pos: if rpos == usize::MAX { 0 } else { rpos },
                    query_pos: if qpos == usize::MAX { None } else { Some(qpos) },
                    codon_ref: "-".to_string(), codon_query: "-".to_string(),
                    description: format!("Frameshift ({}) of {} bp", if q_gap { "deletion" } else { "insertion" }, len),
                    length: len });
            }
        } else {
            k += 1;
        }
    }
    // Premature stop / start / stop loss: group alignment columns by reference codon
    // Map each ref nt index -> alignment column
    let mut ref_col = vec![usize::MAX; a.len()];
    let mut qry_col = vec![usize::MAX; b.len()];
    for k in 0..ncol {
        if ref_idx[k] != usize::MAX { ref_col[ref_idx[k]] = k; }
        if qry_idx[k] != usize::MAX { qry_col[qry_idx[k]] = k; }
    }
    let ncod = a.len() / 3;
    let mut found_stop = false;
    for c in 0..ncod {
        let cols: Vec<usize> = (0..3).map(|x| ref_col.get(c * 3 + x).cloned().unwrap_or(usize::MAX)).collect();
        if cols.iter().any(|&x| x == usize::MAX) { continue; }
        // collect query bases aligned within this ref codon span
        let k0 = cols[0]; let k2 = cols[2];
        let mut qbases: Vec<u8> = Vec::new();
        let mut qpos_first: Option<usize> = None;
        for kk in k0..=k2 {
            if qa[kk] != b'-' {
                if qpos_first.is_none() && qry_idx[kk] != usize::MAX { qpos_first = Some(qry_idx[kk]); }
                qbases.push(qa[kk]);
            }
        }
        let ref_codon = String::from_utf8_lossy(&a[c * 3..c * 3 + 3]).to_uppercase();
        let is_terminal_stop = c == ncod - 1 && codon_aa(&a[c * 3..c * 3 + 3]) == b'*';
        if qbases.len() == 3 {
            let qcodon = String::from_utf8_lossy(&qbases).to_uppercase();
            let raa = codon_aa(&a[c * 3..c * 3 + 3]);
            let qaa = codon_aa(&qbases);
            if qaa == b'*' && raa != b'*' && !found_stop {
                found_stop = true;
                muts.push(NtMutation { category: "premature_stop".to_string(), kind: "STOP".to_string(),
                    ref_pos: c * 3, query_pos: qpos_first, codon_ref: ref_codon.clone(), codon_query: qcodon.clone(),
                    description: format!("Premature stop codon {} at codon {}", qcodon, c + 1), length: 3 });
            }
            if c == 0 && qaa != b'M' {
                muts.push(NtMutation { category: "start_loss".to_string(), kind: "START_LOSS".to_string(),
                    ref_pos: 0, query_pos: qpos_first, codon_ref: ref_codon.clone(), codon_query: qcodon.clone(),
                    description: format!("Start codon is {} (expected ATG)", qcodon), length: 3 });
            }
            if is_terminal_stop && qaa != b'*' {
                muts.push(NtMutation { category: "stop_loss".to_string(), kind: "STOP_LOSS".to_string(),
                    ref_pos: c * 3, query_pos: qpos_first, codon_ref: ref_codon.clone(), codon_query: qcodon.clone(),
                    description: format!("Terminal stop codon replaced by {}", qcodon), length: 3 });
            }
        }
    }
    muts
}

/// Format aligned nucleotides into codon-aligned strings (triplets separated by spaces).
pub fn format_codon_alignment(aln: &AlignResult) -> (String, String) {
    let ra = &aln.ref_aligned;
    let qa = &aln.query_aligned;
    let mut r_out = String::new();
    let mut q_out = String::new();
    let mut k = 0usize;
    let n = ra.len();
    while k < n {
        let e = std::cmp::min(k + 3, n);
        if !r_out.is_empty() { r_out.push(' '); q_out.push(' '); }
        r_out.push_str(&String::from_utf8_lossy(&ra[k..e]));
        q_out.push_str(&String::from_utf8_lossy(&qa[k..e]));
        k = e;
    }
    (r_out, q_out)
}

pub fn six_translate_protein_check(cds: &[u8]) -> Vec<u8> {
    let aa = translate(cds);
    aa
}

# -*- coding: utf-8 -*-
"""Model species reference catalog: NCBI download, local install, annotation indexing."""
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
from urllib.parse import unquote

from . import fasta_utils as fu
from .config import V31_DIR, Tools

CATALOG_TSV = os.path.join(V31_DIR, 'catalog', 'model_species.tsv')
SAFE_RE = re.compile(r'[^A-Za-z0-9_.-]+')


def log(msg):
    sys.stderr.write('[%s] %s\n' % (time.strftime('%H:%M:%S'), msg))
    sys.stderr.flush()


def _safe(s):
    s = SAFE_RE.sub('_', (s or '').strip())
    return s.strip('_') or 'NA'


def load_catalog(path=None):
    path = path or CATALOG_TSV
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            f += [''] * (len(header) - len(f))
            rows.append(dict(zip(header, f)))
    return rows


def resolve_species(token, catalog=None):
    catalog = catalog or load_catalog()
    if not token:
        return None
    t = token.strip().lower()
    for row in catalog:
        cands = [row.get('species', ''), row.get('common_name', ''), row.get('accession', ''), row.get('assembly_name', '')]
        for c in cands:
            c = c.lower()
            if t == c or t == c.replace(' ', '_') or t == c.replace(' ', '') or t == row.get('species', '').lower() + '_' + row.get('common_name', '').lower():
                return row
    for row in catalog:
        if row['species'].lower().startswith(t) or t.startswith(row['species'].lower()):
            return row
    return None


def _parse_attrs(s):
    d = {}
    for part in s.strip().split(';'):
        if not part:
            continue
        if '=' in part:
            k, v = part.split('=', 1)
            d[k.strip()] = v.strip()
    return d


class RefLibrary(object):
    def __init__(self, root=None, tools=None):
        self.tools = tools or Tools()
        self.root = root or self.tools.ref_dir
        os.makedirs(self.root, exist_ok=True)

    def sdir(self, species_key):
        return os.path.join(self.root, species_key)

    def resolve(self, species_token):
        row = resolve_species(species_token)
        if row is None:
            # allow custom installed reference by directory / meta name
            import json as _json
            for name in sorted(os.listdir(self.root)) if os.path.isdir(self.root) else []:
                d = os.path.join(self.root, name)
                mp = os.path.join(d, 'meta.json')
                if os.path.isfile(mp):
                    try:
                        m = _json.load(open(mp))
                    except Exception:
                        continue
                    names = [name, m.get('species', ''), m.get('common_name', '')]
                    if any(x and x.lower() == species_token.strip().lower() for x in names):
                        return {'species': m.get('species', name), 'common_name': m.get('common_name', ''),
                                'accession': m.get('accession', 'custom'), 'assembly_name': m.get('assembly_name', 'custom'),
                                'genome_url': '', 'gff_url': '', 'clade': m.get('clade', 'custom')}
            raise RuntimeError('Unknown reference species: %s. Run "quickmap3 ref list" or "quickmap3 ref add" first.' % species_token)
        return row

    def installed(self, species_key):
        d = self.sdir(species_key)
        meta = os.path.join(d, 'meta.json')
        if not os.path.isfile(meta):
            return False
        try:
            with open(meta) as stream:
                m = json.load(stream)
            return (bool(m.get('complete'))
                    and os.path.isfile(os.path.join(d, 'genome.fa'))
                    and os.path.isfile(os.path.join(d, 'transcripts.bed'))
                    and os.path.isfile(os.path.join(d, 'isoforms.tsv'))
                    and os.path.isfile(os.path.join(d, 'genes.tsv.gz'))
                    and os.path.isfile(os.path.join(d, 'proteins.faa')))
        except Exception:
            return False

    def meta(self, species_key):
        p = os.path.join(self.sdir(species_key), 'meta.json')
        if not os.path.isfile(p):
            return {}
        try:
            with open(p) as stream:
                return json.load(stream)
        except Exception:
            return {}

    def status_rows(self):
        rows = []
        for row in load_catalog():
            sp = row['species']
            ok = self.installed(sp)
            m = self.meta(sp) if ok else {}
            rows.append({
                'species': sp, 'clade': row.get('clade', ''), 'accession': row.get('accession', ''), 'assembly': row.get('assembly_name', ''),
                'installed': 'yes' if ok else 'no',
                'n_genes': m.get('n_genes', ''), 'n_transcripts': m.get('n_transcripts', ''),
                'path': self.sdir(sp) if ok else '',
            })
        return rows

    def _link_or_copy(self, src, dst):
        if os.path.lexists(dst):
            os.remove(dst)
        try:
            os.symlink(os.path.abspath(src), dst)
        except OSError:
            shutil.copy2(src, dst)

    def _decompress(self, src, dst):
        tmp = dst + '.tmp'
        with gzip.open(src, 'rb') as fi, open(tmp, 'wb') as fo:
            shutil.copyfileobj(fi, fo, 1024 * 1024)
        os.replace(tmp, dst)

    def install_local(self, species_token, genome_path, gff_path, force=False):
        row = self.resolve(species_token)
        sp = row['species']
        d = self.sdir(sp)
        os.makedirs(d, exist_ok=True)
        gfa = os.path.join(d, 'genome.fa')
        ga = os.path.join(d, 'annotation.gff.gz' if gff_path.endswith('.gz') else 'annotation.gff')
        if force or not os.path.exists(gfa):
            if genome_path.endswith('.gz'):
                log('Decompressing genome FASTA ...')
                self._decompress(genome_path, gfa)
            else:
                self._link_or_copy(genome_path, gfa)
        if force or not os.path.exists(ga):
            self._link_or_copy(gff_path, ga)
        return self.prepare(sp, row, gfa, ga, force=force)

    def download(self, species_token, force=False):
        row = self.resolve(species_token)
        sp = row['species']
        d = self.sdir(sp)
        os.makedirs(d, exist_ok=True)
        gfa = os.path.join(d, 'genome.fa')
        ga = os.path.join(d, 'annotation.gff.gz')
        raw_dir = os.path.join(d, 'raw')
        if force or not os.path.exists(gfa):
            raw = os.path.join(d, 'genome.fna.gz')
            raw_alt = os.path.join(raw_dir, 'genome.fna.gz')
            if not os.path.isfile(raw_alt) or os.path.getsize(raw_alt) < 1000:
                if not os.path.isfile(raw) or os.path.getsize(raw) < 1000:
                    log('Downloading %s genome from NCBI: %s' % (sp, row.get('genome_url', '')))
                    self._curl(row.get('genome_url', ''), raw)
                raw_use = raw
            else:
                raw_use = raw_alt
            log('Decompressing genome FASTA ...')
            self._decompress(raw_use, gfa)
        if force or not os.path.exists(ga):
            alt_g = os.path.join(raw_dir, 'annotation.gff.gz')
            if os.path.isfile(alt_g) and os.path.getsize(alt_g) > 1000:
                if os.path.lexists(ga): os.remove(ga)
                os.symlink(os.path.abspath(alt_g), ga)
            else:
                tmpg = os.path.join(d, 'annotation.gff.gz.part')
                log('Downloading %s annotation from NCBI: %s' % (sp, row.get('gff_url', '')))
                self._curl_to(row.get('gff_url', ''), tmpg)
                os.replace(tmpg, ga)
        return self.prepare(sp, row, gfa, ga, force=force)

    def _curl(self, url, dst):
        tmp = dst + '.part'
        self._curl_to(url, tmp)
        os.replace(tmp, dst)

    def _curl_to(self, url, tmp):
        if not url:
            raise RuntimeError('No download URL in catalog for this species')
        cmd = ['curl', '-fL', '--retry', '8', '--retry-delay', '3', '-C', '-', '-o', tmp, url]
        for attempt in range(3):
            log('$ ' + ' '.join(cmd))
            rc = subprocess.call(cmd)
            if rc == 0:
                return
            log('  download retry %d/3 (curl exit %d) ...' % (attempt + 1, rc))
        raise RuntimeError('Download failed (curl exit %d): %s' % (rc, url))

    def ensure(self, species_token):
        row = self.resolve(species_token)
        sp = row['species']
        if not self.installed(sp):
            log('Reference species %s not installed yet (reference library is a mandatory component). Downloading from NCBI ...' % sp)
            self.download(sp)
        return sp

    def prepare(self, sp, row, gfa, ga, force=False):
        d = self.sdir(sp)
        t = self.tools
        log('Preparing reference library for %s ...' % sp)
        # invalidate derived caches so they are rebuilt consistently with the current genome/annotation
        for stale in ('sketch.bin', 'canonical_proteins.faa', 'genome.fa.qfai', 'genome.fa.fai', 'genome.2bit'):
            spth = os.path.join(d, stale)
            try:
                if os.path.lexists(spth):
                    os.remove(spth)
            except OSError:
                pass
        chrom_sizes = {}
        for r in fu.read_fasta(gfa):
            chrom_sizes[r['name']] = len(r['seq'])
        if not chrom_sizes:
            raise RuntimeError('Empty genome FASTA: %s' % gfa)
        with open(os.path.join(d, 'chrom.sizes'), 'w') as fh:
            for k, v in chrom_sizes.items():
                fh.write('%s\t%d\n' % (k, v))
        self._build_annotation(sp, row, gfa, ga, d, chrom_sizes)
        return d

    def _build_annotation(self, sp, row, gfa, ga, d, chrom_sizes):
        t0 = time.time()
        log('Indexing reference annotation (gene models + proteins): %s' % ga)
        genes = {}
        mrnas = {}
        exons = {}
        cds = {}
        opener = gzip.open if ga.endswith('.gz') else open
        with opener(ga, 'rt', errors='replace') as fh:
            for line in fh:
                if not line or line[0] == '#':
                    continue
                f = line.rstrip('\n').split('\t')
                if len(f) < 9:
                    continue
                ft = f[2]
                if ft == 'gene':
                    a = _parse_attrs(f[8])
                    gid = a.get('ID', '')
                    if not gid:
                        continue
                    gname = unquote(a.get('gene') or a.get('Name') or gid)
                    syn = unquote(a.get('gene_synonym') or a.get('Synonym') or '')
                    bio = a.get('gene_biotype') or a.get('biotype') or ''
                    if bio and bio != 'protein_coding':
                        continue
                    genes[gid] = {
                        'gene_id': gid, 'gene_name': gname,
                        'synonyms': [x.strip() for x in syn.split(',') if x.strip()],
                        'chrom': f[0], 'start': int(f[3]), 'end': int(f[4]), 'strand': f[6], 'biotype': bio,
                    }
                elif ft in ('mRNA', 'transcript'):
                    a = _parse_attrs(f[8])
                    rid = a.get('ID', '')
                    parent = (a.get('Parent') or '').split(',')[0]
                    if not rid:
                        continue
                    mrnas[rid] = {
                        'rna_id': rid, 'parent': parent, 'chrom': f[0], 'start': int(f[3]), 'end': int(f[4]),
                        'strand': f[6], 'name': a.get('Name') or a.get('transcript_id') or rid,
                        'biotype': a.get('transcript_biotype') or a.get('mRNA') or '',
                    }
                elif ft == 'exon':
                    a = _parse_attrs(f[8])
                    for p in (a.get('Parent') or '').split(','):
                        if p:
                            exons.setdefault(p, []).append((int(f[3]), int(f[4])))
                elif ft == 'CDS':
                    a = _parse_attrs(f[8])
                    for p in (a.get('Parent') or '').split(','):
                        if p:
                            cds.setdefault(p, []).append((int(f[3]), int(f[4])))
        log('  GFF parsed: %d genes, %d transcripts (%.1fs)' % (len(genes), len(mrnas), time.time() - t0))

        log('  Loading genome sequence for protein translation ...')
        genome = {}
        for rec in fu.read_fasta(gfa):
            genome[rec['name']] = rec['seq'].upper()

        # unique gene keys
        base_counts = {}
        for gid, g in genes.items():
            b = _safe(g['gene_name'])
            base_counts[b] = base_counts.get(b, 0) + 1
        key_seen = {}
        gene_key_by_id = {}
        for gid, g in genes.items():
            b = _safe(g['gene_name'])
            if base_counts.get(b, 0) > 1:
                key_seen[b] = key_seen.get(b, 0) + 1
                gene_key_by_id[gid] = '%s_%d' % (b, key_seen[b])
            else:
                gene_key_by_id[gid] = b

        tx_rows = []
        iso_rows = []
        prot_recs = []
        gene_tx_count = {}
        seen_tx_names = set()
        n_skipped = 0
        for rid, m in mrnas.items():
            gid = m['parent']
            if gid not in genes:
                n_skipped += 1
                continue
            g = genes[gid]
            if g['biotype'] == '' and m.get('biotype') and m['biotype'] not in ('mRNA', 'protein_coding'):
                n_skipped += 1
                continue
            ex = sorted(set(exons.get(rid, [])))
            cd = sorted(set(cds.get(rid, [])))
            if not ex or not cd:
                n_skipped += 1
                continue
            cds_len = sum(e - s + 1 for s, e in cd)
            if cds_len < 30 or cds_len % 3 != 0:
                n_skipped += 1
                continue
            chrom = g['chrom']
            if chrom not in genome:
                n_skipped += 1
                continue
            strand = g['strand']
            cds_seq = ''.join(genome[chrom][s - 1:e] for s, e in cd)
            if strand == '-':
                cds_seq = fu.revcomp(cds_seq)
            prot = fu.translate(cds_seq).split('*')[0]
            if len(prot) < 10 or '*' in prot:
                n_skipped += 1
                continue
            gkey = gene_key_by_id[gid]
            tx_acc = _safe(m['name'])
            tx_name = '%s#%s' % (tx_acc, gkey)
            if tx_name in seen_tx_names:
                k = 2
                while '%s.%d#%s' % (tx_acc, k, gkey) in seen_tx_names:
                    k += 1
                tx_name = '%s.%d#%s' % (tx_acc, k, gkey)
            seen_tx_names.add(tx_name)
            gstart = min(s for s, e in ex)
            gend = max(e for s, e in ex)
            cs = min(s for s, e in cd)
            ce = max(e for s, e in cd)
            sizes = [e - s + 1 for s, e in ex]
            starts = [s - gstart for s, e in ex]
            bed_line = '\t'.join([chrom, str(gstart - 1), str(gend), tx_name, '0', strand,
                                   str(cs - 1), str(ce), '0', str(len(ex)),
                                   ','.join(str(x) for x in sizes) + ',',
                                   ','.join(str(x) for x in starts) + ','])
            tx_rows.append((chrom, gstart, bed_line))
            iso_rows.append((gkey, tx_name))
            prot_recs.append((tx_name, prot))
            gene_tx_count[gid] = gene_tx_count.get(gid, 0) + 1

        tx_rows.sort(key=lambda x: (x[0], x[1]))
        with open(os.path.join(d, 'transcripts.bed'), 'w') as fb:
            for _c, _s, line in tx_rows:
                fb.write(line + '\n')
        with open(os.path.join(d, 'isoforms.tsv'), 'w') as fi:
            for gkey, tx_name in sorted(iso_rows):
                fi.write('%s\t%s\n' % (gkey, tx_name))
        with open(os.path.join(d, 'proteins.faa'), 'w') as fp:
            for tx_name, prot in prot_recs:
                fp.write('>%s\n' % tx_name)
                for i in range(0, len(prot), 60):
                    fp.write(prot[i:i + 60] + '\n')

        gene_rows = []
        for gid, g in genes.items():
            if gene_tx_count.get(gid, 0) <= 0:
                continue
            gkey = gene_key_by_id[gid]
            aliases = sorted(set([g['gene_name']] + g['synonyms']))
            gene_rows.append((g['chrom'], g['start'], [
                gkey, g['gene_name'], ','.join(aliases), gid, g['chrom'], str(g['start']), str(g['end']),
                g['strand'], g['biotype'] or 'protein_coding', str(gene_tx_count[gid])]))
        gene_rows.sort(key=lambda x: (x[0], x[1]))
        with gzip.open(os.path.join(d, 'genes.tsv.gz'), 'wt') as fg:
            fg.write('gene_key\tgene_name\taliases\tgene_id\tchrom\tstart\tend\tstrand\tbiotype\tn_tx\n')
            for _c, _s, cols in gene_rows:
                fg.write('\t'.join(cols) + '\n')

        meta = {
            'species': sp, 'common_name': row.get('common_name', ''), 'accession': row.get('accession', ''),
            'assembly_name': row.get('assembly_name', 'custom'), 'clade': row.get('clade', ''),
            'custom': bool(row.get('custom', False)), 'genome_fa': gfa, 'gff': ga,
            'n_genes': len(gene_rows), 'n_transcripts': len(tx_rows), 'n_skipped_transcripts': n_skipped,
            'created': time.strftime('%Y-%m-%d %H:%M:%S'), 'complete': True,
        }
        with open(os.path.join(d, 'meta.json'), 'w') as fm:
            json.dump(meta, fm, indent=2)
        log('  Reference library ready: %s (%d genes, %d protein-coding transcripts, %d skipped, %.1fs)' % (
            sp, len(gene_rows), len(tx_rows), n_skipped, time.time() - t0))

    # ---------- accessors ----------
    def paths(self, sp):
        d = self.sdir(sp)
        return {
            'dir': d, 'genome_fa': os.path.join(d, 'genome.fa'), 'genome_2bit': os.path.join(d, 'genome.2bit'),
            'chrom_sizes': os.path.join(d, 'chrom.sizes'), 'transcripts_bed': os.path.join(d, 'transcripts.bed'),
            'isoforms_tsv': os.path.join(d, 'isoforms.tsv'), 'proteins_faa': os.path.join(d, 'proteins.faa'),
            'genes_tsv': os.path.join(d, 'genes.tsv.gz'),
        }

    def genes(self, sp):
        path = os.path.join(self.sdir(sp), 'genes.tsv.gz')
        rows = []
        with gzip.open(path, 'rt', errors='replace') as fh:
            header = fh.readline().rstrip('\n').split('\t')
            for line in fh:
                if not line.strip():
                    continue
                f = line.rstrip('\n').split('\t')
                rows.append(dict(zip(header, f)))
        return rows

    def resolve_genes(self, sp, tokens):
        rows = self.genes(sp)
        by_key = {}
        exact = {}
        for r in rows:
            by_key[r['gene_key']] = r
            names = set([r['gene_name'], r['gene_id']] + [x for x in r.get('aliases', '').split(',') if x])
            names.add(r['gene_key'])
            for n in names:
                exact.setdefault(n.strip().lower(), []).append(r)
        matched = []
        seen = set()
        warnings = []
        for tok in tokens:
            t = tok.strip()
            if not t:
                continue
            hits = exact.get(t.lower(), [])
            if not hits:
                pat = re.compile('^' + re.escape(t) + '[a-z]$', re.I)
                hits = [r for r in rows if pat.match(r['gene_name'])]
                if hits:
                    warnings.append('Gene name %r not found exactly in %s; expanded to: %s' % (
                        t, sp, ', '.join(r['gene_name'] for r in hits)))
            if not hits:
                warnings.append('Gene name %r not found in reference species %s' % (t, sp))
                continue
            for r in hits:
                if r['gene_key'] not in seen:
                    seen.add(r['gene_key'])
                    matched.append(r)
        return matched, warnings

    def fetch_models(self, sp, gene_keys):
        p = self.paths(sp)
        keys = set(gene_keys)
        bed_lines = []
        with open(p['transcripts_bed']) as fh:
            for line in fh:
                if not line.strip():
                    continue
                name = line.split('\t')[3]
                gkey = name.split('#', 1)[1] if '#' in name else ''
                if gkey in keys:
                    bed_lines.append(line.rstrip('\n'))
        iso_lines = []
        tx_names = set()
        with open(p['isoforms_tsv']) as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) >= 2 and f[0] in keys:
                    iso_lines.append(line.rstrip('\n'))
                    tx_names.add(f[1])
        proteins = []
        if os.path.isfile(p['proteins_faa']):
            for rec in fu.read_fasta(p['proteins_faa']):
                if rec['name'] in tx_names:
                    proteins.append((rec['name'], rec['seq']))
        return {'bed_lines': bed_lines, 'isoform_lines': iso_lines, 'proteins': proteins, 'transcripts': tx_names}

    def add_protein_models(self, sp, protein_models):
        """Return BED/isoform lines for miniprot-derived reference models (window mode)."""
        bed_lines = []
        iso_lines = []
        for pm in protein_models:
            bed_lines.append(pm['bed_line'])
            iso_lines.append('%s\t%s' % (pm['gene_key'], pm['tx_name']))
        return bed_lines, iso_lines

    # ---------- custom reference validation & installation (v3.2 spec) ----------
    def validate_reference(self, genome_fa, gff_path):
        """Validate user-prepared reference genome FASTA + GFF3 against the Quickmap reference spec.

        Returns (ok, report_dict). Hard errors make ok=False.
        Spec:
          * genome FASTA: plain or .gz; unique sequence names (first whitespace token); DNA alphabet.
          * GFF3: gene / mRNA(or transcript) / exon / CDS records with ID/Parent links;
            transcript protein-coding, CDS length multiple of 3; gene name via gene=/Name= or ID.
        """
        errors = []
        warnings = []
        gfa = genome_fa
        if not os.path.isfile(gfa):
            return False, {'errors': ['genome FASTA not found: %s' % gfa]}
        if not os.path.isfile(gff_path):
            return False, {'errors': ['GFF3 not found: %s' % gff_path]}
        sizes = {}
        try:
            for r in fu.read_fasta(gfa):
                if not r['name']:
                    errors.append('empty FASTA record name')
                    continue
                if r['name'] in sizes:
                    errors.append('duplicate FASTA sequence name: %s' % r['name'])
                if not r['seq']:
                    warnings.append('empty sequence: %s' % r['name'])
                sizes[r['name']] = len(r['seq'])
        except Exception as exc:
            return False, {'errors': ['cannot parse genome FASTA: %s' % exc]}
        if not sizes:
            return False, {'errors': ['genome FASTA has no sequences']}
        n_genes = n_tx = n_exon = n_cds = 0
        bad_seqids = set()
        cds_lens = {}
        gene_ids = set()
        parent_ok = True
        tx_parent = {}
        opener = gzip.open if gff_path.endswith('.gz') else open
        try:
            with opener(gff_path, 'rt', errors='replace') as fh:
                for line in fh:
                    if not line or line[0] == '#':
                        continue
                    f = line.rstrip('\n').split('\t')
                    if len(f) < 9:
                        continue
                    ft = f[2]
                    if ft not in ('gene', 'mRNA', 'transcript', 'exon', 'CDS'):
                        continue
                    if f[0] not in sizes:
                        bad_seqids.add(f[0])
                        continue
                    try:
                        s = int(f[3]); e = int(f[4])
                    except ValueError:
                        errors.append('non-integer coordinates in GFF line: %s' % line[:80])
                        continue
                    if s < 1 or e < s or e > sizes[f[0]]:
                        errors.append('GFF coordinates out of range: %s:%s-%s (len %d)' % (f[0], s, e, sizes[f[0]]))
                    attrs = _parse_attrs(f[8])
                    if ft == 'gene':
                        n_genes += 1
                        if attrs.get('ID'):
                            gene_ids.add(attrs['ID'])
                    elif ft in ('mRNA', 'transcript'):
                        n_tx += 1
                        rid = attrs.get('ID', '')
                        par = (attrs.get('Parent') or '').split(',')[0]
                        tx_parent[rid] = par
                        if par and par not in gene_ids and not par.startswith('gene'):
                            parent_ok = False
                    elif ft == 'exon':
                        n_exon += 1
                        for p in (attrs.get('Parent') or '').split(','):
                            if p and p not in tx_parent:
                                # parent may appear later; tolerate
                                pass
                    elif ft == 'CDS':
                        n_cds += 1
                        for p in (attrs.get('Parent') or '').split(','):
                            if p:
                                cds_lens[p] = cds_lens.get(p, 0) + (e - s + 1)
        except Exception as exc:
            return False, {'errors': ['cannot parse GFF3: %s' % exc]}
        if bad_seqids:
            errors.append('GFF seqids not found in genome FASTA (%d): %s' % (len(bad_seqids), ', '.join(sorted(bad_seqids)[:5])))
        if n_genes == 0:
            errors.append('no gene records found in GFF3')
        if n_tx == 0:
            errors.append('no mRNA/transcript records found in GFF3')
        if n_cds == 0:
            errors.append('no CDS records found in GFF3 (Quickmap requires protein-coding models)')
        if n_exon == 0:
            warnings.append('no exon records; exon structure will be inferred from CDS blocks')
        nonmult3 = sum(1 for v in cds_lens.values() if v % 3 != 0)
        if nonmult3:
            warnings.append('%d transcript(s) have CDS length not divisible by 3 (will be skipped in indexing)' % nonmult3)
        report = {'n_sequences': len(sizes), 'total_bp': sum(sizes.values()), 'n_genes': n_genes,
                  'n_transcripts': n_tx, 'n_exons': n_exon, 'n_cds': n_cds,
                  'warnings': warnings, 'errors': errors, 'ok': not errors}
        return (not errors), report

    def add_custom(self, name, genome_fa, gff_path, common_name='', clade='custom', force=False):
        sp = _safe(name)
        if not sp:
            raise RuntimeError('invalid reference name')
        ok, rep = self.validate_reference(genome_fa, gff_path)
        if not ok:
            raise RuntimeError('Reference validation failed:\n  - ' + '\n  - '.join(rep.get('errors', [])))
        for w in rep.get('warnings', []):
            log('  warning: ' + w)
        row = {'species': sp, 'common_name': common_name or sp, 'accession': 'custom',
               'assembly_name': 'custom', 'clade': clade, 'custom': True,
               'genome_url': '', 'gff_url': ''}
        return self.install_local(sp, genome_fa, gff_path, force=force, row_override=row)

    def install_local(self, species_token, genome_path, gff_path, force=False, row_override=None):
        row = row_override or self.resolve(species_token)
        sp = row['species']
        d = self.sdir(sp)
        os.makedirs(d, exist_ok=True)
        gfa = os.path.join(d, 'genome.fa')
        ga = os.path.join(d, 'annotation.gff.gz' if gff_path.endswith('.gz') else 'annotation.gff')
        if force or not os.path.exists(gfa):
            if genome_path.endswith('.gz'):
                log('Decompressing genome FASTA ...')
                self._decompress(genome_path, gfa)
            else:
                self._link_or_copy(genome_path, gfa)
        if force or not os.path.exists(ga):
            self._link_or_copy(gff_path, ga)
        return self.prepare(sp, row, gfa, ga, force=force)

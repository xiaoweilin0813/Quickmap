# -*- coding: utf-8 -*-
"""FASTA / sequence utilities for Quickmap v3.1."""
import gzip
import os

CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
_COMP = str.maketrans('ACGTNacgtnRYKMSWBDHVrykmswbdhv', 'TGCANtgcanYRMKSWVHDByrmkswvhdb')


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def open_text(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', errors='replace')
    return open(path, 'r', errors='replace')


def read_fasta(path):
    """Return list of dicts: name, desc, seq."""
    recs = []
    name = desc = None
    seq = []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip('\n\r')
            if line.startswith('>'):
                if name is not None:
                    recs.append({'name': name, 'desc': desc, 'seq': ''.join(seq)})
                hdr = line[1:].strip()
                parts = hdr.split(None, 1)
                name = parts[0] if parts else ''
                desc = parts[1] if len(parts) > 1 else ''
                seq = []
            elif name is not None:
                seq.append(line.strip())
    if name is not None:
        recs.append({'name': name, 'desc': desc, 'seq': ''.join(seq)})
    return recs


def write_fasta(path, records, wrap=60):
    """records: list of (name, seq) or (name, desc, seq)."""
    with open(path, 'w') as fh:
        for rec in records:
            if len(rec) == 2:
                name, seq = rec
                desc = ''
            else:
                name, desc, seq = rec
            fh.write('>' + name + ((' ' + desc) if desc else '') + '\n')
            if wrap:
                for i in range(0, len(seq), wrap):
                    fh.write(seq[i:i + wrap] + '\n')
            else:
                fh.write(seq + '\n')


def translate(seq, stop_at_stop=False):
    seq = seq.upper().replace('U', 'T')
    aa = []
    for i in range(0, len(seq) - 2, 3):
        c = CODON_TABLE.get(seq[i:i + 3], 'X')
        aa.append(c)
        if stop_at_stop and c == '*':
            break
    return ''.join(aa)


def read_fasta_dict(path):
    return dict((r['name'], r['seq']) for r in read_fasta(path))


def read_chrom_sizes(path):
    sizes = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) >= 2:
                sizes[f[0]] = int(f[1])
    return sizes

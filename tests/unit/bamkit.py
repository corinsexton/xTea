"""Tiny, dependency-light builders for hand-made test inputs (reference FASTA, BAM, FASTQ).

Everything is deterministic and platform independent: sequences come from a fixed linear
congruential generator (not `random`, whose algorithms are not a stable contract), and BAMs are
written with pysam from explicit records, sorted, and indexed in the test's tmp_path. Nothing here
reads data outside the repository.
"""
import os

import pytest

pysam = pytest.importorskip("pysam")

FLAG_PAIRED, FLAG_PROPER, FLAG_UNMAP, FLAG_MUNMAP = 0x1, 0x2, 0x4, 0x8
FLAG_REV, FLAG_MREV, FLAG_R1, FLAG_R2 = 0x10, 0x20, 0x40, 0x80
FLAG_SECONDARY, FLAG_QCFAIL, FLAG_DUP, FLAG_SUPP = 0x100, 0x200, 0x400, 0x800

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def lcg_seq(n, seed=1, alphabet="ACGT"):
    """A deterministic pseudo-random sequence of length n (no homopolymer bias, no repeats)."""
    x = seed & 0xFFFFFFFF
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) & 0x7FFFFFFF
        out.append(alphabet[(x >> 16) % len(alphabet)])
    return "".join(out)


def write_fasta(path, contigs, width=60, index=True):
    """contigs: ordered {name: sequence}. Writes FASTA (and .fai when index=True)."""
    with open(path, "w") as fo:
        for name, seq in contigs.items():
            fo.write(">%s\n" % name)
            for i in range(0, len(seq), width):
                fo.write(seq[i:i + width] + "\n")
    if index:
        pysam.faidx(str(path))
    return str(path)


def write_fastq(path, reads):
    """reads: iterable of (name, seq[, qual]); qual defaults to all 'I'."""
    with open(path, "w") as fo:
        for r in reads:
            name, seq = r[0], r[1]
            qual = r[2] if len(r) > 2 else "I" * len(seq)
            fo.write("@%s\n%s\n+\n%s\n" % (name, seq, qual))
    return str(path)


def rec(name, chrom, pos, cigar, flag=FLAG_PAIRED, mapq=60, seq=None, qual=None,
        mate_chrom=None, mate_pos=-1, tlen=0, tags=None):
    """One alignment as a plain dict; `seq` defaults to an LCG sequence of the query length."""
    return dict(name=name, chrom=chrom, pos=pos, cigar=cigar, flag=flag, mapq=mapq, seq=seq,
                qual=qual, mate_chrom=mate_chrom, mate_pos=mate_pos, tlen=tlen, tags=tags or [])


def write_bam(path, contigs, records, index=True, sort=True, extra_header=None):
    """contigs: ordered {name: length} (or {name: sequence}); records: list of rec() dicts.

    Records are sorted by (contig order, pos, name) unless sort=False. Unmapped records with
    chrom=None go last. Returns the path.
    """
    names = list(contigs)
    lens = [c if isinstance(c, int) else len(c) for c in contigs.values()]
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate" if sort else "unsorted"},
           "SQ": [{"SN": n, "LN": l} for n, l in zip(names, lens)]}
    if extra_header:
        hdr.update(extra_header)
    tid = {n: i for i, n in enumerate(names)}

    def key(r):
        return (tid.get(r["chrom"], len(names)) if r["chrom"] else len(names),
                r["pos"] if r["pos"] is not None else 0, r["name"])
    recs = sorted(records, key=key) if sort else list(records)
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for k, r in enumerate(recs):
            a = pysam.AlignedSegment(out.header)
            a.query_name = r["name"]
            a.flag = r["flag"]
            if r["chrom"] is not None:
                a.reference_id = tid[r["chrom"]]
                a.reference_start = r["pos"]
                a.mapping_quality = r["mapq"]
                a.cigarstring = r["cigar"]
                qlen = sum(l for op, l in a.cigartuples if op in (0, 1, 4, 7, 8))
            else:
                a.reference_id = -1
                a.reference_start = -1
                qlen = len(r["seq"])
            seq = r["seq"] if r["seq"] is not None else lcg_seq(qlen, seed=1000 + k)
            assert len(seq) == qlen, (r["name"], len(seq), qlen)
            a.query_sequence = seq
            q = r["qual"]
            if q is None:
                q = "I" * qlen
            a.query_qualities = pysam.qualitystring_to_array(q)
            if r["mate_chrom"] is not None:
                a.next_reference_id = tid[r["mate_chrom"]]
                a.next_reference_start = r["mate_pos"]
            else:
                a.next_reference_id = -1
                a.next_reference_start = -1
            a.template_length = r["tlen"]
            for t in r["tags"]:
                a.set_tag(*t)
            out.write(a)
    if index and sort:
        pysam.index(str(path))
    return str(path)


def pair(name, chrom, pos1, pos2, cigar1="100M", cigar2="100M", mapq=60, mate_chrom=None,
         seq1=None, seq2=None, extra_flag1=0, extra_flag2=0):
    """A forward(read1)/reverse(read2) pair. mate_chrom != chrom makes it inter-chromosomal."""
    c2 = mate_chrom or chrom
    tlen = (pos2 + 100 - pos1) if c2 == chrom else 0
    r1 = rec(name, chrom, pos1, cigar1, FLAG_PAIRED | FLAG_MREV | FLAG_R1 | extra_flag1, mapq,
             seq=seq1, mate_chrom=c2, mate_pos=pos2, tlen=tlen)
    r2 = rec(name, c2, pos2, cigar2, FLAG_PAIRED | FLAG_REV | FLAG_R2 | extra_flag2, mapq,
             seq=seq2, mate_chrom=chrom, mate_pos=pos1, tlen=-tlen)
    return [r1, r2]

"""The codon at one site in the reads of a mapping, by where they come from.

The reads are mapped to the reference of the site with its codon masked
(NNN), so that the aligner favours neither the template codon nor the
primer's. Every primary alignment that covers the codon is classified:

  primed    the amplicon begins at most `window` bases from the first
            base of the site: a read primed there. The beginning of the
            amplicon is the leftmost aligned base, whatever the strand:
            a plus-strand read starts at the site, and a minus-strand
            read of the same amplicon ends there;
  spanning  otherwise, the read has at least `flank` aligned reference
            bases on each side of the codon: a read that came through
            the site from further upstream and carries the template.

With a primer sequence (`primer`: the primer as it anneals at the site,
IUPAC codes allowed) a read that begins at the site is told apart by the
bases it carries where the primer and the reference differ outside the
codon: the primer's bases there show a primed read (class `primed`), the
reference's a fragment of the template that happens to begin at the site
(`fragment_start`). Reads that cannot be told apart are counted apart
and not assigned: `primed_unreached` (the read does not reach any base
where primer and reference differ, e.g. its alignment starts after it)
and `primed_mixed` (bases of both, or of neither). Without a primer
sequence every read that begins at the site is `primed`.

Each class is counted by the bases aligned to the three codon positions
(from the CIGAR) and by strand: "indel" for a read with a deletion inside
the codon, "incomplete" for one not aligned over all three. The two
strands should give the same shares; the strand column shows whether
they do.

Reads begin everywhere on a fragmented library, so a beginning at the
site means priming only if beginnings elsewhere are rarer. The leftmost
aligned bases of all primary alignments are therefore counted in windows
of 2 * window + 1 bases tiled over the reference; the rows of class
"background" give the mapped reads, the beginnings in the window centred
on the site and the median over the tiled windows.

Positions are 0-based.
"""

import collections
import re
import subprocess

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
COLUMNS = ["sample", "read_set", "class", "codon", "strand", "reads"]
BACKGROUND_STRAND = "both"


def bases_at(pos, cigar, seq, targets):
    """The read bases aligned to each reference position of `targets`
    (the alignment starts at `pos`): a base, or "indel" for a position in
    a deletion; a position the alignment does not reach is left out."""
    out = {}
    want = set(targets)
    r, q = pos, 0
    for n, op in _CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            for k in range(n):
                if r + k in want:
                    out[r + k] = seq[q + k]
            r += n
            q += n
        elif op in "DN":
            for k in range(n):
                if r + k in want:
                    out[r + k] = "indel"
            r += n
        elif op in "IS":
            q += n
    return out


def ref_span(pos, cigar):
    """(start, end) on the reference, end excluded."""
    end = pos
    for n, op in _CIGAR.findall(cigar):
        if op in "M=XDN":
            end += int(n)
    return pos, end


IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
         "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT",
         "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def discriminating_positions(primer, reference, site, codon):
    """The positions (0-based) where the primer, laid on the reference
    from `site`, has no base like the reference's, outside the codon:
    [(position, bases of the primer)]."""
    out = []
    for k, code in enumerate(primer.upper()):
        q = site + k
        if codon <= q < codon + 3 or q >= len(reference):
            continue
        bases = IUPAC[code]
        if reference[q].upper() not in bases:
            out.append((q, bases))
    return out


def base_at(pos, cigar, seq, q):
    """The read base facing reference position q, or None where the read
    has none; soft-clipped bases count (they lie beyond the alignment,
    in line with it), a position in a deletion gives "indel"."""
    ops = [(int(n), op) for n, op in _CIGAR.findall(cigar)]
    left = ops[0][0] if ops and ops[0][1] == "S" else 0
    right = ops[-1][0] if len(ops) > 1 and ops[-1][1] == "S" else 0
    start, end = ref_span(pos, cigar)
    if q < start:
        i = left - (start - q)
        return seq[i] if i >= 0 else None
    if q >= end:
        i = len(seq) - right + (q - end)
        return seq[i] if i < len(seq) else None
    found = bases_at(pos, cigar, seq, [q])
    return found.get(q)


def primer_evidence(pos, cigar, seq, reference, positions):
    """primed, fragment_start, primed_unreached or primed_mixed, from the
    bases of the read at the discriminating `positions`."""
    prime = template = 0
    for q, bases in positions:
        b = base_at(pos, cigar, seq, q)
        if b is None or b == "indel":
            continue
        b = b.upper()
        if b in bases:
            prime += 1
        elif b == reference[q].upper():
            template += 1
        else:
            return "primed_mixed"
    if prime and not template:
        return "primed"
    if template and not prime:
        return "fragment_start"
    return "primed_mixed" if prime else "primed_unreached"


def classify(start, end, codon, site, window, flank):
    """The class of an alignment over the codon, or None."""
    if not (start <= codon and end >= codon + 3):
        return None
    if abs(start - site) <= window:
        return "primed"
    if codon - start >= flank and end - (codon + 3) >= flank:
        return "spanning"
    return None


def codon_read(pos, cigar, seq, codon):
    """The bases at the codon, "indel" or "incomplete"."""
    b = bases_at(pos, cigar, seq, [codon, codon + 1, codon + 2])
    if len(b) < 3:
        return "incomplete"
    if "indel" in b.values():
        return "indel"
    return "".join(b[codon + k] for k in range(3)).upper()


def median_window(starts, reflen, width):
    """The median (upper) count of alignment starts in windows of `width`
    bases tiled over the reference."""
    windows = collections.Counter()
    for p, n in starts.items():
        windows[p // width] += n
    if reflen:
        counted = sorted(windows.get(i, 0)
                         for i in range((reflen + width - 1) // width))
    else:
        counted = sorted(windows.values())
    return counted[len(counted) // 2] if counted else 0


def count(lines, codon, site, window, flank, reference=None, positions=None):
    """Count a SAM stream: (Counter of (class, codon, strand), Counter of
    the leftmost aligned bases, reference length, mapped reads). With the
    `reference` sequence and the discriminating `positions` of a primer,
    the reads that begin at the site are split by their evidence."""
    counts = collections.Counter()
    starts = collections.Counter()
    reflen = mapped = 0
    for line in lines:
        if line.startswith("@"):
            if line.startswith("@SQ"):
                for f in line.split("\t"):
                    if f.startswith("LN:"):
                        reflen = max(reflen, int(f[3:]))
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        flag = int(f[1])
        if flag & 0x904 or f[5] == "*":  # unmapped, secondary, supplementary
            continue
        pos, cigar, seq = int(f[3]) - 1, f[5], f[9]
        start, end = ref_span(pos, cigar)
        mapped += 1
        starts[start] += 1
        cls = classify(start, end, codon, site, window, flank)
        if cls == "primed" and positions is not None:
            cls = primer_evidence(pos, cigar, seq, reference, positions)
        if cls:
            strand = "-" if flag & 0x10 else "+"
            counts[(cls, codon_read(pos, cigar, seq, codon), strand)] += 1
    return counts, starts, reflen, mapped


def table(counts, starts, reflen, mapped, site, window, sample, read_set):
    """The rows of the result, as lists of strings (COLUMNS)."""
    rows = []
    ordered = sorted(counts.items(),
                     key=lambda x: (x[0][0], x[0][2], -x[1], x[0][1]))
    for (cls, codon, strand), n in ordered:
        rows.append([sample, read_set, cls, codon, strand, str(n)])
    at_site = sum(starts.get(q, 0)
                  for q in range(site - window, site + window + 1))
    median = median_window(starts, reflen, 2 * window + 1)
    for name, n in (("mapped_reads", mapped), ("site_window", at_site),
                    ("median_window", median)):
        rows.append([sample, read_set, "background", name,
                     BACKGROUND_STRAND, str(n)])
    return rows


def masked_reference(seq, codon):
    """The reference with the three bases of the codon replaced by NNN."""
    return seq[:codon] + "NNN" + seq[codon + 3:]


def map_reads(reads, reference_fasta, preset, threads, minimap2="minimap2"):
    """A process writing the SAM of the reads mapped to the reference
    (read its stdout)."""
    command = [minimap2, "-ax", preset, "-t", str(threads),
               "--secondary=no", reference_fasta, *reads]
    return subprocess.Popen(command, stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True)

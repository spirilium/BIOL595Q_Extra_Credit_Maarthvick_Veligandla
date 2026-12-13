"""Small helpers shared by the projects: FASTA reading/writing, scoring
matrix files in NCBI format, reverse complement and translation."""

CODON_TABLE = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for a in _bases:
    for b in _bases:
        for c in _bases:
            CODON_TABLE[a + b + c] = _aas[_i]
            _i += 1


def read_fasta(path):
    """Return a list of (id, sequence) tuples. The id is the first word of
    the header line. Sequences are upper cased with whitespace removed."""
    records = []
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:].split()[0] if len(line) > 1 else "unnamed"
                chunks = []
            else:
                chunks.append(line.replace(" ", ""))
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def write_fasta(records, path=None, width=60):
    """Write (id, sequence) records. Returns the text if path is None."""
    lines = []
    for name, seq in records:
        lines.append(">" + name)
        for i in range(0, len(seq), width):
            lines.append(seq[i:i + width])
    text = "\n".join(lines) + "\n"
    if path is None:
        return text
    with open(path, "w") as fh:
        fh.write(text)


def read_matrix(path):
    """Read a substitution matrix in NCBI format (comment lines start with #,
    first data line lists the column letters). Returns a dict of dicts."""
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    cols = rows[0]
    matrix = {}
    for r in rows[1:]:
        matrix[r[0]] = {c: int(v) for c, v in zip(cols, r[1:])}
    return matrix


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def translate(seq, stop="*"):
    prot = []
    for i in range(0, len(seq) - 2, 3):
        prot.append(CODON_TABLE.get(seq[i:i + 3], "X"))
    return "".join(prot).replace("*", stop)

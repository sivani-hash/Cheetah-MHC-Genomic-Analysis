"""Reproducible comparative sequence diversity analysis for FLA-DRB1 exon 2."""

import statistics
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def parse_clustal(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line or line.startswith("CLUSTAL") or line[0] == " ":
                continue
            parts = line.strip().split()
            if len(parts) == 2:
                seqs[parts[0]] = seqs.get(parts[0], "") + parts[1]
    return seqs


def translate_seq(seq: str, frame: int) -> str:
    return "".join(
        "-" if "-" in seq[i : i + 3] else CODON_TABLE.get(seq[i : i + 3], "X")
        for i in range(frame, len(seq) - 2, 3)
    )


def summarize(aln_path: Path, frame: int) -> dict:
    seqs = parse_clustal(aln_path)
    keys = list(seqs.keys())
    aln_len = len(seqs[keys[0]])
    ug_cols = [i for i in range(aln_len) if all(seqs[k][i] != "-" for k in keys)]
    poly_ug = sum(1 for i in ug_cols if len({seqs[k][i] for k in keys}) > 1)

    nuc_ids_ug, nuc_ids_gap, pi_vals = [], [], []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            a, b = seqs[keys[i]], seqs[keys[j]]
            valid = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
            nuc_ids_ug.append(sum(1 for x, y in valid if x == y) / len(valid) * 100.0)
            nuc_ids_gap.append(sum(1 for x, y in zip(a, b) if x == y) / aln_len * 100.0)
            pi_vals.append(sum(1 for idx in ug_cols if a[idx] != b[idx]) / len(ug_cols))

    aas = {k: translate_seq(seqs[k], frame) for k in keys}
    aa_ug = [i for i in range(len(next(iter(aas.values())))) if all(aas[k][i] != "-" for k in keys)]
    aa_dists = []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            aa_dists.append(sum(1 for idx in aa_ug if aas[keys[i]][idx] != aas[keys[j]][idx]) / len(aa_ug))

    return {
        "n": len(keys),
        "pairs": len(pi_vals),
        "aln_len": aln_len,
        "ug_len": len(ug_cols),
        "poly_ug": poly_ug,
        "id_min": min(nuc_ids_ug),
        "id_min_gap": min(nuc_ids_gap),
        "id_max": max(nuc_ids_ug),
        "id_mean": statistics.mean(nuc_ids_ug),
        "pi": statistics.mean(pi_vals),
        "aa_pdist": statistics.mean(aa_dists),
        "aa_id_min": (1.0 - max(aa_dists)) * 100.0,
        "aa_id_max": (1.0 - min(aa_dists)) * 100.0,
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    ch = summarize(root / "cheetah_alignment.aln", frame=1)
    ca = summarize(root / "cat_alignment.aln", frame=0)
    print("Cheetah (A. jubatus):", ch)
    print("Domestic Cat (F. catus):", ca)
    print(f"Domestic Cat pi is {(ca['pi'] / ch['pi'] - 1) * 100:.1f}% higher than Cheetah.")

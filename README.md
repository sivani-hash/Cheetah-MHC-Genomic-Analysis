# Comparative MHC Class II (*FLA-DRB1*) Analysis: Cheetah vs. Domestic Cat

## Project Overview
Comparative immunogenomics analysis evaluating sequence diversity at the **MHC class II (*FLA-DRB1*) exon 2** antigen-binding locus across **5 *Acinonyx jubatus* alleles** (`AY312960.1`–`AY312964.1`) and **4 outbred *Felis catus* control alleles** (`AJ428209.1`–`AJ428212.1`) retrieved from NCBI GenBank (**9 alleles total**).

## Key Findings
![MHC Class II Diversity Comparison](fig3_diversity_comparison.png)

| Metric | Cheetah (*A. jubatus*) | Domestic Cat (*F. catus*) |
| :--- | :---: | :---: |
| Alleles Analyzed (Pairwise Comparisons) | 5 (10 pairs) | 4 (6 pairs) |
| Aligned Length (Ungapped Sites) | 238 bp (235 bp) | 237 bp (237 bp) |
| Polymorphic Nucleotide Sites (Ungapped) | 41 / 235 (17.4%) | 45 / 237 (19.0%) |
| Pairwise Nucleotide Identity (Ungapped) | 85.11% – 99.16% (84.03% w/ gap) | 83.54% – 96.62% |
| Mean Pairwise Nucleotide Identity | **90.79%** | **88.05%** |
| Mean Nucleotide Diversity ($\pi$, p-distance) | **0.0928** | **0.1195** (**+28.9%** higher) |
| Mean Exon 2 Amino-Acid Divergence (78–79 aa) | **0.1769** (73.08%–98.72% id) | **0.1941** (70.89%–96.20% id) |

* **Bottleneck Signatures:** Cheetah alleles show lower mean nucleotide diversity ($\pi = 0.0928$ vs. $0.1195$), lower amino-acid divergence in the $\beta_1$ peptide-binding groove, a 1-codon (3-bp) deletion in allele `ha17` (`AY312963.1`), and **99.16%** nucleotide identity (1 amino-acid difference) between `ha15` and `ha14`.
* **Methodological Note:** All diversity metrics above are computed across every pairwise comparison in the Clustal Omega alignments via [`analyze_mhc_diversity.py`](analyze_mhc_diversity.py), replacing single internal guide-tree branch lengths.

## Repository Contents
* **Raw Sequences:** [`cheetah_mhc_multi.fasta`](cheetah_mhc_multi.fasta), [`cat_mhc_multi.fasta`](cat_mhc_multi.fasta)
* **Clustal Omega Alignments & Guide Trees:** [`cheetah_alignment.aln`](cheetah_alignment.aln), [`cat_alignment.aln`](cat_alignment.aln), [`cheetah_guide_tree.dnd`](cheetah_guide_tree.dnd), [`cat_guide_tree.dnd`](cat_guide_tree.dnd)
* **Reproducible Diversity Script:** [`analyze_mhc_diversity.py`](analyze_mhc_diversity.py)
* **Report (PDF & Editable DOCX for Google Docs):** [`Cheetah_MHC_Genomic_Analysis.pdf`](Cheetah_MHC_Genomic_Analysis.pdf), [`Immunogenomic_Traces_Cheetah_MHC_Analysis_FIXED.docx`](Immunogenomic_Traces_Cheetah_MHC_Analysis_FIXED.docx)

## Reproducing the Analysis
```bash
python analyze_mhc_diversity.py
```

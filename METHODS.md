# Variant3D methods and provenance

## Reference panel

The release uses [NCBI MANE Select v1.4](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/) on GRCh38, versioned [NCBI RefSeq proteins](https://www.ncbi.nlm.nih.gov/protein/), and the [UCSC hg38 primary chromosome FASTA files](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/). The extraction script sorts coding intervals in transcript order, reverse complements the minus strand and checks translation against each full-length RefSeq protein. All ten matched. The genomic locations and protein coordinates in the app are one-based. This release covers the following proteins.

| Gene | Transcript | RefSeq protein | PDB and author chain | PDB eligible / total | AlphaFold ≥70 | ClinVar records |
| --- | --- | --- | --- | --- | --- | --- |
| MEN1 | NM_001370259.2 | NP_001357188.2 | [3U84](https://www.rcsb.org/structure/3U84) A | 505 / 610 | 479 | 1,454 |
| AIP | NM_003977.4 | NP_003968.3 | [4AIF](https://www.rcsb.org/structure/4AIF) A | 142 / 330 | 309 | 639 |
| GH1 | NM_000515.5 | NP_000506.2 | [3HHR](https://www.rcsb.org/structure/3HHR) A | 184 / 217 | 163 | 105 |
| GHR | NM_000163.5 | NP_000154.1 | [3HHR](https://www.rcsb.org/structure/3HHR) B | 195 / 638 | 212 | 273 |
| RET | NM_020975.6 | NP_066124.1 | [2IVS](https://www.rcsb.org/structure/2IVS) A | 284 / 1,114 | 861 | 2,314 |
| CASR | NM_000388.4 | NP_000379.3 | [5K5S](https://www.rcsb.org/structure/5K5S) A | 529 / 1,078 | 769 | 1,822 |
| GCK | NM_000162.5 | NP_000153.1 | [1V4S](https://www.rcsb.org/structure/1V4S) A | 446 / 465 | 455 | 784 |
| LDLR | NM_000527.5 | NP_000518.1 | [1N7D](https://www.rcsb.org/structure/1N7D) A | 637 / 860 | 625 | 1,885 |
| IGF1R | NM_000875.5 | NP_000866.1 | [1K3A](https://www.rcsb.org/structure/1K3A) A | 287 / 1,367 | 1,028 | 592 |
| INS | NM_000207.3 | NP_000198.1 | [1TRZ](https://www.rcsb.org/structure/1TRZ) A and B | 51 / 110 | 14 | 93 |

### Structural coordinates

Each experimental model uses the indicated chain or chains. The mapping adds a fixed offset to the author residue number, with +26 for GH1, +18 for GHR, +21 for LDLR, +30 for IGF1R, +89 for INS A and +24 for INS B. Other offsets are zero. Only standard amino acids with an ATOM Cα and blank or A alternate location are considered. Insertion codes, positions outside the protein and residue mismatches are excluded. Missing segments remain gaps. Chain identities and author residue numbers are preserved. The app uses reference coordinates even for alternate amino acids. It does not analyze complexes between different genes.

Each [AlphaFold DB](https://alphafold.ebi.ac.uk/) entry uses F1 model v6 with complete RefSeq matching. The local pLDDT score is taken from the Cα B-factor field. At the default threshold, sites below 70 are excluded from both the test and its background. The [AlphaFold DB confidence guide](https://alphafold.ebi.ac.uk/faq) explains the distinction between local confidence and relative domain positioning. There is no PAE filter or multimer inference. Precursor and mature proteins may have different conformations, especially INS.

The browser draws smoothed ribbons or a backbone trace from Cα coordinates. The PowerPoint exporter uses a fitted two-dimensional projection with the current rotation, independent line segments, site markers and text boxes. Zoom and pan are reset for the slide. Pair distances always use unsmoothed three-dimensional coordinates.

### Variant data and filters

The examples derive from the [NCBI ClinVar GRCh38 VCF](https://www.ncbi.nlm.nih.gov/clinvar/docs/downloads/) with file date 2026-12-28. We retain SNVs that translate to an amino acid change on the selected transcript, excluding the start and stop codons and stop gains. The extraction script checks every retained REF allele. Variant IDs refer to ClinVar Variation IDs. No synthetic observations were added to the release examples.

The public grouping reads CLNSIG exactly. Pathogenic, Likely_pathogenic and Pathogenic/Likely_pathogenic form P / LP. Benign, Likely_benign and Benign/Likely_benign form B / LB. Uncertain_significance becomes VUS. Values starting with Conflicting form a separate group. Remaining values enter Other. This grouping does not filter by condition, evidence level or review stars. The same residue can belong to multiple groups. Public records may share underlying observations.

The import engine applies the same codon logic to user VCFs. It accepts chromosome names, chr-prefixed names and exact versioned chromosome accessions. A missing assembly declaration produces a warning and assumes GRCh38. Common alternative assembly declarations are rejected. Check the genome build yourself. There is no liftover, genotype quality threshold, phasing of adjacent substitutions, indel translation or splice prediction. Each ALT is evaluated separately. A genotype containing an ALT contributes once per carrier for that ALT. A sites-only file contributes once per ALT. No individual-level claim is possible from a sites-only file.

The FASTA parser handles the 20 standard amino acids. Unknown accessions, length mismatches, exact references, and sequences with more substitutions than the greater of three or 5% of length are skipped. The divergence cutoff is a quality heuristic. The parser does no alignment and cannot resolve compensating indels. Each accepted FASTA record is a separate sample. Tables can instead retain coded individual IDs across multiple substitutions.

### Spatial analysis

1. Select one protein, one structure and an optional group. Retain only sites with eligible coordinates. Multiple records at one residue collapse to one site for spatial testing.
2. Link sites i and j when their Cα Euclidean distance is at most the selected radius and |i − j| > 2. The default radius is 8 Å. A connected component of at least two sites is a displayed cluster. Two members of a component may be farther apart than the radius.
3. Compute one global statistic. The reference set and statistic depend on the selection.

| Selection | Randomization unit and background | Statistic |
| --- | --- | --- |
| All groups | Draw the same number of distinct positions without replacement from eligible residues in the structure | Number of close pairs |
| ClinVar classification or a group without sample IDs | Draw the same number of distinct positions without replacement from eligible positions observed in any group for this protein | Number of close pairs |
| Group with sample IDs | Randomly reassign the selected label to the same number of labeled carriers with eligible variants in this protein. Preserve each carrier's set of positions and collapse shared sites across selected carriers | Number of close pairs divided by all unordered pairs of distinct selected sites. Draws with fewer than two sites score zero. |

The carrier comparison is one group against all other labeled carriers. Individuals with no mapped variant do not enter this comparison. It cannot estimate disease prevalence, incidence or risk. The engine withholds a test when fewer than two distinct positions are selected, fewer than two carriers are present on either side, no comparison positions remain, no potential close pair exists, or the requested carrier workload exceeds 80 million carrier-draw combinations.

Sampling uses a seeded 32-bit generator and partial Fisher–Yates draws. The one-sided Monte Carlo P value is (1 + draws at least as large as observed) / (1 + draws). Defaults are 4,999 draws and seed 2026. The 2.5th and 97.5th empirical percentiles describe the simulated null distribution. They do not estimate uncertainty in a clinical effect. Panel TSV exports apply Holm correction across estimable genes in that run. Single-view results are unadjusted. Repeated exploration of radii, groups or models requires additional multiplicity planning.

### Verification and limitations

An independent SciPy KD-tree and sparse graph implementation verifies the counts of mapped positions, contacts and component sizes for all 20 default gene–structure combinations. The comparison uses the same frozen coordinates. A second extraction of the cached sources reproduced the atlas SHA-256. The two checks address computational consistency. External biological replication remains necessary.

For MEN1 P / LP, 90 of 467 observed eligible sites were selected on 3U84. There are 1,190 qualifying pairs among those 467 sites. Under uniform site sampling, the analytic mean is 1,190 × 90 × 89 / (467 × 466) = 43.8003. The app observed 113 close pairs with component sizes 50, 23, 4, 2 and 2. Its null mean was 43.7610 and the middle 95% of draws spanned 31 to 58. Zero of 4,999 draws reached 113. Independent NumPy sampling with seed 27182 and 19,999 draws gave mean 43.7095 and zero exceedances. The reported app P value of 0.0002 is its Monte Carlo floor. Components and specific variants have no individual significance test.

Clustering can reflect ascertainment, annotation practices, unequal mutation probabilities, selective coverage or missing structural regions. Label permutations assume exchangeable carriers. Family structure, different variant burdens and phenotype confounding may violate this assumption. Prespecify the model and test settings. Obtain independent evidence before making functional claims. The [background literature](https://pmc.ncbi.nlm.nih.gov/articles/PMC5985282/) discusses spatial variant analysis. Variant3D implements the test defined here.

### Attribution

Experimental coordinates are adapted from the linked [RCSB Protein Data Bank](https://www.rcsb.org/) entries. Cite the original structures when reporting results. AlphaFold Protein Structure Database model coordinates and per-residue confidence values come from EMBL-EBI and Google DeepMind under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). They have been reduced to Cα coordinates, secondary structure labels and confidence values for local visualization. The sequence, annotation and variant sources are credited above. The exact input links, versions and hashes are recorded in `data/sources.json`.


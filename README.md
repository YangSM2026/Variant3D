# Variant3D 1.0.0

Explore human missense variants on protein structures and test whether the affected sites lie closer together than expected. The interface is a self-contained offline HTML application. The release contains 9,961 missense SNV records from the NCBI ClinVar GRCh38 file dated 28 December 2026. The examples come from public records. No patient cohort is included.

## Open the app

1. Extract the ZIP and double-click `dist/index.html` in a recent desktop browser with JavaScript and Web Workers. The separate standalone HTML download is the same file. Save it to disk before opening. No installation, login, server or API key is needed.
2. Start with **MEN1** and the **ClinVar example**. Drag the model, zoom with the wheel, or click a site in the structure, residue map or variant table. Select **Isolate** to inspect one cluster. The test continues to use the full selection.
3. Compare the experimental coordinates with the precomputed AlphaFold structure. Review the coverage, excluded sites and confidence filter before interpreting differences.
4. Select **Import data** to open your own variants. Inspect **Variant table** for mapping status and rejected rows. Use **Export** for an editable PowerPoint projection, TSVs of variant mappings and close pairs, a JSON analysis report or a panel-wide TSV with Holm correction.

All calculations use local browser memory. No uploads, analytics or persistent data store are required. **Clear local cohort** discards the current imported dataset and returns to the public example. Close the tab when finished. Reference links open external sites if clicked. Use coded identifiers. Exported coordinates, variants, group labels and numeric sample indices may still be sensitive. Clearing the app leaves downloaded files on the device.

## Supported inputs

| Input | Required content | How it is interpreted |
| --- | --- | --- |
| CSV or TSV | A column named `variant` or `hgvsp` | Optional `gene`, `sample` and `group`. One substitution per line. A plain list without a header uses the active protein. |
| VCF | Tab-delimited GRCh38, with the standard #CHROM header | The app uses PASS and unfiltered SNVs, checks the reference base and translates changes on MANE Select. Sample columns require a GT field. Only carriers of the specified ALT contribute. |
| Protein FASTA | First header token is a supported gene, versioned RefSeq protein accession or UniProt accession | One full-length ungapped human protein per record, including precursor residues. Each changed sequence is treated as one carrier. Exact reference sequences are negative controls. |

Plain text, gzip and BGZF are supported in current browsers. Decompress first if the browser lacks streaming decompression. Up to 100,000 accepted observations are allowed. Use a panel subset for large whole-genome files. A streamed import may take time and runs in the current tab.

The following substitutions represent published ClinVar records [618210](https://www.ncbi.nlm.nih.gov/clinvar/variation/618210/) and [2450225](https://www.ncbi.nlm.nih.gov/clinvar/variation/2450225/). Paste these rows in **Protein variants** to check both three-letter and one-letter input.

```csv
gene,variant
MEN1,p.Gly42Val
MEN1,F144C
```

Protein positions are one-based and must match the panel RefSeq sequence. An exact transcript, protein accession, UniProt accession or gene prefix followed by a colon may precede a substitution. Confirm the isoform before using unprefixed numbers. The shorthand parser supports substitutions only.

For a phenotype analysis, give each person a stable coded `sample` and one `group`. For VCF, supply an optional CSV or TSV with columns `sample` and `group` that exactly match the VCF sample names. Leave the group blank for an unlabeled table record. The label `Unlabeled` is reserved. Choose the group of interest after import to compare it with the other labeled carriers. Selecting **All groups** switches to the covered-residue background.

## What the results mean

The application uses existing structures. It does not predict a new fold, model side-chain changes, classify pathogenicity, infer binding energy or guide clinical decisions. A cluster is a connected set of sites. Only the whole selection receives a permutation test. Inspect missing coordinates and the null model before interpreting the statistic. Read [METHODS.md](METHODS.md) for assumptions, input exclusions and expected values.

The initial view shows 145 MEN1 records with pathogenic or likely pathogenic ClinVar classifications, mapping to 90 distinct residues in PDB 3U84. At 8 Å, 113 pairs qualify and five connected components are visible. Across 4,999 draws the mean was 43.76, with one-sided permutation P = 0.0002. The ten-gene example gives Holm-adjusted P = 0.002 for MEN1. These are results of an exploratory analysis of an ascertained archive. Clinical validity and performance in an independent patient cohort remain untested.

## Files and reproduction

| Path | Contents |
| --- | --- |
| `dist/index.html` | Runnable offline app |
| `data/atlas.json` | Frozen sequences, CDS, experimental and predicted coordinates, public variants |
| `data/sources.json` | Source URLs, original file hashes, atlas hash and ClinVar file date |
| `examples/ClinVar.tsv` | Missense calls with groups, Variation IDs and raw CLNSIG |
| `examples/ClinVar.vcf` | Same sites as a minimal VCF with IDs, without genotype or phenotype columns |
| `examples/RefSeq_proteins.fa` | Ten unaltered NCBI protein records. Importing these alone should report zero substitutions. |
| `examples/exports/` | Editable MEN1, AIP and GH1 slides, panel analysis and MEN1 pair list and test |
| `src/` | Viewer, analysis engine, UI, PowerPoint writer and minimal slide template |
| `tools/` | Data extraction, fixed panel mapping, offline bundler and example generator |
| `tests/` | Import tests, independent SciPy implementation, stored results and slide checks |

From the extracted project folder, the offline build requires Python 3.11+ and the main tests use Node.js 22+ with no npm packages. Run the integrity check before regenerating anything. On macOS use `shasum -a 256 -c SHA256SUMS` for the first command.

```sh
sha256sum -c SHA256SUMS
python3 tools/build.py
node tests/check.js
node tools/exports.js
```

To recompute the independent benchmark and inspect native PowerPoint shapes, install the optional verification dependencies in a virtual environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r tests/requirements.txt
python3 tests/independent.py
node tests/check.js
python3 tests/inspect_exports.py
```

For an optional data refresh, work in a separate copy. The command below fetches public source files when missing and writes a new atlas, provenance manifest and example inputs. It needs network access and space for several compressed chromosomes. Cached files are reused. A clean raw directory retrieves the current upstream files.

```sh
python3 tools/reference.py --raw raw
python3 tools/build.py
```

ClinVar is a moving download. The stored atlas is the reproducible snapshot for this release. To reproduce extraction exactly, provide the raw files matching the SHA-256 entries in the original source manifest. Different releases may change expected counts. Review differences before revising any benchmark or example output.


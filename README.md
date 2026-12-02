# dORFannotator: functional annotation of variants affecting downstream open reading frames in 3′UTR

dORFannotator is a freely available tool for annotating SNVs, MNVs, and short indels that create or alter downstream open reading frames (dORFs) and downstream overlapping open reading frames (doORFs) in 3′ untranslated regions (3′UTR). 

Reference data and precomputed annotation-ready resources associated with the dORFannotator study are available from Zenodo: <https://doi.org/10.5281/zenodo.24149105>.

---

## Table of Contents
  - [Installation](#installation)
    - [Prerequisites](#prerequisites)
    - [Install from source](#install-from-source)
  - [Usage](#usage)
    - [Build a reference database](#build-a-reference-database)
    - [Annotate TSV variants](#annotate-tsv-variants)
    - [Annotate VCF variants](#annotate-vcf-variants)
    - [Common options](#common-options)
  - [Examples](#examples)
  - [Input and output formats](#input-and-output-formats)
    - [Variant input](#variant-input)
    - [Translated dORF evidence input](#translated-dorf-evidence-input)
    - [Annotation output](#annotation-output)
  - [Contributing](#contributing)
  - [License](#license)
  - [Contact](#contact)

---

## Installation

### Prerequisites

- Python 3.13 or newer
- `pip`

### Install from source

```bash
# Clone the repository
git clone https://github.com/liusihan/dORFannotator.git

# Navigate into the dORFannotator directory
cd dORFannotator

# Install locally via pip
pip install -e .

# Test installation
dORFannotator -h
```
---

## Usage
dORFannotator has two main subcommands:

```bash
dORFannotator build
dORFannotator annotate
```

### Build a reference database

```bash
dORFannotator build \
  --gtf input.gtf.gz \
  --fasta hg38.fa \
  --translated-dorf translated_dORFs.tsv \
  --out-db output.db
```

### Annotate TSV variants

```bash
dORFannotator annotate \
  --tsv input.tsv.gz \
  --db output.db \
  --out annotated.dORFannotator.tsv
```

### Annotate VCF variants

```bash
dORFannotator annotate \
  --vcf input.vcf.gz \
  --db output.db \
  --out annotated.dORFannotator.tsv
```

### Common options

| Option | Description |
|---|---|
| `--vcf` | Input VCF or VCF.GZ file. |
| `--tsv` | Input tab-delimited variant file. |
| `--db` | dORFannotator SQLite reference database. |
| `--out` | Output TSV file. |
| `--chr` | Restrict annotation to one or more chromosomes. |
| `--region` | Restrict annotation to a genomic interval, for example `chr1:1000000-2000000`. |
| `--threads` | Number of CPU threads. |
| `--batch-size` | Number of variants processed per batch. |
| `--mane` | Restrict build or annotation to MANE transcripts. |
| `--filter` | Optional annotate-only filter: retain annotations with translation evidence or a strong Kozak context. |

By default, all recognized consequences are reported without a translation-evidence or initiation-strength output requirement. All distinct valid novel-start and stop-gained candidates are reported. Each new start is paired with its first downstream in-frame stop. For a new stop, all qualifying upstream in-frame starts without an intervening in-frame stop are retained. Candidates are not ranked against each other; by default, neither codon identity nor Kozak strength is used to remove valid candidates. The former combined initiation-prediction ranking has been removed. Internal novel-candidate IDs include their alternate-transcript start and end indices so candidates within the same inserted or replaced allele remain distinct. The existing candidate-enumeration loops already visit each start/end combination once; no global merging is performed. Explicit `--mane`, `--chr`, and `--region` restrictions and the database ORF definitions still apply. `--include-predicted`, `--evidence-only`, and `--mane-only` are no longer accepted; use `--mane` for both `build` and `annotate`.

With `annotate --filter`, each annotation is retained if it has recorded ORF translation evidence or its main `kozak_strength` field is strong. For `dStart_changed` and `dKozak_changed`, either reference or alternate strength may be strong, including `strong>strong`. `dStart_lost` uses the destroyed reference start's strength; a strong rescue start alone does not qualify. Other consequences use the affected ORF's alternate start context. Missing strength does not qualify without evidence. This optional filter applies to all consequence classes, dORFs and doORFs, and uses only the classical -3/+4 Kozak definition, independently of the start-codon identity. It runs after candidate generation and does not select one candidate over another; all passing records remain. The output still has 31 columns, and no database rebuild is needed.

```bash
dORFannotator annotate --db db/gencode.v45.db --tsv variants.tsv --out annotated.tsv --filter
```


---

## Examples

This repository includes a ClinVar-derived input file and the expected dORFannotator output:

```text
tests/test.tsv
tests/test.output.tsv
```

The existing `tests/test.output.tsv` is a legacy output example; regenerate it with the updated annotator to obtain the 31-column output.

Download `gencode.v45.db.zip` from the Zenodo record (https://doi.org/10.5281/zenodo.24149105) and extract it:

```bash
mkdir -p db
unzip gencode.v45.db.zip -d db
```

Run the example annotation:

```bash
dORFannotator annotate \
  --tsv tests/test.tsv \
  --db db/gencode.v45.db \
  --chr 1 \
  --out tests/test.output.tsv
```
---

## Input and output formats

### Variant input

TSV input must contain the following columns:

```text
chrom  pos  ref  alt
```

Header names are case-insensitive. `#CHROM`, `POS`, `REF`, and `ALT` are also accepted. If no recognized header is present, the first four columns are interpreted as `chrom`, `pos`, `ref`, and `alt`. Comma-separated ALT alleles are expanded.

VCF and VCF.GZ files are supported with `--vcf`.

### Translated dORF evidence input

The translated dORF evidence file used by `build` must contain six tab-delimited columns:

```text
chrom  start  end  strand  transcript_id  orf_class
```

Coordinates are 1-based genomic positions. `orf_class` must be `dORF` or `doORF`. Extra columns after `orf_class` are ignored.

### Annotation output

The standalone annotator writes a TSV with 31 fixed columns. Missing or inapplicable values are empty cells; booleans are `true`/`false`. The `detail` column is replaced by structured fields:

```text
chrom  pos  ref  alt  gene  transcript  mane  strand  orf_class  csq  evidence  dorf_count  dorf_start  dorf_end  dist_cds  dstart_codon  TIS_type  kozak_seq  kozak_strength  dstop_codon  dORF_AA_LENGTH  alt_start  alt_start_codon  alt_start_pos  alt_start_TIS_type  alt_start_kozak_seq  alt_start_kozak_strength  alt_stop  alt_stop_codon  alt_stop_pos  orf_class_change
```

| Columns | Meaning |
|---|---|
| `chrom`, `pos`, `ref`, `alt` | Input variant; positions are 1-based genomic coordinates. |
| `gene`, `transcript`, `mane`, `strand` | Transcript identity and MANE status. |
| `orf_class`, `csq`, `evidence` | ORF class, consequence, and recorded translation evidence. |
| `dorf_count` | Existing transcript count of translated-evidence ORFs. |
| `dorf_start`, `dorf_end` | Lower and upper reference-genome bounds of the interpreted ORF, including its stop codon. If a complete alternate ORF is unavailable, the reference interval is retained for localization. These bounds cannot determine spliced or insertion-containing ORF lengths. |
| `dist_cds` | Transcript-oriented distance from the 3-prime UTR start to the interpreted ORF start, in nt. |
| `dstart_codon`, `TIS_type` | Start codon and `canonical` (ATG) or `non_canonical` (other accepted starts). |
| `kozak_seq`, `kozak_strength` | Transcript-oriented 8-nt start window and classical Kozak strength. Missing strength is an empty cell. |
| `dstop_codon` | Termination codon or consequence-specific codon change. |
| `dORF_AA_LENGTH` | Complete alternate ORF length in amino acids, excluding the terminal stop; empty when a complete alternate ORF cannot be determined. Applies to dORFs and doORFs. |
| `alt_start`, `alt_start_*` | Only for `dStart_lost`: whether a replacement start was found, its codon, position, type, window and strength. |
| `alt_stop`, `alt_stop_*` | Only for `dStop_lost`/`dFrameshift`: whether a replacement stop was found, its codon and position. |
| `orf_class_change` | Reference-to-alternate class, only when changed. |

Consequence-specific values:

| Consequence | Start and Kozak fields | Stop and length fields |
|---|---|---|
| `dStart_gained` | Alternate codon, type, window and strength only. | New ORF stop and complete alternate AA length. |
| `dStart_lost` | `dstart_codon=ref>alt`; type, window and strength describe the destroyed reference start. Replacement-start fields are separate. | Original reference stop; AA length describes the rescued ORF if a replacement start was found, otherwise empty. |
| `dStart_changed` | Codon, type, window and strength all use `ref>alt`, including `strong>strong`. | Alternate ORF stop and complete AA length are reported even when unchanged. |
| `dKozak_changed` | Single codon/type; window and strength use `ref>alt`. | Retained stop and complete alternate AA length. |
| `dStop_gained` | Alternate start background, single values. | Newly gained stop and complete alternate AA length. |
| `dStop_lost` | Retained start background, single values. | `dstop_codon=ref>alt` at the disrupted stop; replacement stop is in `alt_stop_*`. AA length is empty if no replacement stop was found. |
| `dStop_changed` | Retained start background, single values. | `dstop_codon=ref>alt`; complete alternate AA length. |
| `dFrameshift` | Retained start background, single values. | `dstop_codon` is the reference stop; `alt_stop_*` describes the first stop in the new frame. AA length is empty if no such stop was found. |
| `dInframe`, `dMissense`, `dSynonymous` | Retained start background, single values. | Alternate/retained stop and complete alternate AA length. |

Replacement start/stop positions are the 1-based genomic coordinate of the codon's first base in transcript direction, including on the minus strand. Existing reference-coordinate anchoring for bases within an inserted or replaced allele is retained. `alt_stop=false` means no replacement was found in the available alternate sequence, not proof that none exists beyond it. Unused replacement columns are empty. No `init_pred`, `Modification_type`, reference AA length, codon/amino-acid changes, or truncation/extension columns are output.

dORFannotator reports the following consequence terms:

| Consequence | Description |
|---|---|
| `dStart_lost` | Variant disrupts a dORF/doORF initiation codon. |
| `dStart_changed` | Variant changes one initiation codon to another accepted initiation codon. |
| `dStart_gained` | Variant creates a new accepted initiation codon and a candidate dORF/doORF. |
| `dStop_lost` | Variant disrupts a dORF/doORF termination codon. |
| `dStop_changed` | Variant changes one stop codon to another stop codon. |
| `dStop_gained` | Variant creates a premature stop codon in a dORF/doORF. |
| `dFrameshift` | Indel changes the reading frame of a dORF/doORF. |
| `dInframe` | Indel changes a dORF/doORF sequence without changing frame. |
| `dMissense` | SNV changes the encoded amino acid in a dORF/doORF. |
| `dSynonymous` | SNV does not change the encoded amino acid in a dORF/doORF. |
| `dKozak_changed` | Variant changes Kozak-context strength around a dORF/doORF initiation codon. |

Kozak strength uses the canonical −3 A/G and +4 G rule:

| Strength | Definition |
|---|---|
| `strong` | Both positions match. |
| `moderate` | One position matches. |
| `weak` | Neither position matches. |

New databases retain up to 4 additional upstream transcript bases, using spliced 5' UTR sequence when needed, and store 8-nt Kozak windows (positions -4 through +4, with no position 0). The `context_prefix_len` transcript column marks these context bases, which are excluded from ORF start searches. Variant candidate padding is 4 bp, with spliced upstream context positions also indexed. The classical `kozak_strength` is retained; no combined initiation-strength prediction is output or used as a reporting cutoff. If the annotated transcript provides insufficient upstream sequence, the window remains shorter; missing or ambiguous -3/+4 bases are stored as `NA` internally and exported as empty strength cells.

Predicted doORFs require a complete GTF `start_codon`: their start must follow its first base and lie in a different frame. The nullable `start_codon_tx` transcript column stores this anchor; it can be negative when the CDS tail is truncated. Missing start annotations disable doORF prediction but retain dORF prediction. Complete `stop_codon` annotations define the 3' UTR boundary: stop bases are excluded from `utr_sequence` and retained exactly once in the internal ORF sequence, including across splice junctions. Without a complete stop annotation, the supplied UTR boundaries are retained. CDS phase is retained as metadata; it is not used as a substitute start annotation. Translated-evidence ORFs retain their supplied class labels. Rebuild databases to apply these rules; ORF counts and `dist_cds` values may change. Older databases remain readable but do not acquire missing annotation anchors automatically.

---

## Contributing

Contributions are welcome. Please submit pull requests or open issues on the GitHub repository.

---

## License

This project is licensed under the GNU General Public License v3.0. See `LICENSE`.

---

## Contact

- **Author**: Sihan Liu
- **Institution**: Institute of Rare Diseases, West China Hospital, Sichuan University
- **Email**: liusihan@wchscu.cn
- **Issues**: Please report bugs and feature requests on GitHub

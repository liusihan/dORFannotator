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

The existing `tests/test.output.tsv` is a legacy output example.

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

The standalone annotator writes a TSV with 31 fixed columns.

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

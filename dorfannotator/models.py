from __future__ import annotations

from dataclasses import dataclass
from typing import Any

OUTPUT_FIELDS = [
    "chrom",
    "pos",
    "ref",
    "alt",
    "gene",
    "transcript",
    "mane",
    "strand",
    "orf_class",
    "csq",
    "evidence",
    "dorf_count",
    "dorf_start",
    "dorf_end",
    "dist_cds",
    "dstart_codon",
    "TIS_type",
    "kozak_seq",
    "kozak_strength",
    "dstop_codon",
    "dORF_AA_LENGTH",
    "alt_start",
    "alt_start_codon",
    "alt_start_pos",
    "alt_start_TIS_type",
    "alt_start_kozak_seq",
    "alt_start_kozak_strength",
    "alt_stop",
    "alt_stop_codon",
    "alt_stop_pos",
    "orf_class_change",
]


@dataclass(frozen=True)
class Transcript:
    transcript_id: str
    gene_id: str
    gene_name: str
    chrom: str
    strand: str
    utr_sequence: str
    utr_genomic_positions: tuple[int, ...]
    is_mane: bool = False
    orf_sequence: str = ""
    orf_genomic_positions: tuple[int, ...] = ()
    utr_start_tx: int = 0
    cds_tail_cds_start_offset: int = 0
    context_prefix_len: int = 0
    cds_start_phase: int = 0
    start_codon_tx: int | None = None


@dataclass
class DORF:
    dorf_id: str
    transcript_id: str
    gene_id: str
    gene_name: str
    chrom: str
    strand: str
    start_tx: int
    end_tx: int
    genomic_start: int
    genomic_end: int
    start_codon: str
    stop_codon: str
    length_nt: int
    kozak_sequence: str
    kozak_strength: str
    orf_class: str = "dORF"
    has_evidence: bool = False
    transcript_dorf_count_total: int = 0
    dorf_start_distance_from_cds_stop_nt: int = 0
    is_mane: bool = False


@dataclass(frozen=True)
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str


@dataclass
class Effect:
    chrom: str
    pos: int
    ref: str
    alt: str
    gene_id: str
    gene_name: str
    transcript_id: str
    is_mane: bool
    strand: str
    dorf_id: str
    orf_class: str
    consequence: str
    transcript_dorf_count_total: int = 0
    dorf_start_distance_from_cds_stop_nt: int = 0
    start_codon_ref: str = ""
    start_codon_alt: str = ""
    stop_codon_ref: str = ""
    stop_codon_alt: str = ""
    kozak_strength_ref: str = ""
    kozak_strength_alt: str = ""
    kozak_sequence_ref: str = ""
    kozak_sequence_alt: str = ""
    alt_dorf_length_nt: int | None = None
    alternative_start_found: bool = False
    alternative_start_position: int | None = None
    alternative_start_kozak_strength: str = ""
    alternative_start_kozak_sequence: str = ""
    alternative_start_codon: str = ""
    alternative_stop_found: bool = False
    alternative_stop_position: int | None = None
    alternative_stop_codon: str = ""
    has_evidence: bool = False
    dorf_start: int = 0
    dorf_end: int = 0
    dist_cds: int = 0
    orf_class_ref: str = ""

    def to_row(self) -> dict[str, Any]:
        ref_type = ("canonical" if self.start_codon_ref == "ATG" else "non_canonical") if self.start_codon_ref else ""
        alt_type = ("canonical" if self.start_codon_alt == "ATG" else "non_canonical") if self.start_codon_alt else ""
        ref_strength = "" if self.kozak_strength_ref == "NA" else self.kozak_strength_ref
        alt_strength = "" if self.kozak_strength_alt == "NA" else self.kozak_strength_alt
        start_lost = self.consequence == "dStart_lost"
        start_changed = self.consequence == "dStart_changed"
        context_changed = self.consequence in {"dStart_changed", "dKozak_changed"}
        stop_changed = self.consequence in {"dStop_lost", "dStop_changed"}
        start_found = start_lost and self.alternative_start_found
        stop_search = self.consequence in {"dStop_lost", "dFrameshift"}
        stop_found = stop_search and self.alternative_stop_found
        row: dict[str, Any] = {
            "chrom": self.chrom,
            "pos": self.pos,
            "ref": self.ref,
            "alt": self.alt,
            "gene": self.gene_name or self.gene_id,
            "transcript": self.transcript_id,
            "mane": self.is_mane,
            "strand": self.strand,
            "orf_class": self.orf_class,
            "csq": self.consequence,
            "evidence": self.has_evidence,
            "dorf_count": self.transcript_dorf_count_total,
            "dorf_start": self.dorf_start,
            "dorf_end": self.dorf_end,
            "dist_cds": self.dist_cds,
            "dstart_codon": f"{self.start_codon_ref}>{self.start_codon_alt}" if start_lost or start_changed else self.start_codon_alt or self.start_codon_ref,
            "TIS_type": f"{ref_type}>{alt_type}" if start_changed else ref_type if start_lost else alt_type or ref_type,
            "kozak_seq": f"{self.kozak_sequence_ref}>{self.kozak_sequence_alt}" if context_changed else self.kozak_sequence_ref if start_lost else self.kozak_sequence_alt,
            "kozak_strength": f"{ref_strength}>{alt_strength}" if context_changed else ref_strength if start_lost else alt_strength,
            "dstop_codon": f"{self.stop_codon_ref}>{self.stop_codon_alt}" if stop_changed else self.stop_codon_ref if start_lost or self.consequence == "dFrameshift" else self.alternative_stop_codon or self.stop_codon_alt,
            "dORF_AA_LENGTH": self.alt_dorf_length_nt // 3 - 1 if self.alt_dorf_length_nt is not None and self.alt_dorf_length_nt >= 6 and self.alt_dorf_length_nt % 3 == 0 else None,
            "alt_start": self.alternative_start_found if start_lost else None,
            "alt_start_codon": self.alternative_start_codon if start_found else "",
            "alt_start_pos": self.alternative_start_position if start_found else None,
            "alt_start_TIS_type": ("canonical" if self.alternative_start_codon == "ATG" else "non_canonical") if start_found else "",
            "alt_start_kozak_seq": self.alternative_start_kozak_sequence if start_found else "",
            "alt_start_kozak_strength": self.alternative_start_kozak_strength if start_found and self.alternative_start_kozak_strength != "NA" else "",
            "alt_stop": self.alternative_stop_found if stop_search else None,
            "alt_stop_codon": self.alternative_stop_codon if stop_found else "",
            "alt_stop_pos": self.alternative_stop_position if stop_found else None,
            "orf_class_change": f"{self.orf_class_ref}>{self.orf_class}" if self.orf_class_ref and self.orf_class_ref != self.orf_class else "",
        }
        for key, value in list(row.items()):
            if isinstance(value, bool):
                row[key] = "true" if value else "false"
            elif value is None:
                row[key] = ""
            else:
                row[key] = str(value)
        return row

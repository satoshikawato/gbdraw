#!/usr/bin/env python3
from __future__ import annotations

import argparse
import base64
import gzip
import io
import json
import re
import shlex
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections.abc import Mapping
from dataclasses import dataclass, replace
from pathlib import Path
from types import ModuleType
from typing import Any

from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from gbdraw.api.options import LinearDiagramOptions  # noqa: E402
from gbdraw.exceptions import GbdrawError  # noqa: E402
from gbdraw.features.ids import compute_feature_hash_from_parts  # noqa: E402
from gbdraw.linear import (  # noqa: E402
    ProteinSettingFlag,
    _cli_losat_search,
    _linear_collinearity_fields,
    _linear_parser,
    describe_protein_comparison_flags,
)
from gbdraw.render.export import convert_svg_with_cairosvg, get_cairosvg  # noqa: E402
from gbdraw.render.interactive_svg import InteractiveSvgContext, enrich_svg  # noqa: E402
from gbdraw.session import _resource_original_names  # noqa: E402
from gbdraw.session_request_codec import (  # noqa: E402
    _PROTEIN_SETTINGS_WIRE,
    _encode_protein_settings,
    stored_protein_setting,
)
from gbdraw.session_resources import canonical_resource_ids  # noqa: E402
from gbdraw.web_support.feature_catalog import (  # noqa: E402
    ANCHOR_FEATURE_CATALOG_SCHEMA,
    FEATURE_CATALOG_SCHEMA,
    INTERACTIVE_EMBED_SCHEMA,
    LEGACY_FEATURE_CATALOG_SCHEMA,
    SEQUENCE_FEATURE_CATALOG_SCHEMA,
    canonical_catalog_sequence_sources,
    materialize_catalog_nucleotide_sequence,
    promote_legacy_feature_catalog,
    select_feature_catalog_item,
)
from tools import test_data  # noqa: E402
from tools.gallery_artifact_manifest import regenerating_gallery_outputs  # noqa: E402

# Interactive SVG metadata embeds one catalog item in the export profile
# (schema 5, with drawn selector values and the sequences); published Gallery
# SVGs written before schema 5 carry schema 4.
INTERACTIVE_CATALOG_SCHEMAS = frozenset(
    {ANCHOR_FEATURE_CATALOG_SCHEMA, INTERACTIVE_EMBED_SCHEMA}
)


WEB_ROOT = REPO_ROOT / "gbdraw" / "web"
GALLERY_ROOT = WEB_ROOT / "gallery"
EXAMPLE_ROOT = GALLERY_ROOT / "examples"
SESSION_ROOT = GALLERY_ROOT / "sessions"
SOURCE_ROOT = GALLERY_ROOT / "sources"
THUMBNAIL_ROOT = GALLERY_ROOT / "thumbnails"
PREVIEW_ROOT = GALLERY_ROOT / "previews"
PREVIEW_WIDTH = 1600
INTERACTIVE_SVG_HARD_LIMIT = 41_943_040
DECODED_METADATA_HARD_LIMIT = 200_000_000
DECODED_METADATA_REGRESSION_CEILING = 220_000_000

_RENDERED_RECORD_SUFFIX_RE = re.compile(r"_record_\d+$")
_SVG_PART_SUFFIX_RE = re.compile(r"__part\d+$")
_SVG_FEATURE_ID_RE = re.compile(r'data-gbdraw-feature-id=["\']([^"\']+)["\']')


@dataclass(frozen=True)
class GallerySessionExample:
    id: str
    title: str
    tags: tuple[str, ...]
    description: str
    workflow: str
    input_summary: str
    display_order: int
    command_note: str
    sync_result_svg: bool = True
    compressed_metadata: bool = False
    source_note: str = "The Session file and generated SVG output are stored with the gallery assets."
    command: str = ""
    # Refresh builds the Session from ``command`` and its declared inputs
    # instead of replaying the stored Session. The command runs in
    # ``command_dir`` (relative to the repository root), where its relative
    # input paths resolve.
    session_from_command: bool = False
    command_dir: str = ""
    # The inputs of a command whose files are kept in more than one folder: the repository path of each. Refresh
    # runs the command in a folder that holds each under its own name, as a reader's download folder does, in
    # place of ``command_dir``.
    command_inputs: tuple[str, ...] = ()

    @property
    def session_path(self) -> Path:
        return SESSION_ROOT / f"{self.id}.gbdraw"

    @property
    def command_cwd(self) -> Path:
        return REPO_ROOT / self.command_dir

    def command_input(self, name: str) -> Path:
        """The file the command reads as ``name``."""

        inputs = {Path(path).name: REPO_ROOT / path for path in self.command_inputs}
        return inputs[name] if self.command_inputs else self.command_cwd / name

    @property
    def session_ref(self) -> str:
        return f"./sessions/{self.session_path.name}"

    @property
    def source_svg_path(self) -> Path:
        return SOURCE_ROOT / f"{self.id}.svg"

    @property
    def output_svg_path(self) -> Path:
        return self.gallery_svg_path

    @property
    def gallery_svg_path(self) -> Path:
        return EXAMPLE_ROOT / f"{self.id}.svg"

    @property
    def gallery_svg_ref(self) -> str:
        return f"./examples/{self.id}.svg"

    @property
    def thumbnail_path(self) -> Path:
        return THUMBNAIL_ROOT / f"{self.id}.webp"

    @property
    def thumbnail_ref(self) -> str:
        return f"./thumbnails/{self.id}.webp"

    @property
    def preview_path(self) -> Path:
        return PREVIEW_ROOT / f"{self.id}.png"


HMMTDNA_ATSKEW_COMMAND = (
    "gbdraw circular -o HmmtDNA_ATskew --species '<i>Homo sapiens</i>' "
    "-k CDS,rRNA,tRNA,tmRNA,ncRNA,repeat_region -p ajisai --window 500 --step 50 "
    "--definition_font_size 28 --label_font_size 20 --track_type middle -l left --labels "
    "--qualifier_priority HmmtDNA_qualifier_priority.tsv --circular_track_axis_index 0 "
    "--circular_track_slot features:features@lane_direction=split "
    "--circular_track_slot gc_content:dinucleotide_content@w=0.1 "
    "--circular_track_slot gc_skew:dinucleotide_skew@w=0.1 "
    "--circular_track_slot "
    "'a_skew_2:dinucleotide_skew@w=0.1,nt=AT,positive_color=#deaf6e,negative_color=#7294e3,legend_label=AT skew' "
    "--circular_track_slot ticks:ticks@tick_label_layout=label_in_tick_out "
    "--gbk HmmtDNA.gbk -f interactive_svg"
)

HEPATOPLASMA_SCABRUM_DEPTH_COMMAND = (
    "gbdraw circular --gbk AP027133.gb -o hepatoplasma_scabrum_depth -f interactive_svg "
    "--depth_track AP027133.DRR394922.depth-1kb.tsv --depth_track_label 'DRR394922 mean depth' "
    "--depth_window 1 --depth_step 1000 --depth_max 80 --depth_width 60 "
    "--depth_large_tick_interval 20 --depth_small_tick_interval 10 --depth_tick_font_size 14 "
    "-l left --separate_strands"
)

ECOLI_O157_SAKAI_RINGS_COMMAND = (
    "gbdraw circular --gbk NC_002695.2.gbk -o ecoli_o157_sakai_rings -f interactive_svg -l left --separate_strands "
    "--losat losatn --conservation_sequence NZ_CP008957.1.fna NC_000913.3.fna NC_004431.1.fna "
    "--conservation_labels 'O157:H7 EDL933' 'K-12 MG1655' 'CFT073 (UPEC)' "
    "--conservation_colors '#81a5cc' '#e5a972' '#7cb075' "
    "--annotation_table ecoli_o157_sakai_islands.tsv "
    "--circular_track_axis_index 1 "
    "--circular_track_slot 'islands:annotations@set_id=islands,side=outside' "
    "--circular_track_slot 'features:features@lane_direction=inside' "
    "--circular_track_slot 'conservation_1:sequence_conservation@track_index=1,source_index=0' "
    "--circular_track_slot 'conservation_2:sequence_conservation@track_index=2,source_index=1' "
    "--circular_track_slot 'conservation_3:sequence_conservation@track_index=3,source_index=2' "
    "--circular_track_slot 'ticks:ticks@tick_label_layout=label_in_tick_out' "
    "--circular_track_slot 'gc_content:dinucleotide_content' "
    "--circular_track_slot 'gc_skew:dinucleotide_skew' "
    "--circular_track_slot 'islands_tint:annotations@set_id=islands_tint,side=overlay,anchor_slot=features,"
    "to_slot=conservation_3,layer=foreground,z=1'"
)

HMMTDNA_BASIC_COMMAND = (
    "gbdraw circular --gbk HmmtDNA.gbk -o HmmtDNA_basic_circular "
    "-f interactive_svg --separate_strands --track_type middle --labels out "
    "--species '<i>Homo sapiens</i>'"
)

TOBACCO_CHLOROPLAST_COMMAND = (
    "gbdraw circular --gbk NC_001879.gbk "
    "--annotation_table nicotiana-tabacum-regions-span.tsv --separate_strands "
    "-k CDS,rRNA,tRNA,tmRNA,ncRNA,misc_RNA,rep_origin "
    "-t builtin:plastid --qualifier_priority qualifier_priority.tsv "
    "--block_stroke_width 1 --block_stroke_color black --axis_stroke_width 3 "
    "--line_stroke_width 2 --no-skew -p default --track_type tuckin "
    "--labels both --label_placement radial --outer_label_x_radius_offset 0.90 "
    "--outer_label_y_radius_offset 0.90 --inner_label_x_radius_offset 0.975 "
    "--inner_label_y_radius_offset 0.975 --species '<i>Nicotiana tabacum</i>' "
    "--definition_font_size 28 --legend upper_left "
    "--circular_track_slot 'features:features@side=overlay,lane_direction=split' "
    "--circular_track_slot "
    "'plastome_tint:annotations@set_id=plastome_tint,side=overlay,anchor_slot=features,"
    "layer=underlay,to_slot=gc_content,marks=highlight,padding_px=0,show_labels=false,z=-1' "
    "--circular_track_slot "
    "'plastome_regions:annotations@set_id=plastome_regions,side=inside,r=0.65,w=20px,"
    "show_labels=true,padding_px=1,overflow=compress,inner_gap_px=1,outer_gap_px=1' "
    "--circular_track_slot 'gc_content:dinucleotide_content@side=inside,r=0.56,w=0.08' "
    "-o tobacco-chloroplast -f interactive_svg"
)

LAMBDA_BASIC_COMMAND = (
    "gbdraw linear --gbk NC_001416.gb -o lambda_basic_linear -f interactive_svg "
    "--separate_strands --show_labels all --scale_style ruler --legend left"
)

BGC_COMMAND = (
    "gbdraw linear --losat losatp --losatp_mode similarity_groups "
    "--similarity_alignment_feature CAF33315.1 -f interactive_svg "
    "--gbk BGC0000708.gbk BGC0000709.gbk BGC0000711.gbk BGC0000712.gbk BGC0000713.gbk "
    "--reverse_complement 0 --reverse_complement 0 --reverse_complement 0 "
    "--reverse_complement 0 --reverse_complement 1 "
    "-k CDS,rRNA,tRNA,tmRNA,ncRNA,repeat_region -p orange "
    "-d BGC0000708-BGC0000713_default_colors.tsv "
    "-t BGC0000708-BGC0000713_specific_colors.tsv "
    "--qualifier_priority BGC0000708-BGC0000713_qualifier_priority.tsv "
    "--show_labels first --label_placement above_feature --label_rotation 45 "
    "--pairwise_match_style curve --scale_style ruler "
    "--plot_title 'Aminoglycoside biosynthetic gene clusters from <i>Streptomyces</i> spp.' "
    "--keep_definition_left_aligned --identity 30 --block_stroke_width 2 "
    "--block_stroke_color '#262626' --line_stroke_width 2 --axis_stroke_width 5 "
    "--legend_box_size 20 --legend_font_size 20 --label_font_size 18 --feature_height 75 "
    "--arrow_shaft_width_ratio 0.6 --arrow_head_length_ratio 0.64 "
    "--ruler_label_font_size 20 --definition_line_style name:size=20,weight=bold "
    "--definition_line_style subtitle:size=20 "
    "--definition_line_style 'accession:size=20,color=#7b7c7d' "
    "--definition_line_style 'length:size=20,color=#7b7c7d' "
    "-l bottom -o BGC0000708-BGC0000713"
)

HEPATOPLASMATACEAE_COLLINEAR_COMMAND = (
    "gbdraw linear --losat_threads 32 --losat losatp --losatp_mode collinear "
    "--collinear_infer_orthogroups on --losatp_member_max_hits 5 -f interactive_svg "
    "--gbk AP027078.gb AP027131.gb AP027133.gb AP027132.gb NZ_CP006932.gb "
    "--align_center --separate_strands --pairwise_match_style curve --scale_style ruler "
    "--gc --skew --palette ajisai --collinear_color_mode orientation_identity "
    "-o hepatoplasmataceae_collinear"
)

HEPATOPLASMATACEAE_ORTHOGROUP_COMMAND = (
    "gbdraw linear --losat_threads 32 --losat losatp --losatp_mode similarity_groups "
    "--losatp_member_max_hits 5 -f interactive_svg "
    "--gbk AP027078.gb AP027131.gb AP027133.gb AP027132.gb NZ_CP006932.gb "
    "--align_center --separate_strands --pairwise_match_style curve --scale_style ruler "
    "--gc --skew --palette ajisai -o hepatoplasmataceae_orthogroup"
)

MAJANIVIRUS_COMMAND = (
    "gbdraw linear --separate_strands --losat_threads 32 --losat losatp "
    "--losatp_mode similarity_groups --collinear_infer_orthogroups on --losatp_member_max_hits 5 "
    "--definition_font_size 18 --block_stroke_width 1 "
    "--line_stroke_width 2 --legend_box_size 18 --legend_font_size 18 "
    "-d modified_default_colors.tsv -t majani_custom_color_table.tsv --align_center "
    "--bitscore 100 --evalue 1e-3 --identity 20 --hide_length -f interactive_svg "
    "--pairwise_match_style curve --keep_definition_left_aligned --comparison_height 25 "
    "--gbk MjeNMV.gb MelaMJNV.gb PemoMJNVA.gb PeseMJNV.gb PemoMJNVB.gb LvMJNV.gb "
    "TrcuMJNV.gb MeenMJNV.gb MejoMJNV.gb "
    "--reverse_complement 0 --reverse_complement 0 --reverse_complement 0 "
    "--reverse_complement 0 --reverse_complement 0 --reverse_complement 1 "
    "--reverse_complement 0 --reverse_complement 0 --reverse_complement 0 "
    "-o majanivirus_orthogroup"
)

VNIG_COMMAND = (
    "gbdraw circular -o Vnig_TUMSAT-TG-2018 --separate_strands "
    "-k CDS,rRNA,tRNA,tmRNA,ncRNA,repeat_region -p orchid --track_type tuckin -l left "
    "--plot_title '<i>Vibrio nigripulchritudo</i> TUMSAT-TG-2018, complete genome' "
    "--plot_title_position bottom --multi_record_canvas --multi_record_size_mode auto "
    "--multi_record_min_radius_ratio 0.55 --multi_record_column_gap_ratio 0.1 "
    "--multi_record_row_gap_ratio 0.05 --multi_record_position '#1@1' "
    "--multi_record_position '#2@1' --multi_record_position '#3@2' "
    "--multi_record_position '#4@2' --multi_record_position '#5@2' "
    "--multi_record_position '#6@2' --gbk GCF_015097735.1_ASM1509773v1_genomic.gbff "
    "-f interactive_svg"
)

VIBRIO_HARVEYI_GROUP_COMMAND = (
    "gbdraw linear --records_table examples/vibrio-harveyi-group-linear-records.tsv "
    "--linear_record_gap 48 --track_layout above --scale_style ruler --ruler_on_axis "
    "--scale_interval 750000 --separate_strands --hide_accession --hide_length "
    "--definition_font_size 16 --definition_line_style 'name:size=18,weight=bold' "
    "--definition_line_style 'subtitle:size=16' --keep_definition_left_aligned "
    "--losat losatp --losatp_mode collinear --collinear_infer_orthogroups on "
    "--collinear_search_scope adjacent "
    "--losatp_max_target_seqs 5 --collinear_min_anchors 3 "
    "--collinear_max_unit_gap 2 --collinear_max_diagonal_drift 2 "
    "--collinear_color_mode orientation_identity --pairwise_match_style curve "
    "--losat_threads 16 --feature_shape CDS=rectangle --feature_shape rRNA=rectangle "
    "--feature_shape tRNA=rectangle --feature_shape tmRNA=rectangle "
    "--feature_shape ncRNA=rectangle --feature_shape misc_RNA=rectangle "
    "--feature_shape repeat_region=rectangle --block_stroke_width 0 "
    "--axis_stroke_width 2 --line_stroke_width 1 --legend bottom "
    "-o vibrio-harveyi-group-collinear -f interactive_svg"
)

EXAMPLES: tuple[GallerySessionExample, ...] = (
    GallerySessionExample(
        id="HmmtDNA_basic_circular",
        title="A first circular genome map (human mitochondrial genome)",
        tags=("Circular", "Interactive SVG"),
        description=(
            "The 16,569-bp human mitochondrial genome from one GenBank record, with labeled "
            "genes and rings for GC content and GC skew. With separate strands, forward-strand "
            "genes sit on the outer lane and reverse-strand genes on the inner lane, and product "
            "names are placed outside the circle or inside the longest arrows. Find NADH dehydrogenase subunit 6 and eight "
            "tRNA genes on the inner lane: they are the genes on the reverse strand."
        ),
        workflow="Make a first circular map",
        input_summary="1 GenBank file",
        display_order=10,
        command_note="Download HmmtDNA.gbk from the Files tab, then run this command in the same directory.",
        command=HMMTDNA_BASIC_COMMAND,
    ),
    GallerySessionExample(
        id="lambda_basic_linear",
        title="A first linear genome map (phage lambda)",
        tags=("Linear", "Interactive SVG"),
        description=(
            "The 48,502-bp phage lambda genome as one linear track, with every CDS labeled by "
            "its product. With separate strands, forward-strand genes sit above the axis and "
            "reverse-strand genes below it, and a ruler marks positions in kbp. The head and "
            "tail genes in the first 22 kbp are on the forward strand, while most genes between "
            "22 and 38 kbp are on the reverse strand."
        ),
        workflow="Make a first linear map",
        input_summary="1 GenBank file",
        display_order=20,
        command_note="Download NC_001416.gb from the Files tab, then run this command in the same directory.",
        command=LAMBDA_BASIC_COMMAND,
    ),
    GallerySessionExample(
        id="HmmtDNA_ATskew",
        title="Strand composition of the human mitochondrial genome (AT skew)",
        tags=("Circular", "Interactive SVG"),
        description=(
            "The human mitochondrial genome with GC content, GC skew, and AT skew rings inside "
            "the gene ring, each computed in 500-bp windows moved in 50-bp steps. The AT skew "
            "ring is an extra track that compares A with T, and a qualifier priority table labels "
            "genes by gene name (ND1, COX1) instead of product. Compare the two skew rings window "
            "by window; each is drawn around its genome-wide average, so its colors mark windows "
            "above or below that average."
        ),
        workflow="Add an AT skew track",
        input_summary="1 GenBank + 1 qualifier TSV",
        display_order=30,
        command_note="Download both HmmtDNA.gbk and HmmtDNA_qualifier_priority.tsv from Files before running the command.",
        command=HMMTDNA_ATSKEW_COMMAND,
        session_from_command=True,
        command_inputs=(
            "gbdraw/web/tutorial-data/human-mitochondrion/HmmtDNA.gbk",
            "gbdraw/web/gallery/files/HmmtDNA_qualifier_priority.tsv",
        ),
    ),
    GallerySessionExample(
        id="tobacco-chloroplast",
        title="Quadripartite structure of a chloroplast genome (<i>Nicotiana tabacum</i>)",
        tags=("Circular", "Interactive SVG"),
        description=(
            "The 155,943-bp tobacco chloroplast genome with its large single-copy region (LSC), "
            "small single-copy region (SSC), and two inverted repeats (IRa and IRb) tinted from "
            "the gene track through the GC content track and named on curved labels along an "
            "inner ring. An annotation table supplies the four region boundaries, and the "
            "built-in plastid color table groups genes by function, such as photosystem I, RNA polymerase, and NADH "
            "dehydrogenase. Genes in the inverted repeats, such as <i>ycf2</i>, <i>ndhB</i>, and "
            "the rRNA genes, appear twice: once in IRa and once in IRb."
        ),
        workflow="Mark genome regions",
        input_summary="1 GenBank + 2 TSV files",
        display_order=40,
        command_note="Download NC_001879.gbk and the two Gallery TSV files, then run the command in the same directory.",
        command=TOBACCO_CHLOROPLAST_COMMAND,
        session_from_command=True,
        command_dir="gbdraw/web/tutorial-data/tobacco-plastome-regions",
    ),
    GallerySessionExample(
        id="hepatoplasma_scabrum_depth",
        title="Read depth around a bacterial genome (<i>Ca.</i> Hepatoplasma scabrum)",
        tags=("Circular", "Read depth", "Interactive SVG"),
        description=(
            "The 606,194-bp genome of <i>Ca.</i> Hepatoplasma scabrum Ps-JP with a ring of mean read "
            "depth from sequencing run DRR394922, drawn from a table of 1-kbp means, inside the gene "
            "ring and outside the GC content and GC skew rings. The depth scale ends at 80x. "
            "Coverage stays near 20x around the genome, with one sharp peak to about 75x near 246 kbp."
        ),
        workflow="Add a read-depth track",
        input_summary="1 GenBank + 1 depth TSV",
        display_order=45,
        command_kind="runnable",
        command_note="Download AP027133.gb and the depth table from Files, then run this command in the same directory.",
        command=HEPATOPLASMA_SCABRUM_DEPTH_COMMAND,
    ),
    GallerySessionExample(
        id="ecoli_o157_sakai_rings",
        title="Strain-specific islands in whole-genome comparison rings (<i>Escherichia coli</i> O157:H7 Sakai)",
        tags=("Circular", "Comparison rings", "Region annotations", "LOSAT", "Interactive SVG"),
        description=(
            "The 5,498,578-bp chromosome of <i>Escherichia coli</i> O157:H7 Sakai with three nucleotide identity "
            "rings from one LOSATN search in the browser: O157:H7 EDL933, K-12 MG1655, and the uropathogenic "
            "strain CFT073. EDL933 covers almost the whole chromosome, while K-12 and CFT073 leave many gaps, "
            "several at the same places. Six of them are tinted across the rings and named: the Stx1 and Stx2 "
            "phages, which carry the Shiga toxin genes, the tellurite resistance island, the LEE island, a phage "
            "with effector genes, and a prophage that EDL933 also lacks."
        ),
        workflow="Add comparison rings and mark islands",
        input_summary="1 GenBank + 3 FASTA + 1 region TSV",
        display_order=47,
        command_kind="runnable",
        command_note=(
            "Download the four genomes and ecoli_o157_sakai_islands.tsv from Files, then run this command in "
            "the same directory."
        ),
        command=ECOLI_O157_SAKAI_RINGS_COMMAND,
        # The feature popups of a 5.5-Mbp chromosome hold about 37 MB of metadata.
        compressed_metadata=True,
        source_note=(
            "The interactive SVG with gzip-compressed metadata and the complete Session file "
            "are stored with the gallery assets."
        ),
    ),
    GallerySessionExample(
        id="Vnig_TUMSAT-TG-2018",
        title="Every replicon of a multi-replicon bacterial genome on one canvas (<i>Vibrio nigripulchritudo</i>)",
        tags=("Circular", "Multi-record", "Interactive SVG"),
        description=(
            "The complete genome of <i>Vibrio nigripulchritudo</i> TUMSAT-TG-2018 from one "
            "RefSeq GenBank file: two chromosomes and four plasmids, each drawn as its own circle "
            "with GC content and GC skew. Automatic sizing gives longer replicons larger circles "
            "while keeping the small plasmids readable, with the chromosomes in the first row and "
            "the plasmids in the second. Compare chromosome 1 (4,072,236 bp) with the smallest "
            "plasmid, pVNTG4 (37,131 bp)."
        ),
        workflow="Draw every replicon on one canvas",
        input_summary="1 multi-record GenBank file",
        display_order=50,
        command_note="Download the pinned RefSeq assembly named in Files; no sequence search is required.",
        command=VNIG_COMMAND,
        session_from_command=True,
        command_dir="tests/test_inputs",
    ),
    GallerySessionExample(
        id="hepatoplasmataceae_collinear",
        title="Shared gene order between neighboring genomes (Hepatoplasmataceae)",
        tags=("Linear", "Collinear groups", "LOSAT", "Interactive SVG"),
        description=(
            "Five Hepatoplasmataceae genomes, one per row. LOSATP collinear blocks join protein "
            "matches that keep the same local order between neighboring rows: blue for the same "
            "orientation, red for inverted, darker for higher identity. Long blue blocks join the "
            "last three genomes, while blocks between the first three rows are short, cross each "
            "other, and are often inverted."
        ),
        workflow="Compare gene order",
        input_summary="5 GenBank files",
        display_order=60,
        command_note="Download the five accession-pinned GenBank inputs from Files. The command runs LOSATP locally.",
        command=HEPATOPLASMATACEAE_COLLINEAR_COMMAND,
    ),
    GallerySessionExample(
        id="vibrio-harveyi-group-collinear",
        title="Collinearity analysis of multi-replicon bacterial genomes (<i>Vibrio</i> spp.)",
        tags=("Linear", "Multi-record", "Collinear groups", "LOSAT", "Interactive SVG"),
        description=(
            "Two <i>Vibrio</i> genomes, each with two chromosomes. Each chromosome is rotated "
            "in gbdraw to start at its replication initiator gene \u2014 <i>dnaA</i> on "
            "chromosome I and <i>rctB</i> on chromosome II \u2014 so records that NCBI starts "
            "at unrelated positions line up. Inversions occur within each chromosome, but "
            "collinear blocks rarely connect chromosome I to chromosome II."
        ),
        workflow="Align replicons at their replication origin",
        input_summary="2 multi-record GenBank files; 4 chromosomes",
        display_order=65,
        command_note=(
            "Run from a source checkout after python tools/test_data.py fetch: "
            "the records table is under examples/ and reads the two GBFF files "
            "under tests/test_inputs/."
        ),
        command=VIBRIO_HARVEYI_GROUP_COMMAND,
        session_from_command=True,
        compressed_metadata=True,
        source_note=(
            "The interactive SVG with gzip-compressed metadata, complete Session file, "
            "and uncompressed source figure are stored with the gallery assets."
        ),
    ),
    GallerySessionExample(
        id="hepatoplasmataceae_orthogroup",
        title="Protein similarity groups across five genomes (Hepatoplasmataceae)",
        tags=("Linear", "Similarity groups", "LOSAT", "Interactive SVG"),
        description=(
            "The five Hepatoplasmataceae genomes of the collinear example, linked by LOSATP "
            "similarity groups instead of collinear blocks. Similarity groups searches every pair "
            "of genomes and groups proteins that match; links join group members in neighboring "
            "rows, darker for higher identity. Compare the parallel links between the last three "
            "genomes with the crossing links between the first three; the links show protein "
            "similarity, not orthology."
        ),
        workflow="Group similar proteins",
        input_summary="5 GenBank files",
        display_order=70,
        command_note="Download the five accession-pinned GenBank inputs from Files. The command runs LOSATP locally.",
        command=HEPATOPLASMATACEAE_ORTHOGROUP_COMMAND,
    ),
    GallerySessionExample(
        id="BGC0000708-BGC0000713",
        title="Protein similarity among aminoglycoside biosynthetic gene clusters (<i>Streptomyces</i> spp.)",
        tags=("Linear", "Similarity groups", "LOSAT", "Interactive SVG"),
        description=(
            "Five aminoglycoside biosynthetic gene clusters from MIBiG (lividomycin, two neomycin, "
            "paromomycin, and ribostamycin), colored by antiSMASH gene kind and linked by LOSATP "
            "similarity groups at 30% identity or more. The records are aligned on the group of "
            "the ABC transporter <i>neoU</i> from the first neomycin cluster; the lividomycin "
            "cluster has two members of that group, and its <i>livU</i> is the anchor. Only the "
            "lividomycin cluster shows gene labels. A run of core biosynthetic genes links "
            "through all five clusters, while "
            "regulatory genes appear only in the two neomycin clusters; the links show protein "
            "similarity, not phylogenetic orthology."
        ),
        workflow="Compare gene clusters by protein similarity",
        input_summary="5 GenBank + 3 color/label TSV files",
        display_order=80,
        command_note=(
            "Files provides the five MIBiG records and three TSV files. "
            "The saved Session retains the reviewed alignment and comparison result."
        ),
        command=BGC_COMMAND,
    ),
    GallerySessionExample(
        id="majanivirus_orthogroup",
        title="Protein similarity across nine majanivirus genomes",
        tags=("Linear", "Similarity groups", "LOSAT", "Interactive SVG"),
        description=(
            "Nine majanivirus genomes from penaeid shrimp, one per row, linked by LOSATP similarity "
            "groups at 20% identity or more. A color table marks WSSV-like proteins, BIRP, and "
            "tyrosine recombinase by product name. The Litopenaeus vannamei majanivirus genome "
            "is shown reverse-complemented, so its synteny with the other genomes reads left to "
            "right. The first five genomes share dense, high-identity links, while links further "
            "down are paler and sparser; the links show protein similarity, not orthology."
        ),
        workflow="Compare many genomes by protein similarity",
        input_summary="9 GenBank + 2 color TSV files",
        display_order=90,
        command_note="Download the nine accession-pinned records and both repository-managed color tables from Files.",
        command=MAJANIVIRUS_COMMAND,
    ),
    GallerySessionExample(
        id="bacillus_velezensis_fengycin",
        title="One locus found in three <i>Bacillus velezensis</i> genomes",
        tags=("Linear", "Multi-record", "Similarity groups", "LOSAT", "Find in other files", "Interactive SVG"),
        description=(
            "A 77.7-kbp locus of <i>Bacillus velezensis</i> FZB42 with its five non-ribosomal peptide "
            "synthetase genes, selected on the whole chromosome and found with Find in other files in the "
            "complete genome of strain CBMB205 and in the 74-contig draft assembly of strain SK19.001. "
            "CBMB205 holds the locus in one window on the reverse strand; SK19.001 holds it in pieces on four "
            "contigs, which share its row as numbered windows listed under the row name. LOSATP similarity "
            "groups link the genes, and a color table marks non-ribosomal peptide synthetases, transporters, "
            "and transcriptional regulators by product name."
        ),
        workflow="Find a locus in other genomes",
        input_summary="3 GenBank + 3 color/label TSV files",
        display_order=100,
        command_kind="runnable",
        command_note=(
            "Download the Session file with the Session button, then run this command in the same directory. "
            "The Session holds the input files and the color and label tables."
        ),
    ),
    GallerySessionExample(
        id="vibrio_parahaemolyticus_pva1",
        title="An AHPND plasmid found in two more <i>Vibrio parahaemolyticus</i> genomes",
        tags=("Linear", "Multi-record", "Similarity groups", "LOSAT", "Find in other files", "Interactive SVG"),
        description=(
            "The 68.8-kbp AHPND plasmid of <i>Vibrio parahaemolyticus</i> 19-021-D1, found with Find in other "
            "files in the plasmid of strain 20-082A3 and in the 97-contig draft assembly of strain CAVP11. The "
            "search window starts at 63,090 and runs across the origin to 63,089, in an intergenic gap, so no "
            "gene is cut. The 20-082A3 plasmid is one window across its own origin on the reverse strand; "
            "CAVP11 holds the plasmid on three contigs. Colors mark the <i>pirA</i> and <i>pirB</i> toxin genes "
            "by locus tag, and conjugative transfer, transposases and recombinases, and replication and "
            "mobilization genes by product name; 20-082A3 lacks <i>pirA</i>."
        ),
        workflow="Find a plasmid in other genomes",
        input_summary="3 GenBank + 3 color/label TSV files",
        display_order=110,
        command_kind="runnable",
        command_note=(
            "Download the Session file with the Session button, then run this command in the same directory. "
            "The Session holds the input files and the color and label tables."
        ),
    ),
)


def _format_size(num_bytes: int) -> str:
    if num_bytes >= 1024 * 1024:
        return f"{num_bytes / (1024 * 1024):.1f} MB"
    return f"{num_bytes / 1024:.0f} KB"


def _load_session(example: GallerySessionExample) -> tuple[dict[str, Any], str | None]:
    """The view of the drawing the example's Session shows, and that drawing's ID when the Session
    holds others, which a ``--session`` replay then names with ``--drawing``."""

    from tools.refresh_gallery_sessions import _gallery_view, _read_session_file

    session = _read_session_file(example.session_path)
    if not isinstance(session, dict):
        raise ValueError(f"{example.session_path} did not contain a JSON object.")
    view, drawing_id = _gallery_view(session)
    return view, drawing_id if len(session.get("drawings") or ()) > 1 else None


def _session_cli_invocation(session: dict[str, Any]) -> dict[str, Any]:
    cli = session.get("cliInvocation")
    if isinstance(cli, dict):
        return cli
    config = session.get("config")
    if isinstance(config, dict):
        cli = config.get("cliInvocation")
        if isinstance(cli, dict):
            return cli
    return {}


def _session_raw_args(session: dict[str, Any]) -> list[str]:
    cli = _session_cli_invocation(session)
    args = cli.get("args")
    if isinstance(args, list):
        return [str(arg) for arg in args]

    cli_options = _session_cli_options(session)
    raw_args = cli_options.get("rawArgs")
    if isinstance(raw_args, list):
        return [str(arg) for arg in raw_args]
    return []


def _session_cli_options(session: dict[str, Any]) -> dict[str, Any]:
    # Session 46 keeps a draft's CLI options at the top level.
    config = session.get("config") if isinstance(session.get("config"), dict) else {}
    cli_options = session.get("cliOptions", config.get("cliOptions"))
    return cli_options if isinstance(cli_options, dict) else {}


def _session_command(session: dict[str, Any], session_name: str, drawing: str | None = None) -> str:
    """The card command: the Session's own CLI arguments, or a replay of the Session file under the name
    the Gallery downloads it as (``session_name``), naming ``drawing`` when the Session holds others."""

    cli = _session_cli_invocation(session)
    ui = session.get("ui") if isinstance(session.get("ui"), dict) else {}
    cli_options = _session_cli_options(session)
    mode = str(cli.get("mode") or cli_options.get("mode") or ui.get("mode") or "linear")
    raw_args = _session_raw_args(session)
    if raw_args:
        return shlex.join(["gbdraw", mode, *raw_args])
    return shlex.join(["gbdraw", mode, "--session", session_name, *(["--drawing", drawing] if drawing else [])])


# Settings a Web-saved Session stores as configuration overrides (key, with the Session's mode) and the CLI
# reads from a flag. The card command takes them from the Session; a test ties each pair to the CLI.
SESSION_CONFIG_FLAGS: tuple[tuple[str, str], ...] = (("objects.axis.{mode}.stroke_color", "--axis_stroke_color"),)


def _with_session_values(command: str, session: dict[str, Any]) -> str:
    """Add the values a Web-saved Session owns to its card command.

    The Web writes each record's name and subtitle into the Session's request; the CLI draws names
    only from --record_label and --record_subtitle (OV-1698), so they follow the --gbk files. The
    settings of SESSION_CONFIG_FLAGS follow them from the Session's configuration overrides (OV-1703).
    The Session is the one owner of these values, so the declared command never repeats them by hand.
    The declared command writes the settings of the Session's protein comparison itself, and
    ``_check_session_protein_settings`` refuses one that differs from the Session (OV-4196).
    A CLI-made Session draws its own command's values.
    """

    if _session_cli_invocation(session):
        return command
    render_request = session.get("renderRequest")
    request = render_request if isinstance(render_request, dict) else {}
    records = request.get("records")
    presentations = [
        record.get("presentation") if isinstance(record, dict) and isinstance(record.get("presentation"), dict) else {}
        for record in (records if isinstance(records, list) else [])
    ]
    names: list[str] = []
    for key, flag in (("label", "--record_label"), ("subtitle", "--record_subtitle")):
        values = [str(presentation.get(key) or "") for presentation in presentations]
        if any(values):
            names.extend(f"{flag} {shlex.quote(value)}" for value in values)
    diagram_options = request.get("diagramOptions")
    overrides = diagram_options.get("configOverrides") if isinstance(diagram_options, dict) else None
    settings = [
        f"{flag} {shlex.quote(str(overrides[key]))}"
        for key, flag in ((template.format(mode=request.get("mode")), flag) for template, flag in SESSION_CONFIG_FLAGS)
        if isinstance(overrides, dict) and overrides.get(key) is not None
    ]
    _check_session_protein_settings(command, request)
    tokens = command.split(" ")
    if names:
        if "--gbk" not in tokens:
            raise ValueError("A Web-saved Gallery command with record names must declare its --gbk files.")
        end = tokens.index("--gbk") + 1
        while end < len(tokens) and not tokens[end].startswith("-"):
            end += 1
        tokens = [*tokens[:end], *names, *tokens[end:]]
    if settings:
        # Before the output prefix, which every card command declares last.
        end = tokens.index("-o") if "-o" in tokens else len(tokens)
        tokens = [*tokens[:end], *settings, *tokens[end:]]
    return " ".join(tokens)


def card_protein_setting_flags() -> list[ProteinSettingFlag]:
    """The protein comparison settings a card command carries: each one ``gbdraw linear`` has an option for,
    except the runtime ones (the LOSAT and BLAST+ programs and the thread count), which change no output and
    belong to the machine that runs the command."""

    runtime = {key for key, owner, _name in _PROTEIN_SETTINGS_WIRE if owner == "runtime"}
    return [
        row
        for row in describe_protein_comparison_flags()["settings"]
        if row["flag"] is not None and row["setting"] not in runtime
    ]


def protein_setting_value(settings: Mapping[str, object], row: ProteinSettingFlag) -> object:
    """The value ``row`` names in a ``generatedProteinComparison``'s settings; an optional setting they do not hold
    reads as its absent value."""

    held = stored_protein_setting(settings, row["setting"])
    if row["parameter"] is None:
        return held
    parameters = held.get("parameters") if isinstance(held, Mapping) else None
    if not isinstance(parameters, Mapping):
        raise ValueError(f"The protein comparison setting {row['setting']} holds no parameters.")
    return parameters[row["parameter"]]


def command_protein_settings(command: str) -> dict[str, object]:
    """The protein comparison settings a ``gbdraw linear`` card command writes: its options as the command's own
    parser reads them, encoded as the command encodes its request."""

    tokens = shlex.split(command)
    if tokens[:2] != ["gbdraw", "linear"]:
        raise ValueError(f"Not a gbdraw linear command: {command}")
    args = _linear_parser().parse_args(tokens[2:])
    options = replace(
        LinearDiagramOptions(), losat_search=_cli_losat_search(args), **_linear_collinearity_fields(args)
    )
    return _encode_protein_settings(options)


def session_protein_settings(request: Mapping[str, object]) -> Mapping[str, object] | None:
    """The settings of the request's ``generatedProteinComparison``, or None when it has none."""

    comparisons = request.get("comparisons")
    markers = [
        comparison["settings"]
        for comparison in (comparisons if isinstance(comparisons, list) else [])
        if isinstance(comparison, dict) and comparison.get("kind") == "generatedProteinComparison"
    ]
    if len(markers) > 1:
        raise ValueError("A Gallery request holds more than one generated protein comparison.")
    if markers and not isinstance(markers[0], Mapping):
        raise ValueError("A generated protein comparison holds no settings.")
    return markers[0] if markers else None


def _check_session_protein_settings(command: str, request: Mapping[str, object]) -> None:
    """Refuse a declared card command that does not write the protein comparison settings of the Session's
    request: every setting of ``card_protein_setting_flags``, read by the command's own parser, has the Session's
    value. The declared command is the one writer of these options; this only checks it."""

    settings = session_protein_settings(request)
    if settings is None:
        return
    declared = command_protein_settings(command)
    words = describe_protein_comparison_flags()["words"]
    for row in card_protein_setting_flags():
        value = protein_setting_value(settings, row)
        if protein_setting_value(declared, row) != value:
            word = words[json.dumps(value)] if value is None or isinstance(value, bool) else str(value)
            raise ValueError(
                f"The card command writes {row['flag']} with another value than its Session: declare "
                f"{row['flag']} {shlex.quote(word)}."
            )


def _example_command(example: GallerySessionExample, session: dict[str, Any], drawing: str | None = None) -> str:
    command = example.command or _session_command(session, example.session_path.name, drawing)
    if example.command and not example.session_from_command:
        command = _with_session_values(command, session)
    return command.replace("interactive-svg", "interactive_svg")


def _session_feature_sources(session: dict[str, Any]) -> list[str]:
    """The input files of a card: the files the shown drawing's records read.

    Each record names its files by resource ID (``renderRequest.records[].source``,
    ``canonical_resource_ids``), and the Session names each resource by the
    file the user chose (``webFiles.resourceOriginalNames``), whatever its
    suffix or compression.
    """

    original_names = _resource_original_names(session)
    sources: list[str] = []
    for record in session["renderRequest"]["records"]:
        for resource_id in sorted(canonical_resource_ids(record["source"])):
            name = original_names.get(resource_id)
            if not isinstance(name, str) or not name:
                raise ValueError(f"The Session names no file for its record resource {resource_id}.")
            if name not in sources:
                sources.append(name)
    return sources


def _session_result(
    session: dict[str, Any],
    example: GallerySessionExample,
) -> tuple[int, dict[str, Any]]:
    results = session.get("results")
    if not isinstance(results, list):
        raise ValueError(f"{example.session_path} does not contain a results array.")
    for result_index, result in enumerate(results):
        if not isinstance(result, dict):
            continue
        content = result.get("content")
        if isinstance(content, str) and "<svg" in content:
            return result_index, result
    raise ValueError(f"{example.session_path} does not contain a generated SVG result.")


def _session_result_svg(session: dict[str, Any], example: GallerySessionExample) -> str:
    return str(_session_result(session, example)[1]["content"])


def _session_feature_catalog(
    session: dict[str, Any],
) -> dict[str, object] | None:
    editor_state = session.get("editorState")
    catalog = (
        editor_state.get("featureCatalog")
        if isinstance(editor_state, dict)
        else None
    )
    if catalog is None:
        return None
    if isinstance(catalog, dict) and catalog.get("schema") in (
        LEGACY_FEATURE_CATALOG_SCHEMA,
        ANCHOR_FEATURE_CATALOG_SCHEMA,
        SEQUENCE_FEATURE_CATALOG_SCHEMA,
    ):
        return promote_legacy_feature_catalog(catalog)
    if (
        not isinstance(catalog, dict)
        or catalog.get("schema") != FEATURE_CATALOG_SCHEMA
        or not isinstance(catalog.get("items"), list)
    ):
        raise ValueError(
            "Session contains an invalid schema-3, schema-4, schema-5, or "
            f"schema-{FEATURE_CATALOG_SCHEMA} feature catalog."
        )
    return catalog


def _embedded_catalog_item(
    session: dict[str, Any],
    item: dict[str, object],
) -> dict[str, object]:
    """A stored catalog item with the sequences an exported Interactive SVG
    embeds, read from the Session's inputs by the producer the CLI and the Web
    export use (D5): the stored catalog holds none."""

    from gbdraw.web_support.catalog_sequences import read_embed_catalog_item

    request = session.get("renderRequest")
    resources = session.get("resources")
    if not isinstance(request, dict) or not isinstance(resources, dict):
        raise ValueError(
            "A Gallery Session with a feature catalog needs its committed "
            "request and its resources."
        )
    with tempfile.TemporaryDirectory(prefix="gbdraw-gallery-embed-") as workspace:
        paths: dict[str, str] = {}
        for resource_id, descriptor in resources.items():
            data = descriptor.get("data") if isinstance(descriptor, dict) else None
            if not isinstance(data, str):
                raise ValueError(f"Gallery Session resource {resource_id!r} has no bytes.")
            target = Path(workspace) / f"resource-{len(paths)}"
            target.write_bytes(base64.b64decode(data))
            paths[str(resource_id)] = str(target)
        output = Path(workspace) / "outputs"
        output.mkdir()
        try:
            return read_embed_catalog_item(request, paths, str(output), item)
        except GbdrawError as exc:
            raise ValueError(str(exc)) from exc


def _session_embedded_catalog_item(
    session: dict[str, Any],
    *,
    result_index: int,
    result_name: str,
) -> dict[str, object] | None:
    item = _session_catalog_item(
        session,
        result_index=result_index,
        result_name=result_name,
    )
    return None if item is None else _embedded_catalog_item(session, item)


def _session_catalog_item(
    session: dict[str, Any],
    *,
    result_index: int,
    result_name: str,
) -> dict[str, object] | None:
    catalog = _session_feature_catalog(session)
    if catalog is None:
        return None
    try:
        return select_feature_catalog_item(
            catalog,
            result_index=result_index,
            result_name=result_name,
        )
    except GbdrawError as exc:
        raise ValueError(str(exc)) from exc


def _session_interactive_context(
    session: dict[str, Any],
    *,
    result_index: int = 0,
    result_name: str | None = None,
) -> InteractiveSvgContext:
    catalog = _session_feature_catalog(session)
    if catalog is not None:
        results = session.get("results")
        if result_name is None and isinstance(results, list):
            if 0 <= result_index < len(results) and isinstance(
                results[result_index], dict
            ):
                result_name = str(results[result_index].get("name") or "")
        item = _session_catalog_item(
            session,
            result_index=result_index,
            result_name=str(result_name or ""),
        )
        assert item is not None
        return InteractiveSvgContext(
            features=tuple(
                feature
                for feature in item["features"]
                if isinstance(feature, dict)
            ),
            biological_features=tuple(
                feature
                for feature in item["biologicalFeatures"]
                if isinstance(feature, dict)
            ),
            orthogroups=tuple(
                group
                for group in item["orthogroups"]
                if isinstance(group, dict)
            ),
            annotations=tuple(
                annotation
                for annotation in item["annotations"]
                if isinstance(annotation, dict)
            ),
            record_keys=tuple(str(key) for key in item["recordKeys"]),
        )

    feature_state = session.get("features") if isinstance(session.get("features"), dict) else {}
    editor_state = session.get("editorState") if isinstance(session.get("editorState"), dict) else {}
    orthogroup_state = (
        session.get("orthogroupState") if isinstance(session.get("orthogroupState"), dict) else {}
    )
    ui = session.get("ui") if isinstance(session.get("ui"), dict) else {}
    config = session.get("config") if isinstance(session.get("config"), dict) else {}
    legend = editor_state.get("legend") if isinstance(editor_state.get("legend"), dict) else {}

    features = feature_state.get("extractedFeatures")
    biological_features = feature_state.get("biologicalFeatures")
    orthogroups = orthogroup_state.get("groups")
    legend_entries = legend.get("entries")
    current_colors = ui.get("appliedPaletteColors") or config.get("colors")
    return InteractiveSvgContext(
        features=features if isinstance(features, list) else (),
        biological_features=(
            biological_features
            if isinstance(biological_features, list)
            else features
            if isinstance(features, list)
            else ()
        ),
        orthogroups=orthogroups if isinstance(orthogroups, list) else (),
        legend_entries=legend_entries if isinstance(legend_entries, list) else (),
        current_colors=current_colors if isinstance(current_colors, dict) else {},
    )


def _stable_feature_id(feature: dict[str, Any]) -> str:
    stable_id = str(
        feature.get("stable_svg_id") or feature.get("stable_feature_id") or ""
    ).strip()
    return stable_id or _RENDERED_RECORD_SUFFIX_RE.sub(
        "", str(feature.get("svg_id") or "").strip()
    )


def _legacy_multipart_feature_id(feature: dict[str, Any]) -> str:
    parts = feature.get("location_parts")
    if not isinstance(parts, list) or len(parts) < 2 or not isinstance(parts[0], dict):
        return ""
    first = parts[0]
    strand = {"+": 1, "-": -1}.get(str(first.get("strand") or "").strip())
    try:
        return compute_feature_hash_from_parts(
            str(feature.get("type") or ""),
            int(first["start"]),
            int(first["end"]),
            strand,
            record_id=str(feature.get("record_id") or "") or None,
        )
    except (KeyError, TypeError, ValueError):
        return ""


def _legacy_multipart_feature_aliases(session: dict[str, Any]) -> dict[str, str]:
    feature_state = session.get("features") if isinstance(session.get("features"), dict) else {}
    features = feature_state.get("extractedFeatures")
    candidates: dict[str, set[str]] = {}
    for feature in (features if isinstance(features, list) else ()):
        if not isinstance(feature, dict):
            continue
        legacy_id = _legacy_multipart_feature_id(feature)
        stable_id = _stable_feature_id(feature)
        if legacy_id and stable_id and legacy_id != stable_id:
            candidates.setdefault(legacy_id, set()).add(stable_id)
    return {
        legacy_id: next(iter(stable_ids))
        for legacy_id, stable_ids in candidates.items()
        if len(stable_ids) == 1
    }


def _migrate_legacy_multipart_feature_ids(source: str, session: dict[str, Any]) -> str:
    migrated = source
    for legacy_id, stable_id in _legacy_multipart_feature_aliases(session).items():
        migrated = migrated.replace(legacy_id, stable_id)
    return migrated


def _catalog_sequence_sources(
    item: dict[str, object],
) -> tuple[dict[str, object], ...]:
    raw_sources = item.get("sequenceSources")
    return (
        tuple(
            source if isinstance(source, dict) else {}
            for source in raw_sources
        )
        if isinstance(raw_sources, list)
        else ()
    )


def _catalog_nucleotide_sequence(
    feature: dict[str, Any],
    item: dict[str, object],
    *,
    canonical_sources: tuple[str | None, ...] | None = None,
) -> str:
    sources = _catalog_sequence_sources(item)
    source_index = feature.get("sequenceSourceIndex")
    inline_sequence = str(
        feature.get("nucleotide_sequence")
        or feature.get("nucleotideSequence")
        or ""
    ).strip()
    if not inline_sequence and type(source_index) is int:
        record_keys = item.get("recordKeys")
        record_key = str(feature.get("recordKey") or "").strip()
        normalized_record_keys = (
            [str(value or "").strip() for value in record_keys]
            if isinstance(record_keys, list)
            else []
        )
        try:
            expected_record_index = normalized_record_keys.index(record_key)
        except ValueError:
            expected_record_index = -1
        source = (
            sources[source_index]
            if 0 <= source_index < len(sources)
            else {}
        )
        if (
            str(source.get("origin") or "").strip()
            not in {"linear-record", "circular-reference"}
            or type(source.get("recordIndex")) is not int
            or source.get("recordIndex") != expected_record_index
        ):
            return ""
    return materialize_catalog_nucleotide_sequence(
        feature,
        sources,
        canonical_sources=canonical_sources,
    )


def _catalog_location_parts(feature: dict[str, Any]) -> list[dict[str, object]]:
    raw_parts = feature.get("location_parts", feature.get("locationParts"))
    if isinstance(raw_parts, list) and raw_parts:
        return [
            dict(part)
            for part in raw_parts
            if isinstance(part, dict)
        ]
    start = feature.get("start")
    end = feature.get("end")
    if type(start) is not int or type(end) is not int:
        return []
    return [
        {
            "start": start,
            "end": end,
            "strand": feature.get("strand", ""),
            "display": f"{start + 1}..{end}",
        }
    ]


def _validate_source_feature_ids(
    example: GallerySessionExample,
    session: dict[str, Any],
    source: str,
) -> None:
    if _session_feature_catalog(session) is not None:
        result_index, result = _session_result(session, example)
        item = _session_embedded_catalog_item(
            session,
            result_index=result_index,
            result_name=str(result.get("name") or ""),
        )
        assert item is not None
        _validate_catalog_feature_ids(example, item, source)
        return
    _validate_extracted_feature_ids(example, session, source)


def _validate_catalog_feature_ids(
    example: GallerySessionExample,
    item: dict[str, object],
    source: str,
) -> None:
    """The source SVG's features against a catalog item in the export profile:
    every rendered feature has popup details and a nucleotide sequence."""

    try:
        item = select_feature_catalog_item(
            {"schema": INTERACTIVE_EMBED_SCHEMA, "items": [item]},
            result_index=item.get("resultIndex"),  # type: ignore[arg-type]
            result_name=str(item.get("resultName") or ""),
        )
    except GbdrawError as exc:
        raise ValueError(str(exc)) from exc
    canonical_sources = tuple(
        source.get("sequence")
        if isinstance(source.get("sequence"), str)
        else None
        for source in _catalog_sequence_sources(item)
    )
    biological_by_key = {
        (
            str(feature.get("recordKey") or "").strip(),
            str(feature.get("biologicalFeatureId") or "").strip(),
        ): feature
        for feature in item["biologicalFeatures"]
        if isinstance(feature, dict)
    }
    rendered_by_id = {
        str(feature.get("svgId") or "").strip(): feature
        for feature in item["features"]
        if isinstance(feature, dict)
        and str(feature.get("svgId") or "").strip()
    }
    metadata_ids = set(rendered_by_id)
    metadata_ids.update(
        str(feature.get("stableFeatureId") or "").strip()
        for feature in biological_by_key.values()
        if str(feature.get("stableFeatureId") or "").strip()
    )
    rendered_ids = {
        _SVG_PART_SUFFIX_RE.sub("", match)
        for match in _SVG_FEATURE_ID_RE.findall(source)
    }
    missing_ids = sorted(
        rendered_id
        for rendered_id in rendered_ids
        if rendered_id not in metadata_ids
        and _RENDERED_RECORD_SUFFIX_RE.sub("", rendered_id)
        not in metadata_ids
    )
    if missing_ids:
        preview = ", ".join(missing_ids[:5])
        raise ValueError(
            f"{example.id} source SVG contains {len(missing_ids)} "
            f"feature ID(s) without session metadata: {preview}"
        )

    problems: list[str] = []
    for svg_id, rendered in rendered_by_id.items():
        key = (
            str(rendered.get("recordKey") or "").strip(),
            str(rendered.get("biologicalFeatureId") or "").strip(),
        )
        biological = biological_by_key.get(key)
        if biological is None:
            problems.append(f"{svg_id}: unresolved biological reference")
            continue
        location_parts = _catalog_location_parts(biological)
        qualifiers = biological.get("qualifiers")
        if (
            not str(biological.get("record_id") or biological.get("recordId") or "").strip()
            or not str(biological.get("type") or "").strip()
            or not isinstance(biological.get("start"), int)
            or not isinstance(biological.get("end"), int)
            or not isinstance(location_parts, list)
            or not location_parts
            or (qualifiers is not None and not isinstance(qualifiers, dict))
            or not _catalog_nucleotide_sequence(
                biological,
                item,
                canonical_sources=canonical_sources,
            )
        ):
            problems.append(f"{svg_id}: incomplete popup details")
    if problems:
        preview = "; ".join(problems[:5])
        raise ValueError(
            f"{example.id} session contains {len(problems)} feature "
            f"metadata problem(s): {preview}"
        )


def _validate_extracted_feature_ids(
    example: GallerySessionExample,
    session: dict[str, Any],
    source: str,
) -> None:
    """The source SVG's features against a Session without a feature catalog."""

    feature_state = session.get("features") if isinstance(session.get("features"), dict) else {}
    features = feature_state.get("extractedFeatures")
    metadata_ids = {
        candidate
        for feature in (features if isinstance(features, list) else ())
        if isinstance(feature, dict)
        for candidate in (
            str(feature.get("svg_id") or "").strip(),
            _stable_feature_id(feature),
        )
        if candidate
    }
    rendered_ids = {
        _SVG_PART_SUFFIX_RE.sub("", match)
        for match in _SVG_FEATURE_ID_RE.findall(source)
    }
    missing_ids = sorted(
        rendered_id
        for rendered_id in rendered_ids
        if rendered_id not in metadata_ids
        and _RENDERED_RECORD_SUFFIX_RE.sub("", rendered_id) not in metadata_ids
    )
    if missing_ids:
        preview = ", ".join(missing_ids[:5])
        raise ValueError(
            f"{example.id} source SVG contains {len(missing_ids)} feature ID(s) "
            f"without session metadata: {preview}"
        )

    incomplete_ids: list[str] = []
    for feature in (features if isinstance(features, list) else ()):
        if not isinstance(feature, dict):
            continue
        feature_id = str(feature.get("svg_id") or "").strip()
        if not feature_id:
            continue
        complete = (
            bool(str(feature.get("record_id") or "").strip())
            and bool(str(feature.get("type") or "").strip())
            and isinstance(feature.get("start"), int)
            and isinstance(feature.get("end"), int)
            and isinstance(feature.get("location_parts"), list)
            and bool(feature["location_parts"])
            and isinstance(feature.get("qualifiers"), dict)
            and "nucleotide_sequence" in feature
            and "amino_acid_sequence" in feature
        )
        if not complete:
            incomplete_ids.append(feature_id)
    if incomplete_ids:
        preview = ", ".join(incomplete_ids[:5])
        raise ValueError(
            f"{example.id} session contains {len(incomplete_ids)} feature metadata "
            f"record(s) without popup details: {preview}"
        )


def _metadata_record_index(value: object) -> int | None:
    try:
        return int(value) if value is not None and value != "" else None
    except (TypeError, ValueError):
        return None


def _metadata_stable_feature_id(value: dict[str, Any]) -> str:
    stable_id = str(
        value.get("stable_feature_svg_id")
        or value.get("stableFeatureSvgId")
        or value.get("stable_feature_id")
        or value.get("stable_svg_id")
        or value.get("feature_svg_id")
        or value.get("featureSvgId")
        or value.get("svg_id")
        or ""
    ).strip()
    return _RENDERED_RECORD_SUFFIX_RE.sub("", stable_id)


def _validate_interactive_orthogroup_payload(
    example: GallerySessionExample,
    payload: dict[str, Any],
) -> None:
    if payload.get("schema") in INTERACTIVE_CATALOG_SCHEMAS:
        items = payload.get("items")
        if not isinstance(items, list) or len(items) != 1 or not isinstance(
            items[0], dict
        ):
            raise ValueError(
                f"{example.id} interactive metadata must contain one catalog item"
            )
        payload = items[0]
    if "biologicalFeatures" in payload:
        catalog_item = payload
        canonical_sources = canonical_catalog_sequence_sources(
            _catalog_sequence_sources(catalog_item)
        )
        if any(source is None for source in canonical_sources):
            raise ValueError(
                f"{example.id} interactive metadata contains an invalid "
                "nucleotide sequence source"
            )
        biological_features = [
            feature
            for feature in payload.get("biologicalFeatures", [])
            if isinstance(feature, dict)
        ]
        biological_by_key = {
            (
                str(feature.get("recordKey") or "").strip(),
                str(feature.get("biologicalFeatureId") or "").strip(),
            ): feature
            for feature in biological_features
        }
        rendered_features = [
            feature
            for feature in payload.get("features", [])
            if isinstance(feature, dict)
        ]
        rendered_by_id = {
            str(feature.get("svgId") or "").strip(): feature
            for feature in rendered_features
            if str(feature.get("svgId") or "").strip()
        }
        groups = [
            group
            for group in payload.get("orthogroups", [])
            if isinstance(group, dict)
        ]
        problems: list[str] = []
        for svg_id, rendered in rendered_by_id.items():
            key = (
                str(rendered.get("recordKey") or "").strip(),
                str(rendered.get("biologicalFeatureId") or "").strip(),
            )
            if key not in biological_by_key:
                problems.append(f"rendered feature {svg_id} is unresolved")
        for group in groups:
            group_id = str(
                group.get("id")
                or group.get("orthogroupId")
                or group.get("orthogroup_id")
                or ""
            ).strip()
            members = group.get("members")
            members = (
                [member for member in members if isinstance(member, dict)]
                if isinstance(members, list)
                else []
            )
            if not members:
                problems.append(f"{group_id or '<unnamed>'}: no members")
                continue
            declared_count = group.get(
                "member_count",
                group.get("memberCount"),
            )
            if (
                isinstance(declared_count, int)
                and declared_count != len(members)
            ):
                problems.append(
                    f"{group_id}: declares {declared_count} members, "
                    f"contains {len(members)}"
                )
            for member in members:
                key = (
                    str(member.get("recordKey") or "").strip(),
                    str(member.get("biologicalFeatureId") or "").strip(),
                )
                feature = biological_by_key.get(key)
                if feature is None:
                    problems.append(
                        f"{group_id}: unresolved member {key[1] or '<empty>'}"
                    )
                    continue
                sequence = _catalog_nucleotide_sequence(
                    feature,
                    catalog_item,
                    canonical_sources=canonical_sources,
                )
                if not sequence:
                    problems.append(
                        f"{group_id}: member {key[1]} has no nucleotide sequence"
                    )
        if problems:
            preview = "; ".join(problems[:5])
            raise ValueError(
                f"{example.id} interactive orthogroup metadata is inconsistent "
                f"({len(problems)} problem(s)): {preview}"
            )
        return

    features = [item for item in payload.get("features", []) if isinstance(item, dict)]
    biological_features = [
        item for item in payload.get("biological_features", []) if isinstance(item, dict)
    ]
    if not biological_features:
        biological_features = features
    features_by_group: dict[str, list[dict[str, Any]]] = {}
    for feature in biological_features:
        group_id = str(feature.get("orthogroup_id") or "").strip()
        if group_id:
            features_by_group.setdefault(group_id, []).append(feature)
    groups = [item for item in payload.get("orthogroups", []) if isinstance(item, dict)]
    groups_by_id = {str(group.get("id") or "").strip(): group for group in groups}
    if not groups_by_id and not features_by_group:
        return
    missing_groups = sorted(features_by_group.keys() - groups_by_id.keys())
    if missing_groups:
        preview = ", ".join(missing_groups[:5])
        raise ValueError(
            f"{example.id} interactive metadata is missing {len(missing_groups)} "
            f"orthogroup(s) referenced by features: {preview}"
        )

    rendered_features_by_id = {
        str(feature.get("svg_id") or "").strip(): feature
        for feature in features
        if str(feature.get("svg_id") or "").strip()
    }
    biological_features_by_key: dict[tuple[int | None, str], dict[str, Any]] = {}
    biological_features_by_stable_id: dict[str, list[dict[str, Any]]] = {}
    for feature in biological_features:
        stable_id = _metadata_stable_feature_id(feature)
        if not stable_id:
            continue
        record_index = _metadata_record_index(
            feature.get("record_idx", feature.get("record_index", feature.get("recordIndex")))
        )
        biological_features_by_key[(record_index, stable_id)] = feature
        biological_features_by_stable_id.setdefault(stable_id, []).append(feature)

    def feature_for_member(member: dict[str, Any]) -> dict[str, Any] | None:
        stable_id = _metadata_stable_feature_id(member)
        record_index = _metadata_record_index(
            member.get("record_index", member.get("recordIndex"))
        )
        exact = biological_features_by_key.get((record_index, stable_id))
        if exact is not None:
            return exact
        candidates = biological_features_by_stable_id.get(stable_id, [])
        return candidates[0] if len(candidates) == 1 else None

    problems: list[str] = []
    for group_id, group in sorted(groups_by_id.items()):
        assigned_features = features_by_group.get(group_id, [])
        members = group.get("members")
        members = [item for item in members if isinstance(item, dict)] if isinstance(members, list) else []
        if not members:
            problems.append(f"{group_id}: no members")
            continue
        member_keys: set[tuple[int | None, str]] = set()
        for member in members:
            stable_id = _metadata_stable_feature_id(member)
            record_index = _metadata_record_index(
                member.get("record_index", member.get("recordIndex"))
            )
            member_keys.add((record_index, stable_id))
            feature = feature_for_member(member)
            if feature is None:
                problems.append(f"{group_id}: unresolved member {stable_id or '<empty>'}")
                continue
            if not str(feature.get("nucleotide_sequence") or "").strip():
                problems.append(f"{group_id}: member {stable_id} has no nucleotide sequence")
            rendered_id = str(
                member.get("rendered_feature_svg_id")
                or member.get("renderedFeatureSvgId")
                or ""
            ).strip()
            if rendered_id and rendered_id not in rendered_features_by_id:
                problems.append(
                    f"{group_id}: rendered member {stable_id} points to missing {rendered_id}"
                )
        for feature in assigned_features:
            stable_id = _metadata_stable_feature_id(feature)
            record_index = _metadata_record_index(
                feature.get("record_idx", feature.get("record_index", feature.get("recordIndex")))
            )
            if (record_index, stable_id) not in member_keys:
                problems.append(
                    f"{group_id}: assigned feature {stable_id or '<empty>'} is not a member"
                )

    if problems:
        preview = "; ".join(problems[:5])
        raise ValueError(
            f"{example.id} interactive orthogroup metadata is inconsistent "
            f"({len(problems)} problem(s)): {preview}"
        )


def _validate_session_interactive_orthogroups(
    example: GallerySessionExample,
    session: dict[str, Any],
) -> None:
    catalog = _session_feature_catalog(session)
    if catalog is not None:
        for item in catalog["items"]:
            if not isinstance(item, dict):
                raise ValueError(
                    f"{example.id} session contains an invalid catalog item"
                )
            # Only orthogroup members are checked for their sequences, which
            # the stored catalog does not hold (D5).
            _validate_interactive_orthogroup_payload(
                example,
                _embedded_catalog_item(session, item) if item.get("orthogroups") else item,
            )
        return
    context = _session_interactive_context(session)
    _validate_interactive_orthogroup_payload(
        example,
        {
            "features": list(context.features),
            "biological_features": list(context.biological_features),
            "orthogroups": list(context.orthogroups),
        },
    )


def _validate_gallery_svg_orthogroups(
    example: GallerySessionExample,
    output: str,
) -> None:
    root = ET.fromstring(output)
    metadata = next(
        (
            element
            for element in root.iter()
            if element.get("id") == "gbdraw-interactive-feature-metadata"
        ),
        None,
    )
    if metadata is None:
        raise ValueError(f"Interactive metadata is missing from {example.id}")
    payload = json.loads(_decoded_metadata_bytes(metadata).decode("utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"Interactive metadata is invalid in {example.id}")
    _validate_interactive_orthogroup_payload(example, payload)


def _decoded_metadata_bytes(metadata: ET.Element) -> bytes:
    text = metadata.text or "{}"
    if metadata.get("data-encoding") != "gzip-base64":
        return text.encode("utf-8")
    try:
        return gzip.decompress(base64.b64decode("".join(text.split())))
    except (OSError, ValueError) as exc:
        raise ValueError("Interactive metadata is not valid gzip-base64.") from exc


def _interactive_svg_measurements(output: str) -> dict[str, int]:
    root = ET.fromstring(output)
    metadata = next(
        (
            element
            for element in root.iter()
            if element.get("id") == "gbdraw-interactive-feature-metadata"
        ),
        None,
    )
    if metadata is None:
        raise ValueError("Interactive SVG metadata is missing.")
    decoded = _decoded_metadata_bytes(metadata)
    payload = json.loads(decoded.decode("utf-8"))
    items = (
        payload.get("items", [])
        if isinstance(payload, dict)
        and payload.get("schema") in INTERACTIVE_CATALOG_SCHEMAS
        else []
    )
    if not isinstance(items, list):
        items = []
    stored_metadata = (
        base64.b64decode("".join((metadata.text or "").split()))
        if metadata.get("data-encoding") == "gzip-base64"
        else (metadata.text or "").encode("utf-8")
    )
    return {
        "totalInteractiveSvgBytes": len(output.encode("utf-8")),
        "compressedMetadataBytes": len(stored_metadata),
        "decodedMetadataBytes": len(decoded),
        "renderedFeatureCount": sum(
            len(item.get("features", []))
            for item in items
            if isinstance(item, dict)
            and isinstance(item.get("features"), list)
        ),
        "biologicalFeatureCount": sum(
            len(item.get("biologicalFeatures", []))
            for item in items
            if isinstance(item, dict)
            and isinstance(item.get("biologicalFeatures"), list)
        ),
    }


def _format_artifact_measurements(measurements: dict[str, int]) -> str:
    return ", ".join(
        f"{key}={value}" for key, value in measurements.items()
    )


def _validate_interactive_svg_size(
    example: GallerySessionExample,
    output: str,
) -> dict[str, int]:
    measurements = _interactive_svg_measurements(output)
    if measurements["totalInteractiveSvgBytes"] >= INTERACTIVE_SVG_HARD_LIMIT:
        raise ValueError(
            f"{example.id} interactive SVG exceeds the "
            f"{INTERACTIVE_SVG_HARD_LIMIT}-byte limit "
            f"({_format_artifact_measurements(measurements)})"
        )
    if measurements["decodedMetadataBytes"] > DECODED_METADATA_HARD_LIMIT:
        raise ValueError(
            f"{example.id} decoded metadata exceeds the "
            f"{DECODED_METADATA_HARD_LIMIT}-byte limit "
            f"({_format_artifact_measurements(measurements)})"
        )
    return measurements


def _read_or_create_source_svg(
    example: GallerySessionExample,
    session: dict[str, Any],
    *,
    refresh_from_session: bool = False,
) -> str:
    existing_source = (
        example.source_svg_path.read_text(encoding="utf-8")
        if example.source_svg_path.exists()
        else None
    )
    if refresh_from_session and example.sync_result_svg:
        source = _session_result_svg(session, example)
    elif existing_source is not None:
        source = existing_source
    else:
        source = _session_result_svg(session, example)
    migrated = _migrate_legacy_multipart_feature_ids(source, session)
    _validate_source_feature_ids(example, session, migrated)
    if migrated != existing_source:
        test_data.replace_file(example.source_svg_path, migrated.encode("utf-8"))
    return migrated


def _write_gallery_svg(
    example: GallerySessionExample,
    session: dict[str, Any],
    source: str,
) -> None:
    result_index, result = _session_result(session, example)
    result_name = str(result.get("name") or "")
    catalog = _session_feature_catalog(session)
    embedded = (
        None
        if catalog is None
        else _session_embedded_catalog_item(
            session,
            result_index=result_index,
            result_name=result_name,
        )
    )
    output = enrich_svg(
        source,
        context=(
            None
            if catalog is not None
            else _session_interactive_context(
                session,
                result_index=result_index,
                result_name=result_name,
            )
        ),
        result_index=result_index,
        result_name=result_name,
        feature_catalog=(
            None
            if embedded is None
            else {"schema": INTERACTIVE_EMBED_SCHEMA, "items": [embedded]}
        ),
    )
    _validate_gallery_svg_orthogroups(example, output)
    if example.compressed_metadata:
        root = ET.fromstring(output)
        metadata = next(
            (
                element
                for element in root.iter()
                if element.get("id") == "gbdraw-interactive-feature-metadata"
            ),
            None,
        )
        if metadata is None:
            raise ValueError(f"Interactive metadata is missing from {example.id}")
        compressed = gzip.compress(
            (metadata.text or "{}").encode("utf-8"),
            compresslevel=9,
            mtime=0,
        )
        metadata.set("data-encoding", "gzip-base64")
        metadata.text = base64.b64encode(compressed).decode("ascii")
        output = ET.tostring(root, encoding="unicode")
    measurements = _validate_interactive_svg_size(example, output)
    if example.compressed_metadata:
        print(
            f"Gallery artifact metrics [{example.id}]: "
            f"{_format_artifact_measurements(measurements)}"
        )
    test_data.replace_file(example.gallery_svg_path, output.encode("utf-8"))


def _sync_session_result_svg(
    example: GallerySessionExample,
    session: dict[str, Any],
    source: str,
) -> None:
    results = session.get("results")
    if not isinstance(results, list) or not results or not isinstance(results[0], dict):
        return
    result = results[0]
    old_result_name = str(result.get("name") or "")
    changed = False
    if result.get("name") != example.id:
        result["name"] = example.id
        changed = True
    if result.get("content") != source:
        result["content"] = source
        changed = True
    if session.get("title") != example.id:
        session["title"] = example.id
        changed = True
    run_metadata = session.get("runMetadata")
    geometry = (
        run_metadata.get("trackSlotGeometry")
        if isinstance(run_metadata, dict)
        else None
    )
    geometry_records = geometry.get("records") if isinstance(geometry, dict) else None
    if isinstance(geometry_records, list):
        for record in geometry_records:
            if (
                isinstance(record, dict)
                and record.get("resultIndex") == 0
                and record.get("resultName") != example.id
            ):
                record["resultName"] = example.id
                changed = True
    catalog = _session_feature_catalog(session)
    if catalog is not None:
        for item in catalog["items"]:
            if (
                isinstance(item, dict)
                and item.get("resultIndex") == 0
                and str(item.get("resultName") or "") == old_result_name
                and item.get("resultName") != example.id
            ):
                item["resultName"] = example.id
                changed = True
    if changed:
        from tools.refresh_gallery_sessions import (
            _gallery_document,
            _gallery_view,
            _read_session_file,
            _write_session_file,
        )

        document = _read_session_file(example.session_path)
        _write_session_file(
            example.session_path,
            _gallery_document(document, session, _gallery_view(document)[1]),
        )


def _remove_stale_assets() -> None:
    expected_svgs = {f"{example.id}.svg" for example in EXAMPLES}
    expected_thumbnails = {f"{example.id}.webp" for example in EXAMPLES}
    expected_previews = {f"{example.id}.png" for example in EXAMPLES}

    for path in EXAMPLE_ROOT.glob("*.svg"):
        if path.name not in expected_svgs:
            path.unlink()
    for path in SOURCE_ROOT.glob("*.svg"):
        if path.name not in expected_svgs:
            path.unlink()
    for path in THUMBNAIL_ROOT.glob("*.webp"):
        if path.name not in expected_thumbnails:
            path.unlink()
    for path in PREVIEW_ROOT.glob("*.png"):
        if path.name not in expected_previews:
            path.unlink()


def _render_figure(
    example: GallerySessionExample,
    width: int,
    cairosvg_module: ModuleType,
) -> Image.Image:
    """The example's source SVG on white, ``width`` pixels wide."""

    source_path = example.source_svg_path if example.source_svg_path.exists() else example.output_svg_path
    png_bytes = convert_svg_with_cairosvg(
        source_path.read_bytes(),
        "png",
        cairosvg_module=cairosvg_module,
        url=str(source_path),
        output_width=width,
        background_color="white",
    )
    image_rgba = Image.open(io.BytesIO(png_bytes)).convert("RGBA")
    white = Image.new("RGBA", image_rgba.size, "#ffffff")
    white.alpha_composite(image_rgba)
    return white.convert("RGB")


def _write_preview(example: GallerySessionExample) -> None:
    image = _render_figure(example, PREVIEW_WIDTH, get_cairosvg())
    # 256 colours keep the file, which git holds, under half the size; on the
    # ten examples no channel moves by more than 10 of 255.
    image.quantize(
        colors=256,
        method=Image.Quantize.MAXCOVERAGE,
        dither=Image.Dither.NONE,
    ).save(example.preview_path, "PNG", optimize=True)


def _render_thumbnail(
    example: GallerySessionExample,
    *,
    allow_placeholder: bool = True,
) -> None:
    cairosvg_module = get_cairosvg()
    try:
        image = _render_figure(example, 720, cairosvg_module)
        image.thumbnail((640, 360), Image.Resampling.LANCZOS)
        thumbnail = Image.new("RGB", (640, 360), "#ffffff")
        left = (640 - image.width) // 2
        top = (360 - image.height) // 2
        thumbnail.paste(image, (left, top))
    except Exception:
        if not allow_placeholder:
            raise
        thumbnail = Image.new("RGB", (640, 360), "#ffffff")
        draw = ImageDraw.Draw(thumbnail)
        draw.rectangle((24, 28, 616, 332), outline="#b9c7ca", width=2)
        draw.text((40, 44), example.title, fill="#17202a", font=ImageFont.load_default())
        draw.text((40, 78), ", ".join(example.tags), fill="#1d6f7a", font=ImageFont.load_default())
    thumbnail.save(example.thumbnail_path, "WEBP", quality=82, method=6)


def _validate_source_assets(example: GallerySessionExample) -> None:
    missing = [
        str(path.relative_to(REPO_ROOT))
        for path in (
            example.session_path,
            example.output_svg_path,
            example.source_svg_path,
            GALLERY_ROOT / "tutorials" / f"{example.id}.json",
        )
        if not path.exists()
    ]
    if missing:
        raise FileNotFoundError(f"Missing gallery source asset(s): {', '.join(missing)}")


def prepare_gallery_assets(*, refresh_sources: bool = False) -> list[dict[str, object]]:
    for example in EXAMPLES:
        _validate_session_interactive_orthogroups(
            example,
            _load_session(example)[0],
        )

    EXAMPLE_ROOT.mkdir(parents=True, exist_ok=True)
    SESSION_ROOT.mkdir(parents=True, exist_ok=True)
    SOURCE_ROOT.mkdir(parents=True, exist_ok=True)
    THUMBNAIL_ROOT.mkdir(parents=True, exist_ok=True)
    PREVIEW_ROOT.mkdir(parents=True, exist_ok=True)
    _remove_stale_assets()

    payload: list[dict[str, object]] = []
    for example in EXAMPLES:
        session, drawing = _load_session(example)
        source = _read_or_create_source_svg(
            example,
            session,
            refresh_from_session=refresh_sources,
        )
        if example.sync_result_svg:
            _sync_session_result_svg(example, session, source)
        _write_gallery_svg(example, session, source)
        _validate_source_assets(example)
        _render_thumbnail(example, allow_placeholder=not refresh_sources)
        _write_preview(example)

        entry = {
            "id": example.id,
            "title": example.title,
            "tags": list(example.tags),
            "svg": example.gallery_svg_ref,
            "svgType": "interactive",
            "session": example.session_ref,
            "thumbnail": example.thumbnail_ref,
            "sourceSession": str(example.session_path.relative_to(REPO_ROOT)),
            "sourceOutput": str(example.output_svg_path.relative_to(REPO_ROOT)),
            "sourceFigure": str(example.source_svg_path.relative_to(REPO_ROOT)),
            "sourceNote": example.source_note,
            "featureSources": _session_feature_sources(session),
            "fileSizeLabel": _format_size(example.gallery_svg_path.stat().st_size),
            "command": _example_command(example, session, drawing),
            "commandKind": "runnable",
            "commandNote": example.command_note,
            "description": example.description,
            "workflow": example.workflow,
            "inputSummary": example.input_summary,
            "displayOrder": example.display_order,
            # tools/hosted_pages/gallery.py reads every entry as interactive, runnable and with a tutorial.
            "tutorial": f"./tutorials/{example.id}.json",
            "tutorialStatus": "ready",
        }
        payload.append(entry)
        del session, source

    payload.sort(key=lambda entry: int(entry["displayOrder"]))

    (GALLERY_ROOT / "examples.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Regenerate interactive Gallery SVGs, thumbnails, previews, and examples.json "
            "from the bundled current-version sessions."
        )
    )
    parser.parse_args(argv)
    with regenerating_gallery_outputs():
        payload = prepare_gallery_assets()
    print(f"Prepared {len(payload)} interactive gallery examples in {GALLERY_ROOT.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

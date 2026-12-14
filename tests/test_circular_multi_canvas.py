from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from svgwrite import Drawing

import gbdraw.circular as circular_cli_module
import gbdraw.api.diagram as diagram_api_module
import gbdraw.api.request_render as request_render_module
import gbdraw.render.groups.circular.ticks as circular_ticks_group_module
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import assemble_circular_diagram_from_records
from gbdraw.config.models import GbdrawConfig
from gbdraw.config.toml import load_config_toml
from gbdraw.api.options import CircularDiagramOptions, CircularOutputOptions
from gbdraw.api.requests import CircularDiagramRequest, RecordPresentation
from gbdraw.auto_sizes import determine_length_parameter
from gbdraw.configurators.bundle import DiagramConfigurators
from gbdraw.configurators.legend import LegendMeasurement
from gbdraw.core.text import drawn_text_box
from gbdraw.diagrams.circular.assemble import CircularAssemblyResult, circular_track_slot_geometry
from gbdraw.diagrams.circular.parts import CircularRecordData
from gbdraw.exceptions import ValidationError
from gbdraw.features.placement import ResolvedRecordFeatureInputs
from gbdraw.features.colors import compute_feature_hash
from gbdraw.layout.composition import (
    DEFAULT_COMPOSITION_SPACING,
    CompositionPlacement,
    CompositionPlan,
)
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.layout.spatial import Aabb
from gbdraw.render.group_content import GroupContent, GroupKey, GroupKind, place_content
from gbdraw.svg.circular_ticks import get_circular_tick_path_ratio_bounds
from gbdraw.tracks import CircularTrackSlot
from tests.utils.svg_compare import PATH_ROUNDING
from gbdraw.api.assembly_inputs import CircularAssemblyInputs
from gbdraw.api.options import CircularMultiRecordOptions, LinearMultiRecordOptions


def _build_record(record_id: str, feature_start: int, length: int = 1200) -> SeqRecord:
    record = SeqRecord(Seq("A" * length), id=record_id)
    record.features = [
        SeqFeature(
            FeatureLocation(feature_start, feature_start + 120, strand=1),
            type="CDS",
            qualifiers={"product": [f"protein_{record_id}"]},
        )
    ]
    return record


def _build_distinct_circular_style_config_dict() -> dict[str, Any]:
    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict["canvas"]["circular"]["track_ratio_factors"]["short"][0] = 0.77
    config_dict["canvas"]["circular"]["track_ratio_factors"]["long"][0] = 0.33
    config_dict["canvas"]["circular"]["track_ratio_factors"]["short"][1] = 0.91
    config_dict["canvas"]["circular"]["track_ratio_factors"]["long"][1] = 0.41
    config_dict["canvas"]["circular"]["track_ratio_factors"]["short"][2] = 0.81
    config_dict["canvas"]["circular"]["track_ratio_factors"]["long"][2] = 0.31
    for track_type in ("tuckin", "middle", "spreadout"):
        config_dict["canvas"]["circular"]["track_dict"]["short"][track_type]["2"] = 0.24
        config_dict["canvas"]["circular"]["track_dict"]["short"][track_type]["3"] = 0.19
        config_dict["canvas"]["circular"]["track_dict"]["long"][track_type]["2"] = 0.74
        config_dict["canvas"]["circular"]["track_dict"]["long"][track_type]["3"] = 0.59
    config_dict["objects"]["features"]["block_stroke_width"]["short"] = 9.0
    config_dict["objects"]["features"]["block_stroke_width"]["long"] = 1.0
    config_dict["objects"]["features"]["line_stroke_width"]["short"] = 8.0
    config_dict["objects"]["features"]["line_stroke_width"]["long"] = 2.0
    config_dict["objects"]["axis"]["circular"]["stroke_width"]["short"] = 7.0
    config_dict["objects"]["axis"]["circular"]["stroke_width"]["long"] = 3.0
    config_dict["labels"]["font_size"]["short"] = 17.0
    config_dict["labels"]["font_size"]["long"] = 9.0
    return config_dict


def _build_record_with_source(
    record_id: str,
    *,
    organism: str,
    strain: str,
    feature_start: int = 30,
    length: int = 1200,
    chromosome: str | None = None,
    plasmid: str | None = None,
) -> SeqRecord:
    source_qualifiers: dict[str, list[str]] = {
        "organism": [organism],
        "strain": [strain],
    }
    if chromosome:
        source_qualifiers["chromosome"] = [chromosome]
    if plasmid:
        source_qualifiers["plasmid"] = [plasmid]

    record = SeqRecord(Seq("A" * length), id=record_id)
    record.features = [
        SeqFeature(
            FeatureLocation(0, length, strand=1),
            type="source",
            qualifiers=source_qualifiers,
        ),
        SeqFeature(
            FeatureLocation(feature_start, feature_start + 120, strand=1),
            type="CDS",
            qualifiers={"product": [f"protein_{record_id}"]},
        ),
    ]
    return record


def _build_dense_record_with_source(
    record_id: str,
    *,
    organism: str,
    strain: str,
    length: int = 2400,
) -> SeqRecord:
    record = SeqRecord(Seq("A" * length), id=record_id)
    record.features = [
        SeqFeature(
            FeatureLocation(0, length, strand=1),
            type="source",
            qualifiers={
                "organism": [organism],
                "strain": [strain],
            },
        ),
        SeqFeature(
            FeatureLocation(120, 320, strand=1),
            type="CDS",
            qualifiers={"product": [f"protein_{record_id}_a"]},
        ),
        SeqFeature(
            FeatureLocation(780, 930, strand=-1),
            type="CDS",
            qualifiers={"product": [f"protein_{record_id}_b"]},
        ),
        SeqFeature(
            FeatureLocation(1180, 1320, strand=1),
            type="tRNA",
            qualifiers={"product": [f"trna_{record_id}"]},
        ),
        SeqFeature(
            FeatureLocation(1710, 1960, strand=-1),
            type="rRNA",
            qualifiers={"product": [f"rrna_{record_id}"]},
        ),
    ]
    return record


def _build_multi_feature_record_with_source(
    record_id: str,
    *,
    organism: str,
    strain: str,
    length: int = 2600,
) -> SeqRecord:
    record = SeqRecord(Seq("A" * length), id=record_id)
    record.features = [
        SeqFeature(
            FeatureLocation(0, length, strand=1),
            type="source",
            qualifiers={
                "organism": [organism],
                "strain": [strain],
            },
        ),
        SeqFeature(
            FeatureLocation(80, 260, strand=1),
            type="CDS",
            qualifiers={"product": [f"cds_{record_id}"]},
        ),
        SeqFeature(
            FeatureLocation(340, 480, strand=1),
            type="tRNA",
            qualifiers={"product": [f"trna_{record_id}"]},
        ),
        SeqFeature(
            FeatureLocation(560, 760, strand=1),
            type="rRNA",
            qualifiers={"product": [f"rrna_{record_id}"]},
        ),
        SeqFeature(
            FeatureLocation(840, 980, strand=-1),
            type="tmRNA",
            qualifiers={"product": [f"tmrna_{record_id}"]},
        ),
        SeqFeature(
            FeatureLocation(1060, 1180, strand=1),
            type="ncRNA",
            qualifiers={"product": [f"ncrna_{record_id}"]},
        ),
        SeqFeature(
            FeatureLocation(1260, 1410, strand=-1),
            type="misc_RNA",
            qualifiers={"product": [f"misc_{record_id}"]},
        ),
        SeqFeature(
            FeatureLocation(1490, 1670, strand=1),
            type="repeat_region",
            qualifiers={"rpt_type": [f"repeat_{record_id}"]},
        ),
    ]
    return record


def _extract_group_texts(root: ET.Element, group_id: str) -> list[str]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    return [
        "".join(text.itertext()).strip()
        for text in group.findall("./svg:text", ns)
        if "".join(text.itertext()).strip()
    ]


def _extract_group_font_sizes(root: ET.Element, group_id: str) -> list[float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    sizes: list[float] = []
    for text in group.findall("./svg:text", ns):
        if not "".join(text.itertext()).strip():
            continue
        font_size = text.attrib.get("font-size")
        assert font_size is not None
        sizes.append(float(font_size))
    return sizes


def _extract_label_font_sizes_by_text(root: ET.Element, label_texts: set[str]) -> dict[str, float]:
    sizes: dict[str, float] = {}
    for element in root.iter():
        tag = str(element.tag).rsplit("}", 1)[-1]
        if tag not in {"text", "textPath"}:
            continue
        text = "".join(element.itertext()).strip()
        if text not in label_texts:
            continue
        font_size = element.attrib.get("font-size")
        if font_size is None:
            continue
        sizes[text] = float(str(font_size).replace("px", "").replace("pt", ""))
    return sizes


def _extract_group_font_weights(root: ET.Element, group_id: str) -> list[str]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    weights: list[str] = []
    for text in group.findall("./svg:text", ns):
        if not "".join(text.itertext()).strip():
            continue
        weights.append(text.attrib.get("font-weight", "normal"))
    return weights


def _extract_group_italic_tspan_texts(root: ET.Element, group_id: str) -> list[str]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    return [
        "".join(tspan.itertext()).strip()
        for tspan in group.findall(".//svg:tspan[@font-style='italic']", ns)
        if "".join(tspan.itertext()).strip()
    ]


def _extract_group_translate_y(root: ET.Element, group_id: str) -> float:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    return _parse_translate(group.attrib.get("transform", ""))[1]


def _extract_group_translate_xy(root: ET.Element, group_id: str) -> tuple[float, float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    return _parse_translate(group.attrib.get("transform", ""))


def _extract_viewbox_height(root: ET.Element) -> float:
    view_box = root.attrib.get("viewBox", "")
    parts = [float(part) for part in view_box.split()]
    assert len(parts) == 4
    return parts[3]


def _extract_viewbox_width(root: ET.Element) -> float:
    view_box = root.attrib.get("viewBox", "")
    parts = [float(part) for part in view_box.split()]
    assert len(parts) == 4
    return parts[2]


def _with_mock_circular_result(
    canvas: Drawing,
    *,
    content_bounds: Aabb | None = None,
) -> Drawing:
    """Attach the same authoritative result contract as real record assembly."""
    width = float(str(canvas.attribs.get("width", "0")).removesuffix("px"))
    height = float(str(canvas.attribs.get("height", "0")).removesuffix("px"))
    resolved_bounds = (
        content_bounds
        if content_bounds is not None
        else Aabb(0.0, 0.0, width, height)
    )
    composition_plan = CompositionPlan(
        canvas_bounds=Aabb(0.0, 0.0, width, height),
        view_box=(0.0, 0.0, width, height),
        primary_bounds=resolved_bounds,
        placements=(
            CompositionPlacement(
                role="primary",
                translation=(0.0, 0.0),
                final_bounds=resolved_bounds,
                local_bounds=resolved_bounds,
            ),
        ),
        spacing=DEFAULT_COMPOSITION_SPACING,
        content_bounds=Aabb(0.0, 0.0, width, height),
    )
    result = CircularAssemblyResult(
        drawing=canvas,
        legend_measurement=LegendMeasurement(
            font_family="sans-serif",
            font_weight="normal",
            font_size=0.0,
            color_rect_size=0.0,
            legend_width=0.0,
            legend_height=0.0,
            total_feature_legend_width=0.0,
            pairwise_legend_width=0.0,
            num_of_lines=0,
            num_of_columns=0,
            num_of_items_per_line=0,
            has_gradient=False,
            font_file="LiberationSans-Regular",
            wrap_width=0.0,
        ),
        legend_table={},
        source_content_bounds=resolved_bounds,
        content_bounds=resolved_bounds,
        overlay_obstacles=(),
        primary_targets=(),
        legend=None,
        title_target=None,
        track_slot_geometry=circular_track_slot_geometry([]),
        composition_plan=composition_plan,
    )
    setattr(canvas, "_gbdraw_circular_assembly_result", result)
    return canvas


def _build_mock_circular_subcanvas(width: float, height: float, inset: float) -> Drawing:
    canvas = Drawing(
        filename="mock.svg",
        size=(f"{width}px", f"{height}px"),
        viewBox=f"0 0 {width} {height}",
        debug=False,
    )
    # A record drawing holds placed contents only, as real record assembly does.
    axis = canvas.g(id="Axis")
    radius = max(1.0, (width * 0.5) - float(inset))
    axis.add(canvas.circle(center=(0, 0), r=radius, fill="none", stroke="gray"))
    axis_group = place_content(canvas, GroupContent.of(axis), GroupKey("record", GroupKind.AXIS_CIRCLE))
    axis_group.translate(width * 0.5, height * 0.5)
    canvas.add(axis_group)
    return _with_mock_circular_result(
        canvas,
        content_bounds=Aabb(
            (width * 0.5) - radius,
            (height * 0.5) - radius,
            (width * 0.5) + radius,
            (height * 0.5) + radius,
        ),
    )


def _extract_record_axis_outer_edges(root: ET.Element, record_index: int) -> tuple[float, float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    record_group = root.find(f".//svg:g[@id='record_{record_index}']", ns)
    assert record_group is not None
    record_x, _record_y = _parse_translate(record_group.attrib.get("transform", ""))

    axis_group = record_group.find(f"./svg:g[@id='Axis_{record_index}']", ns)
    assert axis_group is not None
    axis_x, _axis_y = _parse_translate(axis_group.attrib.get("transform", ""))

    circle = axis_group.find("./svg:circle", ns)
    assert circle is not None
    radius = float(circle.attrib.get("r", "0"))

    center_x = record_x + axis_x
    return center_x - radius, center_x + radius


def _extract_record_axis_vertical_edges(root: ET.Element, record_index: int) -> tuple[float, float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    record_group = root.find(f".//svg:g[@id='record_{record_index}']", ns)
    assert record_group is not None
    _record_x, record_y = _parse_translate(record_group.attrib.get("transform", ""))

    axis_group = record_group.find(f"./svg:g[@id='Axis_{record_index}']", ns)
    assert axis_group is not None
    _axis_x, axis_y = _parse_translate(axis_group.attrib.get("transform", ""))

    circle = axis_group.find("./svg:circle", ns)
    assert circle is not None
    radius = float(circle.attrib.get("r", "0"))

    center_y = record_y + axis_y
    return center_y - radius, center_y + radius


def _extract_record_axis_and_definition_center_y(
    root: ET.Element,
    *,
    record_index: int,
    record_id: str,
) -> tuple[float, float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    record_group = root.find(f".//svg:g[@id='record_{record_index}']", ns)
    assert record_group is not None
    _record_x, record_y = _parse_translate(record_group.attrib.get("transform", ""))

    axis_group = record_group.find(f"./svg:g[@id='Axis_{record_index}']", ns)
    assert axis_group is not None
    _axis_x, axis_y = _parse_translate(axis_group.attrib.get("transform", ""))
    axis_center_y = record_y + axis_y

    track_id = str(record_id).replace(" ", "_")
    definition_group = record_group.find(f"./svg:g[@id='{track_id}_definition']", ns)
    assert definition_group is not None
    _definition_x, definition_y = _parse_translate(definition_group.attrib.get("transform", ""))

    min_top = float("inf")
    max_bottom = float("-inf")
    for text in definition_group.findall("./svg:text", ns):
        y_raw = text.attrib.get("y", "0")
        font_size_raw = text.attrib.get("font-size", "0")
        y_val = float(str(y_raw).replace("px", ""))
        font_size = float(str(font_size_raw).replace("px", ""))
        min_top = min(min_top, y_val - (0.5 * font_size))
        max_bottom = max(max_bottom, y_val + (0.5 * font_size))

    assert min_top != float("inf")
    assert max_bottom != float("-inf")
    definition_center_y = record_y + definition_y + ((min_top + max_bottom) * 0.5)
    return axis_center_y, definition_center_y


def _extract_single_axis_and_definition_center_y(
    root: ET.Element,
    *,
    record_id: str,
) -> tuple[float, float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    axis_group = root.find(".//svg:g[@id='Axis']", ns)
    assert axis_group is not None
    _axis_x, axis_y = _parse_translate(axis_group.attrib.get("transform", ""))

    circle = axis_group.find("./svg:circle", ns)
    assert circle is not None
    _radius = float(circle.attrib.get("r", "0"))
    axis_center_y = axis_y

    track_id = str(record_id).replace(" ", "_")
    definition_group = root.find(f".//svg:g[@id='{track_id}_definition']", ns)
    assert definition_group is not None
    _definition_x, definition_y = _parse_translate(definition_group.attrib.get("transform", ""))

    min_top = float("inf")
    max_bottom = float("-inf")
    for text in definition_group.findall("./svg:text", ns):
        y_raw = text.attrib.get("y", "0")
        font_size_raw = text.attrib.get("font-size", "0")
        y_val = float(str(y_raw).replace("px", ""))
        font_size = float(str(font_size_raw).replace("px", ""))
        min_top = min(min_top, y_val - (0.5 * font_size))
        max_bottom = max(max_bottom, y_val + (0.5 * font_size))

    assert min_top != float("inf")
    assert max_bottom != float("-inf")
    definition_center_y = definition_y + ((min_top + max_bottom) * 0.5)
    return axis_center_y, definition_center_y


def _extract_legend_text_transforms(root: ET.Element) -> list[tuple[float, float, str]]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    legend = root.find(".//svg:g[@id='legend']", ns)
    assert legend is not None
    text_positions: list[tuple[float, float, str]] = []
    for text in legend.findall(".//svg:text", ns):
        content = "".join(text.itertext()).strip()
        if not content:
            continue
        transform = text.attrib.get("transform", "")
        match = re.search(
            r"translate\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)",
            transform,
        )
        assert match is not None
        text_positions.append((float(match.group(1)), float(match.group(2)), content))
    return text_positions


def _extract_horizontal_legend_row_centers(root: ET.Element) -> list[tuple[float, float]]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    legend = root.find(".//svg:g[@id='legend']", ns)
    assert legend is not None
    legend_x, _legend_y = _parse_translate(legend.attrib.get("transform", ""))

    row_bounds: dict[float, tuple[float, float]] = {}
    for entry in legend.findall("./svg:g[@data-legend-key]", ns):
        text = entry.find("./svg:text", ns)
        if text is None:
            continue

        rect: ET.Element | None = None
        for candidate in entry.findall("./svg:path", ns):
            fill = candidate.attrib.get("fill", "")
            if fill and fill != "none" and not fill.startswith("url("):
                rect = candidate
                break
        if rect is None:
            continue

        text_x, text_y = _parse_translate(text.attrib.get("transform", ""))
        rect_x, _rect_y = _parse_translate(rect.attrib.get("transform", ""))
        x_margin = text_x - rect_x

        caption = "".join(text.itertext()).strip()
        font_size = float(text.attrib.get("font-size", "0").replace("px", ""))
        font_family = text.attrib.get("font-family", "")
        text_width, _ = drawn_text_box(caption, font_family, font_size)

        entry_left = legend_x + rect_x
        entry_right = entry_left + float(text_width) + 2.0 * float(x_margin)
        row_key = round(text_y, 3)
        if row_key not in row_bounds:
            row_bounds[row_key] = (entry_left, entry_right)
        else:
            row_min, row_max = row_bounds[row_key]
            row_bounds[row_key] = (min(row_min, entry_left), max(row_max, entry_right))

    centers: list[tuple[float, float]] = []
    for row_key, (row_min, row_max) in row_bounds.items():
        centers.append((row_key, (row_min + row_max) * 0.5))
    centers.sort(key=lambda item: item[0])
    return centers


def _parse_translate(transform: str) -> tuple[float, float]:
    matches = re.findall(
        r"translate\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)",
        transform or "",
    )
    if not matches:
        return 0.0, 0.0
    return (
        sum(float(x_value) for x_value, _y_value in matches),
        sum(float(y_value) for _x_value, y_value in matches),
    )


def _composition_metadata(root: ET.Element) -> dict[str, Any]:
    return json.loads(root.attrib["data-gbdraw-composition"])


def _composition_item_bounds(
    metadata: dict[str, Any],
    role: str,
) -> tuple[float, float, float, float]:
    item = metadata[role]
    assert isinstance(item, dict)
    bounds = item.get("finalBounds", item.get("localBounds"))
    assert isinstance(bounds, dict)
    translation = item.get("automaticTranslation", [0.0, 0.0])
    x = float(bounds["x"])
    y = float(bounds["y"])
    if "localBounds" in item:
        x += float(translation[0])
        y += float(translation[1])
    return x, y, x + float(bounds["width"]), y + float(bounds["height"])


def _extract_legend_vertical_bounds(root: ET.Element) -> tuple[float, float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    legend = root.find(".//svg:g[@id='legend']", ns)
    assert legend is not None
    _, legend_y = _parse_translate(legend.attrib.get("transform", ""))

    min_y = float("inf")
    max_y = float("-inf")
    for path in legend.findall(".//svg:path", ns):
        _, path_y = _parse_translate(path.attrib.get("transform", ""))
        half_stroke = _path_half_stroke_width(path)
        d_attr = path.attrib.get("d", "")
        for match in re.finditer(
            r"[ML]\s*[-+0-9.eE]+\s*,\s*([-+0-9.eE]+)",
            d_attr,
        ):
            y_value = legend_y + path_y + float(match.group(1))
            min_y = min(min_y, y_value - half_stroke)
            max_y = max(max_y, y_value + half_stroke)

    assert min_y != float("inf")
    assert max_y != float("-inf")
    return min_y, max_y


def _extract_legend_horizontal_bounds(root: ET.Element) -> tuple[float, float]:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    legend = root.find(".//svg:g[@id='legend']", ns)
    assert legend is not None
    legend_x, _ = _parse_translate(legend.attrib.get("transform", ""))

    min_x = float("inf")
    max_x = float("-inf")
    for path in legend.findall(".//svg:path", ns):
        path_x, _ = _parse_translate(path.attrib.get("transform", ""))
        half_stroke = _path_half_stroke_width(path)
        d_attr = path.attrib.get("d", "")
        for match in re.finditer(
            r"[ML]\s*([-+0-9.eE]+)\s*,\s*[-+0-9.eE]+",
            d_attr,
        ):
            x_value = legend_x + path_x + float(match.group(1))
            min_x = min(min_x, x_value - half_stroke)
            max_x = max(max_x, x_value + half_stroke)

    assert min_x != float("inf")
    assert max_x != float("-inf")
    return min_x, max_x


def _path_half_stroke_width(path: ET.Element) -> float:
    stroke = str(path.attrib.get("stroke", "none")).strip().lower()
    if stroke == "none":
        return 0.0
    return 0.5 * float(path.attrib.get("stroke-width", "1"))


def _extract_definition_top_y(root: ET.Element, group_id: str) -> float:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    _, group_y = _parse_translate(group.attrib.get("transform", ""))

    min_top = float("inf")
    for text in group.findall("./svg:text", ns):
        y_raw = text.attrib.get("y", "0")
        font_size_raw = text.attrib.get("font-size", "0")
        y_val = float(str(y_raw).replace("px", ""))
        font_size = float(str(font_size_raw).replace("px", ""))
        top = group_y + y_val - (0.5 * font_size)
        min_top = min(min_top, top)

    assert min_top != float("inf")
    return min_top


def _extract_definition_bottom_y(root: ET.Element, group_id: str) -> float:
    ns = {"svg": "http://www.w3.org/2000/svg"}
    group = root.find(f".//svg:g[@id='{group_id}']", ns)
    assert group is not None
    _, group_y = _parse_translate(group.attrib.get("transform", ""))

    max_bottom = float("-inf")
    for text in group.findall("./svg:text", ns):
        y_raw = text.attrib.get("y", "0")
        font_size_raw = text.attrib.get("font-size", "0")
        y_val = float(str(y_raw).replace("px", ""))
        font_size = float(str(font_size_raw).replace("px", ""))
        bottom = group_y + y_val + (0.5 * font_size)
        max_bottom = max(max_bottom, bottom)

    assert max_bottom != float("-inf")
    return max_bottom


@pytest.mark.circular
def test_assemble_circular_diagram_from_records_shared_legend_and_unique_ids() -> None:
    records = [
        _build_record("rec_a", 30),
        _build_record("rec_b", 260),
    ]
    # GC and AT skews that vary between windows: a series flat in every window draws nothing and has no clip path.
    for record in records:
        record.seq = Seq("GGAC" * 150 + "CCTA" * 150)

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            selected_features_set=["CDS"],
            legend="right",
            cfg=apply_config_overrides(None, {"labels.circular.scope": "outer"}),
        ),
    )

    root = ET.fromstring(canvas.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}

    legends = root.findall(".//svg:g[@id='legend']", ns)
    assert len(legends) == 1

    expected_feature_ids = {
        compute_feature_hash(record.features[0], record_id=record.id) for record in records
    }
    rendered_feature_ids = {
        path.attrib["id"]
        for path in root.findall(".//svg:path[@id]", ns)
        if path.attrib.get("id", "").startswith("f")
    }
    assert expected_feature_ids.issubset(rendered_feature_ids)

    all_group_ids = [group.attrib.get("id", "") for group in root.findall(".//svg:g[@id]", ns)]

    axis_ids = [gid for gid in all_group_ids if gid.startswith("Axis_")]
    assert len(axis_ids) == len(records) == len(set(axis_ids))
    assert "Axis" not in all_group_ids
    # Each record's tick and GC content slot groups, found by their slot tags, have their own ids.
    for renderer in ("ticks", "dinucleotide_content"):
        ids = [
            group.attrib["id"]
            for group in root.findall(".//svg:g[@id]", ns)
            if group.attrib.get("data-gbdraw-slot-renderer") == renderer
        ]
        assert len(ids) == len(records) == len(set(ids))

    for record_index in range(len(records)):
        record_group = root.find(f".//svg:g[@id='record_{record_index}']", ns)
        assert record_group is not None
        record_label_ids = {
            group.attrib.get("id", "")
            for group in record_group.findall("./svg:g[@id]", ns)
            if group.attrib.get("id", "").startswith("label_")
        }
        assert any(
            group_id == "label_leaders"
            or group_id.startswith("label_leaders__record_")
            for group_id in record_label_ids
        )
        assert any(
            group_id == "label_text"
            or group_id.startswith("label_text__record_")
            for group_id in record_label_ids
        )

    # Each record's skew slot group, found by its slot tag (OV-3084).
    skew_ids = [
        group.attrib["id"]
        for group in root.findall(".//svg:g[@id]", ns)
        if group.attrib.get("data-gbdraw-slot-renderer") == "dinucleotide_skew"
    ]
    assert len(skew_ids) == len(records)
    assert len(skew_ids) == len(set(skew_ids))

    skew_clip_ids: list[str] = []
    for skew_id in skew_ids:
        skew_group = root.find(f".//svg:g[@id='{skew_id}']", ns)
        assert skew_group is not None

        local_clip_paths = skew_group.findall("./svg:clipPath[@id]", ns)
        assert len(local_clip_paths) == 1
        clip_id = local_clip_paths[0].attrib["id"]
        skew_clip_ids.append(clip_id)

        low_paths = [
            path
            for path in skew_group.findall("./svg:path", ns)
            if path.attrib.get("clip-path")
        ]
        assert len(low_paths) == 1
        assert low_paths[0].attrib.get("clip-path") == f"url(#{clip_id})"

    assert len(skew_clip_ids) == len(set(skew_clip_ids))


@pytest.mark.circular
def test_assemble_circular_diagram_from_records_default_auto_scaling(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("max_len", 30, length=1000),
        _build_record("mid_len", 60, length=640),
    ]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        cfg = inputs.cfg
        radius = float(cfg.canvas.circular.radius)
        width = float(cfg.canvas.circular.width.without_labels)
        height = float(cfg.canvas.circular.height)
        captured_radii.append(radius)
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )

    assert len(captured_radii) == 2
    assert captured_radii[0] > captured_radii[1]
    assert captured_radii[1] / captured_radii[0] == pytest.approx(0.8, rel=1e-6)


@pytest.mark.circular
def test_multi_record_mixed_lengths_harmonize_short_feature_axis_style_to_long(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("long_len", 30, length=120_000),
        _build_record("short_len", 60, length=20_000),
    ]
    config_dict = _build_distinct_circular_style_config_dict()
    captured_styles: dict[str, dict[str, float]] = {}

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        cfg = inputs.cfg
        threshold = int(cfg.labels.length_threshold.circular)
        length_param = "short" if len(gb_record.seq) < threshold else "long"
        track_type = str(cfg.canvas.circular.track_type)
        captured_styles[gb_record.id] = {
            "feature_ratio_factor": float(cfg.canvas.circular.track_ratio_factors[length_param][0]),
            "gc_width_ratio_factor": float(cfg.canvas.circular.track_ratio_factors[length_param][1]),
            "skew_width_ratio_factor": float(cfg.canvas.circular.track_ratio_factors[length_param][2]),
            "block_stroke_width": float(cfg.objects.features.block_stroke_width.for_length_param(length_param)),
            "line_stroke_width": float(cfg.objects.features.line_stroke_width.for_length_param(length_param)),
            "axis_stroke_width": float(cfg.objects.axis.circular.stroke_width.for_length_param(length_param)),
            "label_font_size": float(cfg.labels.font_size.for_length_param(length_param)),
            "gc_center_ratio": float(cfg.canvas.circular.track_dict[length_param][track_type]["2"]),
            "skew_center_ratio": float(cfg.canvas.circular.track_dict[length_param][track_type]["3"]),
        }
        width = float(cfg.canvas.circular.width.without_labels)
        height = float(cfg.canvas.circular.height)
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )

    assert captured_styles["short_len"] == pytest.approx(captured_styles["long_len"], rel=1e-9)
    assert captured_styles["short_len"]["feature_ratio_factor"] == pytest.approx(0.33, rel=1e-9)
    assert captured_styles["short_len"]["gc_width_ratio_factor"] == pytest.approx(0.41, rel=1e-9)
    assert captured_styles["short_len"]["skew_width_ratio_factor"] == pytest.approx(0.31, rel=1e-9)
    assert captured_styles["short_len"]["block_stroke_width"] == pytest.approx(1.0, rel=1e-9)
    assert captured_styles["short_len"]["line_stroke_width"] == pytest.approx(2.0, rel=1e-9)
    assert captured_styles["short_len"]["axis_stroke_width"] == pytest.approx(3.0, rel=1e-9)
    assert captured_styles["short_len"]["label_font_size"] == pytest.approx(9.0, rel=1e-9)
    assert captured_styles["short_len"]["gc_center_ratio"] == pytest.approx(0.74, rel=1e-9)
    assert captured_styles["short_len"]["skew_center_ratio"] == pytest.approx(0.59, rel=1e-9)


@pytest.mark.circular
def test_multi_record_canvas_draws_a_short_record_beside_a_long_one_as_long() -> None:
    """OV-492: the readers of the size class (records, labels, tracks, ticks, legend) all draw the long class."""
    long_first = [
        _build_record("long_label", 30, length=120_000),
        _build_record("short_label", 60, length=20_000),
    ]

    def render(records: list[SeqRecord], extra_overrides: dict[str, Any]) -> str:
        return assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                selected_features_set=["CDS"],
                legend="right",
                cfg=apply_config_overrides(None, {"labels.circular.scope": "outer", **extra_overrides}),
            ),
        ).tostring()

    # With the boundary at 1 bp every record is long, whatever the canvas does with mixed classes.
    # The legend is sized from the first record, so both record orders are compared.
    for records in (long_first, long_first[::-1]):
        assert render(records, {}) == render(records, {"labels.length_threshold.circular": 1})


@pytest.mark.circular
def test_multi_record_canvas_legend_does_not_depend_on_record_order() -> None:
    """A canvas with both size classes drew the short legend sizes when its short record came first."""
    records = [
        _build_record("long_label", 30, length=120_000),
        _build_record("short_label", 60, length=20_000),
    ]

    cfg = apply_config_overrides(None, None)

    def legend_elements(ordered: list[SeqRecord]) -> list[tuple[str, tuple[tuple[str, str], ...]]]:
        root = ET.fromstring(
            assemble_circular_diagram_from_records(
                ordered,
                CircularAssemblyInputs(
                    selected_features_set=["CDS"],
                    legend="right",
                    cfg=cfg,
                ),
            ).tostring()
        )
        legend = next(element for element in root.iter() if element.attrib.get("id") == "legend")
        return [(element.tag, tuple(sorted(element.attrib.items()))) for element in legend.iter() if element is not legend]

    long_first = legend_elements(records)
    font_sizes = {float(dict(attrib)["font-size"]) for tag, attrib in long_first if tag.endswith("}text")}
    assert font_sizes == {float(cfg.objects.legends.font_size.long)}
    assert legend_elements(records[::-1]) == long_first


@pytest.mark.circular
def test_multi_record_mixed_lengths_unify_feature_label_font_sizes() -> None:
    records = [
        _build_record("long_label", 30, length=120_000),
        _build_record("short_label", 60, length=20_000),
    ]
    root = ET.fromstring(
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                selected_features_set=["CDS"],
                legend="none",
                cfg=apply_config_overrides(None, {
                    "labels.circular.scope": "outer",
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                }),
            ),
        ).tostring()
    )
    font_sizes = _extract_label_font_sizes_by_text(
        root,
        {"protein_long_label", "protein_short_label"},
    )
    cfg = diagram_api_module.GbdrawConfig.from_dict(
        load_config_toml("gbdraw.data", "config.toml")
    )

    assert set(font_sizes) == {"protein_long_label", "protein_short_label"}
    assert all(size == pytest.approx(cfg.labels.font_size.long) for size in font_sizes.values())
    assert len(set(font_sizes.values())) == 1


@pytest.mark.circular
def test_multi_record_all_short_keeps_short_feature_axis_style(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("short_a", 30, length=20_000),
        _build_record("short_b", 60, length=30_000),
    ]
    config_dict = _build_distinct_circular_style_config_dict()
    captured_styles: dict[str, dict[str, float]] = {}

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        cfg = inputs.cfg
        threshold = int(cfg.labels.length_threshold.circular)
        length_param = "short" if len(gb_record.seq) < threshold else "long"
        track_type = str(cfg.canvas.circular.track_type)
        captured_styles[gb_record.id] = {
            "feature_ratio_factor": float(cfg.canvas.circular.track_ratio_factors[length_param][0]),
            "gc_width_ratio_factor": float(cfg.canvas.circular.track_ratio_factors[length_param][1]),
            "skew_width_ratio_factor": float(cfg.canvas.circular.track_ratio_factors[length_param][2]),
            "block_stroke_width": float(cfg.objects.features.block_stroke_width.for_length_param(length_param)),
            "line_stroke_width": float(cfg.objects.features.line_stroke_width.for_length_param(length_param)),
            "axis_stroke_width": float(cfg.objects.axis.circular.stroke_width.for_length_param(length_param)),
            "label_font_size": float(cfg.labels.font_size.for_length_param(length_param)),
            "gc_center_ratio": float(cfg.canvas.circular.track_dict[length_param][track_type]["2"]),
            "skew_center_ratio": float(cfg.canvas.circular.track_dict[length_param][track_type]["3"]),
        }
        width = float(cfg.canvas.circular.width.without_labels)
        height = float(cfg.canvas.circular.height)
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )

    for style in captured_styles.values():
        assert style["gc_width_ratio_factor"] == pytest.approx(0.91, rel=1e-9)
        assert style["skew_width_ratio_factor"] == pytest.approx(0.81, rel=1e-9)
        assert style["feature_ratio_factor"] == pytest.approx(0.77, rel=1e-9)
        assert style["block_stroke_width"] == pytest.approx(9.0, rel=1e-9)
        assert style["line_stroke_width"] == pytest.approx(8.0, rel=1e-9)
        assert style["axis_stroke_width"] == pytest.approx(7.0, rel=1e-9)
        assert style["label_font_size"] == pytest.approx(17.0, rel=1e-9)
        assert style["gc_center_ratio"] == pytest.approx(0.24, rel=1e-9)
        assert style["skew_center_ratio"] == pytest.approx(0.19, rel=1e-9)


@pytest.mark.circular
def test_multi_record_mixed_lengths_force_long_tick_channel_for_short_record(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("long_len", 30, length=120_000),
        _build_record("short_len", 60, length=20_000),
    ]
    captured_tick_path_channels: dict[int, str | None] = {}
    captured_tick_label_channels: dict[int, str | None] = {}
    captured_tick_label_sides: dict[int, str | None] = {}

    def fake_generate_tick_paths(
        radius: float,
        total_len: int,
        size: str,
        ticks: list[int],
        tick_width: float,
        track_type: str,
        strandedness: bool,
        **_kwargs: Any,
    ) -> list[Any]:
        captured_tick_path_channels[int(total_len)] = determine_length_parameter(
            int(total_len), int(_kwargs["length_threshold"])
        )
        return []

    def fake_generate_tick_labels(
        radius: float,
        total_len: int,
        size: str,
        ticks: list[int],
        stroke: str,
        fill: str,
        font_size: float,
        font_weight: str,
        font_family: str,
        track_type: str,
        strandedness: bool,
        **kwargs: Any,
    ) -> list[Any]:
        captured_tick_label_channels[int(total_len)] = determine_length_parameter(
            int(total_len), int(kwargs["length_threshold"])
        )
        captured_tick_label_sides[int(total_len)] = kwargs.get("label_side")
        return []

    monkeypatch.setattr(
        circular_ticks_group_module,
        "generate_circular_tick_paths",
        fake_generate_tick_paths,
    )
    monkeypatch.setattr(
        circular_ticks_group_module,
        "generate_circular_tick_labels",
        fake_generate_tick_labels,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            selected_features_set=["CDS"],
            legend="none",
            cfg=apply_config_overrides(None, {"canvas.show_gc": False, "canvas.show_skew": False}),
        ),
    )

    assert captured_tick_path_channels[20_000] == "long"
    assert captured_tick_label_channels[20_000] == "long"
    assert captured_tick_path_channels[120_000] == "long"
    assert captured_tick_label_channels[120_000] == "long"
    assert captured_tick_label_sides[20_000] == "inside"
    assert captured_tick_label_sides[120_000] == "inside"

    length_threshold = int(apply_config_overrides(None, None).labels.length_threshold.circular)
    short_tick_bounds = get_circular_tick_path_ratio_bounds(20_000, "tuckin", False, length_threshold=length_threshold)
    long_tick_bounds = get_circular_tick_path_ratio_bounds(20_000, "tuckin", False, length_threshold=0)
    assert short_tick_bounds[1] >= 0.98
    assert long_tick_bounds[1] < 1.0


@pytest.mark.circular
def test_circular_tick_label_font_size_reaches_tick_label_generator(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [_build_record("tick_font", 30, length=20_000)]
    captured_font_sizes: dict[int, float] = {}

    def fake_generate_tick_labels(
        radius: float,
        total_len: int,
        size: str,
        ticks: list[int],
        stroke: str,
        fill: str,
        font_size: float,
        font_weight: str,
        font_family: str,
        track_type: str,
        strandedness: bool,
        **_kwargs: Any,
    ) -> list[Any]:
        captured_font_sizes[int(total_len)] = font_size
        return []

    monkeypatch.setattr(
        circular_ticks_group_module,
        "generate_circular_tick_labels",
        fake_generate_tick_labels,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            selected_features_set=["CDS"],
            legend="none",
            cfg=apply_config_overrides(None, {
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.ticks.tick_labels.font_size": 19.0,
            }),
        ),
    )

    assert captured_font_sizes[20_000] == pytest.approx(19.0)


@pytest.mark.circular
def test_multi_record_mixed_lengths_keep_gc_window_step_per_record_defaults(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("long_len", 30, length=1_200_000),
        _build_record("short_len", 60, length=20_000),
    ]
    captured_gc_window_steps: dict[str, tuple[int, int]] = {}

    original_assemble = diagram_api_module._assemble_circular_diagram_result

    def capture_assemble(
        canvas_config: Any, configurators: DiagramConfigurators, record: CircularRecordData, *parts: Any
    ) -> Any:
        captured_gc_window_steps[record.gb_record.id] = (
            int(configurators.gc.window),
            int(configurators.gc.step),
        )
        return original_assemble(canvas_config, configurators, record, *parts)

    monkeypatch.setattr(
        diagram_api_module,
        "_assemble_circular_diagram_result",
        capture_assemble,
    )

    expected_cfg = diagram_api_module.GbdrawConfig.from_dict(
        load_config_toml("gbdraw.data", "config.toml")
    )
    expected_short = tuple(expected_cfg.objects.sliding_window.default)
    expected_long = tuple(expected_cfg.objects.sliding_window.up1m)

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            selected_features_set=["CDS"],
            legend="none",
            cfg=apply_config_overrides(None, {"canvas.show_gc": False, "canvas.show_skew": False}),
        ),
    )

    assert captured_gc_window_steps["short_len"] == expected_short
    assert captured_gc_window_steps["long_len"] == expected_long


@pytest.mark.circular
@pytest.mark.parametrize(
    ("size_mode", "min_ratio", "expected_ratio"),
    [
        ("auto", 0.55, 0.8),
        ("linear", 0.55, 0.64),
        ("equal", 0.55, 1.0),
    ],
)
def test_assemble_circular_diagram_from_records_scaling_mode_selection(
    monkeypatch: pytest.MonkeyPatch,
    size_mode: str,
    min_ratio: float,
    expected_ratio: float,
) -> None:
    records = [
        _build_record("max_len", 30, length=1000),
        _build_record("mid_len", 60, length=640),
    ]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        cfg = inputs.cfg
        radius = float(cfg.canvas.circular.radius)
        width = float(cfg.canvas.circular.width.without_labels)
        height = float(cfg.canvas.circular.height)
        captured_radii.append(radius)
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_size_mode=size_mode,
            multi_record_min_radius_ratio=min_ratio,
        ),
    )

    assert len(captured_radii) == 2
    assert captured_radii[1] / captured_radii[0] == pytest.approx(expected_ratio, rel=1e-6)


@pytest.mark.circular
def test_assemble_circular_diagram_from_records_auto_renormalizes_when_multiple_would_clamp(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("max_len", 30, length=1000),
        _build_record("mid_len", 60, length=300),
        _build_record("small_len", 90, length=200),
        _build_record("tiny_len", 120, length=100),
    ]
    captured_radii_by_id: dict[str, float] = {}

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        cfg = inputs.cfg
        radius = float(cfg.canvas.circular.radius)
        width = float(cfg.canvas.circular.width.without_labels)
        height = float(cfg.canvas.circular.height)
        captured_radii_by_id[gb_record.id] = radius
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_size_mode="auto",
            multi_record_min_radius_ratio=0.55,
        ),
    )

    assert len(captured_radii_by_id) == 4
    max_radius = captured_radii_by_id["max_len"]
    tiny_ratio = captured_radii_by_id["tiny_len"] / max_radius
    small_ratio = captured_radii_by_id["small_len"] / max_radius
    mid_ratio = captured_radii_by_id["mid_len"] / max_radius

    assert tiny_ratio == pytest.approx(0.55, rel=1e-6)
    assert small_ratio > 0.55
    assert mid_ratio > small_ratio


@pytest.mark.circular
def test_assemble_circular_diagram_from_records_auto_keeps_single_clamp_behavior(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("max_len", 30, length=1000),
        _build_record("mid_len", 60, length=640),
        _build_record("tiny_len", 90, length=100),
    ]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        cfg = inputs.cfg
        radius = float(cfg.canvas.circular.radius)
        width = float(cfg.canvas.circular.width.without_labels)
        height = float(cfg.canvas.circular.height)
        captured_radii.append(radius)
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_size_mode="auto",
            multi_record_min_radius_ratio=0.55,
        ),
    )

    assert len(captured_radii) == 3
    assert captured_radii[1] / captured_radii[0] == pytest.approx(0.8, rel=1e-6)
    assert captured_radii[2] / captured_radii[0] == pytest.approx(0.55, rel=1e-6)


@pytest.mark.circular
def test_circular_multi_record_layout_rejects_removed_sqrt_alias() -> None:
    with pytest.raises(ValidationError, match="auto, linear, equal"):
        CircularMultiRecordOptions(multi_record_size_mode="sqrt")  # type: ignore[arg-type]


@pytest.mark.circular
def test_assemble_circular_diagram_from_records_requires_circular_layout() -> None:
    records = [_build_record("a", 30, length=1000), _build_record("b", 60, length=300)]
    with pytest.raises(ValidationError, match="layout must be CircularMultiRecordOptions or None"):
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(cfg=apply_config_overrides(None, None), selected_features_set=["CDS"]),
            layout=LinearMultiRecordOptions(),  # type: ignore[arg-type]
        )


@pytest.mark.circular
def test_multi_record_variable_grid_width_is_tighter_than_fixed_cell_layout(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("grid_a", 20, length=1000),
        _build_record("grid_b", 220, length=900),
        _build_record("grid_c", 420, length=800),
    ]
    planned_sizes = [
        (1000.0, 900.0),
        (700.0, 900.0),
        (520.0, 900.0),
    ]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        index_map = {record.id: idx for idx, record in enumerate(records)}
        width, height = planned_sizes[index_map[gb_record.id]]
        captured_radii.append(float(inputs.cfg.canvas.circular.radius))
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )

    root = ET.fromstring(canvas.tostring())
    actual_width = _extract_viewbox_width(root)
    expected_gap = max(captured_radii) * 0.1
    fixed_cell_width = 2.0 * 1000.0
    expected_variable_width = 1000.0 + 700.0 + expected_gap + 32.0

    assert actual_width == pytest.approx(expected_variable_width, rel=1e-6)
    assert actual_width < fixed_cell_width


@pytest.mark.circular
def test_multi_record_default_column_and_row_gap_ratios_are_ten_and_five_percent(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("gap_a", 20, length=1000),
        _build_record("gap_b", 220, length=900),
        _build_record("gap_c", 420, length=800),
        _build_record("gap_d", 620, length=700),
        _build_record("gap_e", 820, length=600),
        _build_record("gap_f", 1020, length=500),
    ]
    planned_sizes = [
        (1000.0, 900.0),
        (700.0, 900.0),
        (520.0, 900.0),
        (550.0, 900.0),
        (420.0, 900.0),
        (390.0, 900.0),
    ]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        index_map = {record.id: idx for idx, record in enumerate(records)}
        width, height = planned_sizes[index_map[gb_record.id]]
        captured_radii.append(float(inputs.cfg.canvas.circular.radius))
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    expected_column_gap = max(captured_radii) * 0.1
    expected_row_gap = max(captured_radii) * 0.05
    record_x = [
        _extract_group_translate_xy(root, f"record_{index}")[0]
        for index in range(len(records))
    ]
    record_y = [
        _extract_group_translate_xy(root, f"record_{index}")[1]
        for index in range(len(records))
    ]

    assert record_x[1] - (record_x[0] + planned_sizes[0][0]) == pytest.approx(expected_column_gap, abs=1e-6)
    assert record_x[2] - (record_x[1] + planned_sizes[1][0]) == pytest.approx(expected_column_gap, abs=1e-6)
    assert record_x[4] - (record_x[3] + planned_sizes[3][0]) == pytest.approx(expected_column_gap, abs=1e-6)
    assert record_x[5] - (record_x[4] + planned_sizes[4][0]) == pytest.approx(expected_column_gap, abs=1e-6)
    assert record_y[3] - record_y[0] == pytest.approx(planned_sizes[0][1] + expected_row_gap, abs=1e-6)

    row0_width = planned_sizes[0][0] + planned_sizes[1][0] + planned_sizes[2][0] + 2.0 * expected_column_gap
    row1_width = planned_sizes[3][0] + planned_sizes[4][0] + planned_sizes[5][0] + 2.0 * expected_column_gap
    expected_row1_start = (row0_width - row1_width) * 0.5
    assert record_x[3] == pytest.approx(expected_row1_start + 16.0, abs=1e-6)


@pytest.mark.circular
def test_multi_record_column_gap_ratio_override_controls_horizontal_spacing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("column_gap_a", 20, length=1000),
        _build_record("column_gap_b", 220, length=900),
        _build_record("column_gap_c", 420, length=800),
        _build_record("column_gap_d", 620, length=700),
    ]
    planned_sizes = [
        (1000.0, 900.0),
        (700.0, 900.0),
        (520.0, 900.0),
        (550.0, 900.0),
    ]
    planned_insets = [120.0, 85.0, 60.0, 70.0]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        index_map = {record.id: idx for idx, record in enumerate(records)}
        index = index_map[gb_record.id]
        width, height = planned_sizes[index]
        captured_radii.append(float(inputs.cfg.canvas.circular.radius))
        return _build_mock_circular_subcanvas(width, height, planned_insets[index])

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_column_gap_ratio=0.2,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    expected_column_gap = max(captured_radii) * 0.2
    gap_row0 = _extract_record_axis_outer_edges(root, 1)[0] - _extract_record_axis_outer_edges(root, 0)[1]
    gap_row1 = _extract_record_axis_outer_edges(root, 3)[0] - _extract_record_axis_outer_edges(root, 2)[1]

    assert gap_row0 == pytest.approx(expected_column_gap, abs=1e-6)
    assert gap_row1 == pytest.approx(expected_column_gap, abs=1e-6)


@pytest.mark.circular
def test_multi_record_column_gap_ratio_zero_removes_gap_between_records_in_same_row(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("column_gap_zero_a", 20, length=1000),
        _build_record("column_gap_zero_b", 220, length=900),
        _build_record("column_gap_zero_c", 420, length=800),
        _build_record("column_gap_zero_d", 620, length=700),
    ]
    planned_sizes = [
        (1000.0, 900.0),
        (700.0, 900.0),
        (520.0, 900.0),
        (550.0, 900.0),
    ]
    planned_insets = [120.0, 85.0, 60.0, 70.0]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        index_map = {record.id: idx for idx, record in enumerate(records)}
        index = index_map[gb_record.id]
        width, height = planned_sizes[index]
        return _build_mock_circular_subcanvas(width, height, planned_insets[index])

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_column_gap_ratio=0.0,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    gap_row0 = _extract_record_axis_outer_edges(root, 1)[0] - _extract_record_axis_outer_edges(root, 0)[1]
    gap_row1 = _extract_record_axis_outer_edges(root, 3)[0] - _extract_record_axis_outer_edges(root, 2)[1]

    assert gap_row0 == pytest.approx(0.0, abs=1e-6)
    assert gap_row1 == pytest.approx(0.0, abs=1e-6)


@pytest.mark.circular
def test_multi_record_row_gap_ratio_override_accepts_legacy_ten_percent(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("row_gap_a", 20, length=1000),
        _build_record("row_gap_b", 220, length=900),
        _build_record("row_gap_c", 420, length=800),
        _build_record("row_gap_d", 620, length=700),
    ]
    planned_sizes = [
        (1000.0, 900.0),
        (700.0, 900.0),
        (520.0, 900.0),
        (550.0, 900.0),
    ]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        index_map = {record.id: idx for idx, record in enumerate(records)}
        width, height = planned_sizes[index_map[gb_record.id]]
        captured_radii.append(float(inputs.cfg.canvas.circular.radius))
        return _with_mock_circular_result(
            Drawing(
                filename=f"{gb_record.id}.svg",
                size=(f"{width}px", f"{height}px"),
                viewBox=f"0 0 {width} {height}",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_row_gap_ratio=0.1,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    expected_row_gap = max(captured_radii) * 0.1
    record_y = [
        _extract_group_translate_xy(root, f"record_{index}")[1]
        for index in range(len(records))
    ]

    assert record_y[2] - record_y[0] == pytest.approx(planned_sizes[0][1] + expected_row_gap, abs=1e-6)


@pytest.mark.circular
def test_multi_record_row_gap_ratio_zero_removes_visible_gap_between_row_content(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("visible_gap_a", 20, length=1000),
        _build_record("visible_gap_b", 220, length=900),
        _build_record("visible_gap_c", 420, length=800),
        _build_record("visible_gap_d", 620, length=700),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        _ = gb_record
        return _build_mock_circular_subcanvas(600.0, 1000.0, 0.0)

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_row_gap_ratio=0.0,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    row0_bottom = max(
        _extract_record_axis_vertical_edges(root, 0)[1],
        _extract_record_axis_vertical_edges(root, 1)[1],
    )
    row1_top = min(
        _extract_record_axis_vertical_edges(root, 2)[0],
        _extract_record_axis_vertical_edges(root, 3)[0],
    )

    assert row1_top - row0_bottom == pytest.approx(0.0, abs=1e-6)


@pytest.mark.circular
def test_multi_record_row_gap_ratio_adds_visible_gap_between_row_content(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("visible_gap_ratio_a", 20, length=1000),
        _build_record("visible_gap_ratio_b", 220, length=900),
        _build_record("visible_gap_ratio_c", 420, length=800),
        _build_record("visible_gap_ratio_d", 620, length=700),
    ]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        _ = gb_record
        captured_radii.append(float(inputs.cfg.canvas.circular.radius))
        return _build_mock_circular_subcanvas(600.0, 1000.0, 0.0)

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_row_gap_ratio=0.1,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    row0_bottom = max(
        _extract_record_axis_vertical_edges(root, 0)[1],
        _extract_record_axis_vertical_edges(root, 1)[1],
    )
    row1_top = min(
        _extract_record_axis_vertical_edges(root, 2)[0],
        _extract_record_axis_vertical_edges(root, 3)[0],
    )
    expected_visible_gap = max(captured_radii) * 0.1

    assert row1_top - row0_bottom == pytest.approx(expected_visible_gap, abs=1e-6)


@pytest.mark.circular
def test_multi_record_positions_group_rows_and_preserve_within_row_order(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("row_pattern_a", 20, length=1000),
        _build_record("row_pattern_b", 220, length=900),
        _build_record("row_pattern_c", 420, length=800),
        _build_record("row_pattern_d", 620, length=700),
        _build_record("row_pattern_e", 820, length=600),
        _build_record("row_pattern_f", 1020, length=500),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        canvas = Drawing(
            filename=f"{gb_record.id}.svg",
            size=("400px", "300px"),
            viewBox="0 0 400 300",
            debug=False,
        )
        marker = canvas.g(id=f"marker_{gb_record.id}")
        marker.add(canvas.circle(center=(10, 10), r=1))
        canvas.add(place_content(canvas, GroupContent.of(marker), GroupKey("record", GroupKind.AXIS_CIRCLE)))
        return _with_mock_circular_result(canvas)

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_positions=["#2@2", "#5@1", "#1@1", "#6@2", "#3@1", "#4@2"],
        ),
    )
    root = ET.fromstring(canvas.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}
    record_y = [
        _extract_group_translate_xy(root, f"record_{index}")[1]
        for index in range(len(records))
    ]
    expected_ids = [
        "row_pattern_e",
        "row_pattern_a",
        "row_pattern_c",
        "row_pattern_b",
        "row_pattern_f",
        "row_pattern_d",
    ]

    for index, expected in enumerate(expected_ids):
        record_group = root.find(f".//svg:g[@id='record_{index}']", ns)
        assert record_group is not None
        marker_group = record_group.find(f"./svg:g[@id='marker_{expected}']", ns)
        assert marker_group is not None
    assert record_y[0] == pytest.approx(record_y[1], abs=1e-6)
    assert record_y[0] == pytest.approx(record_y[2], abs=1e-6)
    assert record_y[3] == pytest.approx(record_y[4], abs=1e-6)
    assert record_y[3] == pytest.approx(record_y[5], abs=1e-6)
    assert record_y[3] > record_y[0]


@pytest.mark.circular
def test_multi_record_positions_compress_row_gaps(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("row_gap_a", 20, length=1000),
        _build_record("row_gap_b", 220, length=900),
        _build_record("row_gap_c", 420, length=800),
        _build_record("row_gap_d", 620, length=700),
        _build_record("row_gap_e", 820, length=600),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        _ = gb_record
        return _with_mock_circular_result(
            Drawing(
                filename="row_gap.svg",
                size=("400px", "300px"),
                viewBox="0 0 400 300",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_positions=["#1@1", "#2@1", "#3@3", "#4@3", "#5@3"],
        ),
    )
    root = ET.fromstring(canvas.tostring())
    record_y = [
        _extract_group_translate_xy(root, f"record_{index}")[1]
        for index in range(len(records))
    ]

    assert record_y[0] == pytest.approx(record_y[1], abs=1e-6)
    assert record_y[2] == pytest.approx(record_y[3], abs=1e-6)
    assert record_y[2] == pytest.approx(record_y[4], abs=1e-6)
    assert record_y[2] > record_y[0]


@pytest.mark.circular
def test_multi_record_positions_default_layout_keeps_auto_square_when_unspecified(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("row_auto_a", 20, length=1000),
        _build_record("row_auto_b", 220, length=900),
        _build_record("row_auto_c", 420, length=800),
        _build_record("row_auto_d", 620, length=700),
        _build_record("row_auto_e", 820, length=600),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        _ = gb_record
        return _with_mock_circular_result(
            Drawing(
                filename="row_auto.svg",
                size=("400px", "300px"),
                viewBox="0 0 400 300",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    record_y = [
        _extract_group_translate_xy(root, f"record_{index}")[1]
        for index in range(len(records))
    ]

    assert record_y[0] == pytest.approx(record_y[1], abs=1e-6)
    assert record_y[0] == pytest.approx(record_y[2], abs=1e-6)
    assert record_y[3] == pytest.approx(record_y[4], abs=1e-6)
    assert record_y[3] > record_y[0]


@pytest.mark.circular
def test_multi_record_positions_accept_record_id_selectors(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("order_a", 20, length=1000),
        _build_record("order_b", 220, length=900),
        _build_record("order_c", 420, length=800),
        _build_record("order_d", 620, length=700),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        canvas = Drawing(
            filename=f"{gb_record.id}.svg",
            size=("400px", "300px"),
            viewBox="0 0 400 300",
            debug=False,
        )
        marker = canvas.g(id=f"marker_{gb_record.id}")
        marker.add(canvas.circle(center=(10, 10), r=1))
        canvas.add(place_content(canvas, GroupContent.of(marker), GroupKey("record", GroupKind.AXIS_CIRCLE)))
        return _with_mock_circular_result(canvas)

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
        layout=CircularMultiRecordOptions(
            multi_record_positions=["order_c@1", "order_a@2", "order_b@2", "order_d@1"],
        ),
    )
    root = ET.fromstring(canvas.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}
    expected_ids = ["order_c", "order_d", "order_a", "order_b"]

    for index, expected in enumerate(expected_ids):
        record_group = root.find(f".//svg:g[@id='record_{index}']", ns)
        assert record_group is not None
        marker_group = record_group.find(f"./svg:g[@id='marker_{expected}']", ns)
        assert marker_group is not None


def _write_two_cds_record(path: Path, record_id: str) -> SeqRecord:
    """A record whose first CDS has the same source feature index as the other record's."""

    record = SeqRecord(Seq("ATGC" * 750), id=record_id, name=record_id, annotations={"molecule_type": "DNA"})
    record.features = [
        SeqFeature(FeatureLocation(100, 700, strand=1), type="CDS",
                   qualifiers={"protein_id": [f"{record_id}_P1"], "product": [f"{record_id} one"]}),
        SeqFeature(FeatureLocation(1200, 1800, strand=1), type="CDS",
                   qualifiers={"protein_id": [f"{record_id}_P2"], "product": [f"{record_id} two"]}),
    ]
    SeqIO.write(record, path, "genbank")
    return record


@pytest.mark.circular
def test_a_moved_record_keeps_its_own_feature_edits(tmp_path: Path) -> None:
    """OV-2907: a record that a position moves keeps its edits; another record does not get them."""

    first = _write_two_cds_record(tmp_path / "first.gb", "first")
    second = _write_two_cds_record(tmp_path / "second.gb", "second")
    overrides = tmp_path / "overrides.tsv"
    overrides.write_text(
        "record\tfeature_selector\tlabel_visibility\tlabel_text\nsecond\tprotein_id=second_P1\ton\tSECOND_EDIT\n",
        encoding="utf-8",
    )
    circular_cli_module.circular_main(
        ["--gbk", str(tmp_path / "first.gb"), str(tmp_path / "second.gb"),
         "--feature_override_table", str(overrides),
         "--multi_record_canvas", "--multi_record_position", "second@1", "--multi_record_position", "first@2",
         "-o", str(tmp_path / "moved")]
    )
    root = ET.parse(tmp_path / "moved.svg").getroot()
    edited = [
        element for element in root.iter()
        if element.get("data-label-feature-id") and "SECOND_EDIT" in "".join(element.itertext())
    ]
    second_hash = compute_feature_hash(second.features[0], record_id="second")
    assert compute_feature_hash(first.features[0], record_id="first") != second_hash
    assert [element.get("data-label-feature-id") for element in edited] == [second_hash]


@pytest.mark.circular
def test_multi_record_positions_move_each_records_own_inputs(monkeypatch: pytest.MonkeyPatch) -> None:
    """OV-2907: a record's edits, display transform and presentation go with it when a position moves it."""

    records = [_build_record("order_a", 20), _build_record("order_b", 220), _build_record("order_c", 420)]
    received: list[tuple[str, str, int, str | None]] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        context = kwargs["_record_context"]
        (record_features,) = inputs._resolved_record_features
        received.append((
            str(gb_record.id),
            record_features.record_key,
            context.record_transform.source_base,
            context.record_presentation.label,
        ))
        canvas = Drawing(filename=f"{gb_record.id}.svg", size=("400px", "300px"), viewBox="0 0 400 300", debug=False)
        marker = canvas.g(id=f"marker_{gb_record.id}")
        marker.add(canvas.circle(center=(10, 10), r=1))
        canvas.add(place_content(canvas, GroupContent.of(marker), GroupKey("record", GroupKind.AXIS_CIRCLE)))
        return _with_mock_circular_result(canvas)

    monkeypatch.setattr(diagram_api_module, "assemble_circular_diagram_from_record", fake_single)
    assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            _resolved_record_features=tuple(
                ResolvedRecordFeatureInputs(record_key=str(record.id)) for record in records
            ),
        ),
        layout=CircularMultiRecordOptions(multi_record_positions=["order_c@1", "order_a@2", "order_b@2"]),
        _record_transforms=[
            RecordDisplayTransform(len(record.seq), index * 10 + 1, 1, None, True) for index, record in enumerate(records)
        ],
        _record_presentations=[RecordPresentation(label=f"label_{record.id}") for record in records],
    )

    assert received == [
        ("order_c", "order_c", 21, "label_order_c"),
        ("order_a", "order_a", 1, "label_order_a"),
        ("order_b", "order_b", 11, "label_order_b"),
    ]


@pytest.mark.circular
@pytest.mark.parametrize("legend_position", ["none", "top", "bottom"])
def test_multi_record_rows_center_visible_bounds_for_none_top_bottom(
    monkeypatch: pytest.MonkeyPatch,
    legend_position: str,
) -> None:
    records = [
        _build_record("sym_a", 20, length=1000),
        _build_record("sym_b", 220, length=900),
        _build_record("sym_c", 420, length=800),
        _build_record("sym_d", 620, length=700),
        _build_record("sym_e", 820, length=600),
        _build_record("sym_f", 1020, length=500),
    ]
    planned_sizes = [
        (1000.0, 900.0),
        (700.0, 900.0),
        (520.0, 900.0),
        (550.0, 900.0),
        (420.0, 900.0),
        (390.0, 900.0),
    ]
    planned_insets = [120.0, 85.0, 60.0, 70.0, 58.0, 45.0]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        index_map = {record.id: idx for idx, record in enumerate(records)}
        index = index_map[gb_record.id]
        width, height = planned_sizes[index]
        captured_radii.append(float(inputs.cfg.canvas.circular.radius))
        return _build_mock_circular_subcanvas(width, height, planned_insets[index])

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend=legend_position,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    expected_gap = max(captured_radii) * 0.1
    record_x = [
        _extract_group_translate_xy(root, f"record_{index}")[0]
        for index in range(len(records))
    ]
    row0_gap_01 = _extract_record_axis_outer_edges(root, 1)[0] - _extract_record_axis_outer_edges(root, 0)[1]
    row0_gap_12 = _extract_record_axis_outer_edges(root, 2)[0] - _extract_record_axis_outer_edges(root, 1)[1]
    row1_gap_34 = _extract_record_axis_outer_edges(root, 4)[0] - _extract_record_axis_outer_edges(root, 3)[1]
    row1_gap_45 = _extract_record_axis_outer_edges(root, 5)[0] - _extract_record_axis_outer_edges(root, 4)[1]

    assert row0_gap_01 == pytest.approx(expected_gap, abs=1e-6)
    assert row0_gap_12 == pytest.approx(expected_gap, abs=1e-6)
    assert row1_gap_34 == pytest.approx(expected_gap, abs=1e-6)
    assert row1_gap_45 == pytest.approx(expected_gap, abs=1e-6)

    content_widths = [
        planned_sizes[index][0] - (2.0 * planned_insets[index])
        for index in range(len(planned_sizes))
    ]
    row0_width = sum(content_widths[:3]) + 2.0 * expected_gap
    row1_width = sum(content_widths[3:]) + 2.0 * expected_gap
    grid_width = max(row0_width, row1_width)
    expected_row1_visible_left = 16.0 + (0.5 * (grid_width - row1_width))
    assert record_x[3] == pytest.approx(
        expected_row1_visible_left - planned_insets[3],
        abs=1e-6,
    )

    canvas_width = _extract_viewbox_width(root)
    row0_left_edge = _extract_record_axis_outer_edges(root, 0)[0]
    row0_right_edge = _extract_record_axis_outer_edges(root, 2)[1]
    row0_left_margin = row0_left_edge
    row0_right_margin = canvas_width - row0_right_edge
    assert row0_left_margin == pytest.approx(row0_right_margin, abs=1e-6)
    assert row0_left_margin == pytest.approx(16.0, abs=1e-6)

    row1_left_edge = _extract_record_axis_outer_edges(root, 3)[0]
    row1_right_edge = _extract_record_axis_outer_edges(root, 5)[1]
    row1_left_margin = row1_left_edge
    row1_right_margin = canvas_width - row1_right_edge
    assert row1_left_margin == pytest.approx(row1_right_margin, abs=1e-6)


@pytest.mark.circular
def test_multi_record_visible_row_packing_is_independent_of_right_legend(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("scope_a", 20, length=1000),
        _build_record("scope_b", 220, length=900),
        _build_record("scope_c", 420, length=800),
        _build_record("scope_d", 620, length=700),
        _build_record("scope_e", 820, length=600),
        _build_record("scope_f", 1020, length=500),
    ]
    planned_sizes = [
        (1000.0, 900.0),
        (700.0, 900.0),
        (520.0, 900.0),
        (550.0, 900.0),
        (420.0, 900.0),
        (390.0, 900.0),
    ]
    planned_insets = [120.0, 85.0, 60.0, 70.0, 58.0, 45.0]
    captured_radii: list[float] = []

    def fake_single(gb_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        index_map = {record.id: idx for idx, record in enumerate(records)}
        index = index_map[gb_record.id]
        width, height = planned_sizes[index]
        captured_radii.append(float(inputs.cfg.canvas.circular.radius))
        return _build_mock_circular_subcanvas(width, height, planned_insets[index])

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="right",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    expected_gap = max(captured_radii) * 0.1
    record_x = [
        _extract_group_translate_xy(root, f"record_{index}")[0]
        for index in range(len(records))
    ]
    row0_gap_01 = _extract_record_axis_outer_edges(root, 1)[0] - _extract_record_axis_outer_edges(root, 0)[1]
    row0_gap_12 = _extract_record_axis_outer_edges(root, 2)[0] - _extract_record_axis_outer_edges(root, 1)[1]
    row1_gap_34 = _extract_record_axis_outer_edges(root, 4)[0] - _extract_record_axis_outer_edges(root, 3)[1]
    row1_gap_45 = _extract_record_axis_outer_edges(root, 5)[0] - _extract_record_axis_outer_edges(root, 4)[1]

    assert row0_gap_01 == pytest.approx(expected_gap, abs=1e-6)
    assert row0_gap_12 == pytest.approx(expected_gap, abs=1e-6)
    assert row1_gap_34 == pytest.approx(expected_gap, abs=1e-6)
    assert row1_gap_45 == pytest.approx(expected_gap, abs=1e-6)

    content_widths = [
        planned_sizes[index][0] - (2.0 * planned_insets[index])
        for index in range(len(planned_sizes))
    ]
    row0_width = sum(content_widths[:3]) + 2.0 * expected_gap
    row1_width = sum(content_widths[3:]) + 2.0 * expected_gap
    expected_row1_visible_left = 16.0 + (0.5 * (row0_width - row1_width))
    assert record_x[3] == pytest.approx(
        expected_row1_visible_left - planned_insets[3],
        abs=1e-6,
    )

@pytest.mark.circular
def test_circular_cli_multi_record_canvas_opt_in_saves_once(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    records = [_build_record("cli_a", 20), _build_record("cli_b", 220)]
    calls: dict[str, int] = {"single": 0, "multi": 0, "save": 0}
    captured_kwargs: dict[str, Any] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: records)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_single(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["single"] += 1
        return Drawing(filename=str(tmp_path / "single.svg"))

    def fake_multi(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["multi"] += 1
        layout = _kwargs["layout"]
        options = _kwargs["options"]
        captured_kwargs.update(
            multi_record_size_mode=layout.multi_record_size_mode,
            multi_record_min_radius_ratio=layout.multi_record_min_radius_ratio,
            multi_record_column_gap_ratio=layout.multi_record_column_gap_ratio,
            multi_record_row_gap_ratio=layout.multi_record_row_gap_ratio,
            plot_title_position=options.output.plot_title_position,
        )
        return Drawing(filename=str(tmp_path / "multi.svg"))

    def fake_save(
        *_args: Any,
        output_dir: str | None = None,
        output_prefix: str | None = None,
        **_kwargs: Any,
    ) -> list[str]:
        calls["save"] += 1
        return [str(Path(output_dir or ".") / f"{output_prefix}.svg")]

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_single)
    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)
    monkeypatch.setattr(request_render_module, "save_figure_to", fake_save)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--format",
            "svg",
            "--multi_record_canvas",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert calls["single"] == 0
    assert calls["multi"] == 1
    assert calls["save"] == 1
    assert captured_kwargs["multi_record_size_mode"] == "auto"
    assert captured_kwargs["multi_record_min_radius_ratio"] == pytest.approx(0.55)
    assert captured_kwargs["multi_record_column_gap_ratio"] == pytest.approx(0.10)
    assert captured_kwargs["multi_record_row_gap_ratio"] == pytest.approx(0.05)
    assert captured_kwargs["plot_title_position"] == "none"


@pytest.mark.circular
def test_circular_cli_one_record_grid_uses_typed_multi_planner(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _build_record("one_grid", 20)
    calls = {"single": 0, "multi": 0}

    monkeypatch.setattr(
        request_render_module,
        "load_gbks",
        lambda *_args, **_kwargs: [record],
    )
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "read_feature_visibility_file",
        lambda _path: None,
    )

    def fake_single(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["single"] += 1
        return Drawing(filename=str(tmp_path / "single.svg"))

    def fake_multi(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["multi"] += 1
        return Drawing(filename=str(tmp_path / "grid.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_single)
    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)

    args = circular_cli_module._get_args(
        [
            "--gbk",
            "dummy.gb",
            "--multi_record_canvas",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "one.grid"),
        ]
    )
    result = circular_cli_module.run_circular_from_namespace(args)

    assert calls == {"single": 0, "multi": 1}
    assert isinstance(result.canonical_request, CircularDiagramRequest)
    assert result.canonical_request.grouping == "grid"
    assert result.canonical_request.layout is not None
    assert result.canonical_request.output.output_directory == tmp_path
    assert result.canonical_request.output.output_prefix == "one.grid"


@pytest.mark.circular
def test_circular_cli_one_record_without_grid_is_a_single_drawing(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _build_record("one_batch", 20)

    monkeypatch.setattr(
        request_render_module,
        "load_gbks",
        lambda *_args, **_kwargs: [record],
    )
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "read_feature_visibility_file",
        lambda _path: None,
    )
    monkeypatch.setattr(
        request_render_module,
        "build_circular_diagram",
        lambda *_args, **_kwargs: Drawing(filename=str(tmp_path / "single.svg")),
    )
    args = circular_cli_module._get_args(
        [
            "--gbk",
            "dummy.gb",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "one.batch"),
        ]
    )
    result = circular_cli_module.run_circular_from_namespace(args)

    # The command draws the record as a batch item; the run saves it as one single drawing (OV-3297).
    assert isinstance(result.canonical_request, CircularDiagramRequest)
    assert result.canonical_request.grouping == "single"
    assert result.canonical_request.layout is None
    assert result.canonical_request.output.output_directory == tmp_path
    assert result.canonical_request.output.output_prefix == "one.batch"
    assert [output.svg_path for output in result.outputs] == [tmp_path / "one.batch.svg"]


@pytest.mark.circular
def test_circular_cli_records_table_regions_follow_sorted_rows(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\tregion\torder\n"
        "b.gbk\t201-400\t2\n"
        "a.gbk\t1-100\t1\n",
        encoding="utf-8",
    )
    source_records = {
        "a.gbk": _build_record("record_a", 20, length=500),
        "b.gbk": _build_record("record_b", 220, length=500),
    }
    captured: dict[str, Any] = {}

    def fake_load(paths, *_args, **_kwargs):
        return [source_records[Path(paths[0]).name]]

    def fake_multi(records, **kwargs):
        captured["records"] = records
        captured.update(kwargs)
        return Drawing(filename=str(tmp_path / "multi.svg"))

    monkeypatch.setattr(request_render_module, "load_gbks", fake_load)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)
    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)

    circular_cli_module.circular_main(
        [
            "--records_table",
            str(table),
            "--multi_record_canvas",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    records = captured["records"]
    assert [record.id for record in records] == ["record_a", "record_b"]
    assert [len(record.seq) for record in records] == [100, 200]


@pytest.mark.circular
def test_circular_cli_rejects_qualified_records_table_region_before_rendering(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    table = tmp_path / "records.tsv"
    table.write_text("gbk\tregion\na.gbk\t#2:1-10\n", encoding="utf-8")
    rendered = False

    def fake_assemble(*_args, **_kwargs):
        nonlocal rendered
        rendered = True
        return Drawing(filename=str(tmp_path / "unexpected.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    with pytest.raises(ValidationError, match=rf"{table}.*row 2, column 'region'"):
        circular_cli_module.circular_main(["--records_table", str(table), "-f", "svg"])
    assert rendered is False


@pytest.mark.circular
def test_circular_cli_track_table_validates_params_and_forwards_axis(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    bad_table = tmp_path / "bad-tracks.tsv"
    bad_table.write_text(
        "id\trenderer\tside\tparams\n"
        "ticks\tticks\tinside\trenderer=spacer\n",
        encoding="utf-8",
    )
    with pytest.raises(
        ValidationError,
        match=rf"{bad_table}.*row 2, column 'params'.*renderer",
    ):
        circular_cli_module.circular_main(
            ["--gbk", "dummy.gb", "--circular_track_table", str(bad_table), "-f", "svg"]
        )

    valid_table = tmp_path / "tracks.tsv"
    valid_table.write_text(
        "id\trenderer\tside\tparams\n"
        "ticks\tticks\toutside\ttick_label_layout=tick_only\n"
        "features\tfeatures\taxis\tstack_preset=tuckin\n"
        "gc\tdinucleotide_content\tinside\tnt=GC\n",
        encoding="utf-8",
    )
    captured: dict[str, Any] = {}

    monkeypatch.setattr(
        request_render_module,
        "load_gbks",
        lambda *_args, **_kwargs: [_build_record("record", 20)],
    )
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_single(*_args, **kwargs):
        captured.update(kwargs)
        return Drawing(filename=str(tmp_path / "single.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_single)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--circular_track_table",
            str(valid_table),
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    options = captured["options"]
    assert options.tracks.circular_track_axis_index == 1
    slots = options.tracks.circular_track_slots
    assert all(isinstance(slot, CircularTrackSlot) for slot in slots)
    assert [slot.id for slot in slots] == [
        "ticks",
        "features",
        "gc",
    ]


@pytest.mark.circular
def test_circular_cli_multi_record_canvas_passes_size_scaling_options(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    records = [_build_record("cli_a", 20), _build_record("cli_b", 220)]
    calls: dict[str, int] = {"single": 0, "multi": 0, "save": 0}
    captured_kwargs: dict[str, Any] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: records)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_single(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["single"] += 1
        return Drawing(filename=str(tmp_path / "single.svg"))

    def fake_multi(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["multi"] += 1
        captured_kwargs["layout"] = _kwargs["layout"]
        captured_kwargs["options"] = _kwargs["options"]
        return Drawing(filename=str(tmp_path / "multi.svg"))

    def fake_save(
        *_args: Any,
        output_dir: str | None = None,
        output_prefix: str | None = None,
        **_kwargs: Any,
    ) -> list[str]:
        calls["save"] += 1
        return [str(Path(output_dir or ".") / f"{output_prefix}.svg")]

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_single)
    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)
    monkeypatch.setattr(request_render_module, "save_figure_to", fake_save)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--format",
            "svg",
            "--multi_record_canvas",
            "--multi_record_size_mode",
            "linear",
            "--multi_record_min_radius_ratio",
            "0.4",
            "--multi_record_column_gap_ratio",
            "0.2",
            "--multi_record_row_gap_ratio",
            "0.12",
            "--plot_title_position",
            "top",
            "--plot_title_font_size",
            "30",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert calls["single"] == 0
    assert calls["multi"] == 1
    assert calls["save"] == 1
    layout = captured_kwargs["layout"]
    options = captured_kwargs["options"]
    assert layout.multi_record_size_mode == "linear"
    assert layout.multi_record_min_radius_ratio == pytest.approx(0.4)
    assert layout.multi_record_column_gap_ratio == pytest.approx(0.2)
    assert layout.multi_record_row_gap_ratio == pytest.approx(0.12)
    assert options.output.plot_title_position == "top"
    assert options.plot_title_font_size == pytest.approx(30.0)


@pytest.mark.circular
def test_circular_cli_multi_record_canvas_rejects_removed_sqrt_alias(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    records = [_build_record("cli_a", 20), _build_record("cli_b", 220)]
    calls: dict[str, int] = {"single": 0, "multi": 0, "save": 0}
    captured_kwargs: dict[str, Any] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: records)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_single(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["single"] += 1
        return Drawing(filename=str(tmp_path / "single.svg"))

    def fake_multi(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["multi"] += 1
        captured_kwargs.update(_kwargs)
        return Drawing(filename=str(tmp_path / "multi.svg"))

    def fake_save(
        *_args: Any,
        output_dir: str | None = None,
        output_prefix: str | None = None,
        **_kwargs: Any,
    ) -> list[str]:
        calls["save"] += 1
        return [str(Path(output_dir or ".") / f"{output_prefix}.svg")]

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_single)
    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)
    monkeypatch.setattr(request_render_module, "save_figure_to", fake_save)

    with pytest.raises(SystemExit) as exc_info:
        circular_cli_module.circular_main(
            [
                "--gbk",
                "dummy.gb",
                "--format",
                "svg",
                "--multi_record_canvas",
                "--multi_record_size_mode",
                "sqrt",
                "-o",
                str(tmp_path / "out"),
            ]
        )

    assert exc_info.value.code == 2
    assert calls == {"single": 0, "multi": 0, "save": 0}
    assert captured_kwargs == {}


@pytest.mark.circular
def test_circular_cli_multi_record_canvas_passes_positions(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    records = [
        _build_record("cli_a", 20),
        _build_record("cli_b", 220),
        _build_record("cli_c", 420),
    ]
    calls: dict[str, int] = {"single": 0, "multi": 0, "save": 0}
    captured_kwargs: dict[str, Any] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: records)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_single(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["single"] += 1
        return Drawing(filename=str(tmp_path / "single.svg"))

    def fake_multi(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["multi"] += 1
        captured_kwargs["layout"] = _kwargs["layout"]
        return Drawing(filename=str(tmp_path / "multi.svg"))

    def fake_save(
        *_args: Any,
        output_dir: str | None = None,
        output_prefix: str | None = None,
        **_kwargs: Any,
    ) -> list[str]:
        calls["save"] += 1
        return [str(Path(output_dir or ".") / f"{output_prefix}.svg")]

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_single)
    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)
    monkeypatch.setattr(request_render_module, "save_figure_to", fake_save)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--format",
            "svg",
            "--multi_record_canvas",
            "--multi_record_position",
            "#3@1",
            "--multi_record_position",
            "cli_a@2",
            "--multi_record_position",
            "#2@2",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert calls["single"] == 0
    assert calls["multi"] == 1
    assert calls["save"] == 1
    assert captured_kwargs["layout"].multi_record_positions == (
        "#3@1",
        "cli_a@2",
        "#2@2",
    )


@pytest.mark.circular
@pytest.mark.parametrize(
    "position",
    # `none@1` names a record whose ID is `none`, as Linear Record Order reads it (OV-3312).
    ["#1@", "@1", "#1@0", "#1@-1", "#1@abc", "#0@1", "#-1@1", "#+ 1@1", "selector_only"],
)
def test_circular_cli_rejects_invalid_multi_record_position(
    monkeypatch: pytest.MonkeyPatch,
    position: str,
) -> None:
    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: [_build_record("cli_a", 20)])
    with pytest.raises(SystemExit):
        circular_cli_module.circular_main(
            [
                "--gbk",
                "dummy.gb",
                "--format",
                "svg",
                "--multi_record_position",
                position,
            ]
        )


@pytest.mark.circular
@pytest.mark.parametrize(
    ("removed_option", "value"),
    [("--multi_record_row_pattern", "2,4"), ("--multi_record_order", "#2")],
)
def test_circular_cli_rejects_removed_multi_record_layout_options(
    monkeypatch: pytest.MonkeyPatch,
    removed_option: str,
    value: str,
) -> None:
    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: [_build_record("cli_a", 20)])
    with pytest.raises(SystemExit):
        circular_cli_module.circular_main(
            [
                "--gbk",
                "dummy.gb",
                "--format",
                "svg",
                removed_option,
                value,
            ]
        )


@pytest.mark.circular
def test_multi_record_positions_invalid_selector_raises_validation_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [_build_record("order_err_a", 20, length=1000), _build_record("order_err_b", 220, length=900)]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        _ = gb_record
        return _with_mock_circular_result(
            Drawing(
                filename="order_err.svg",
                size=("400px", "300px"),
                viewBox="0 0 400 300",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    with pytest.raises(ValidationError):
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                cfg=apply_config_overrides(None, None),
                selected_features_set=["CDS"],
                legend="none",
            ),
            layout=CircularMultiRecordOptions(
                multi_record_positions=["none@1", "#2@2"],
            ),
        )


@pytest.mark.circular
def test_multi_record_positions_with_duplicate_selector_raises_validation_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("row_err_a", 20, length=1000),
        _build_record("row_err_b", 220, length=900),
        _build_record("row_err_c", 420, length=800),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        _ = gb_record
        return _with_mock_circular_result(
            Drawing(
                filename="row_err.svg",
                size=("400px", "300px"),
                viewBox="0 0 400 300",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    with pytest.raises(ValidationError, match="specified more than once"):
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                cfg=apply_config_overrides(None, None),
                selected_features_set=["CDS"],
                legend="none",
            ),
            layout=CircularMultiRecordOptions(
                multi_record_positions=["#1@1", "#1@2", "#3@2"],
            ),
        )


@pytest.mark.circular
def test_multi_record_positions_with_missing_record_raises_validation_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("missing_row_a", 20, length=1000),
        _build_record("missing_row_b", 220, length=900),
        _build_record("missing_row_c", 420, length=800),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        _ = gb_record
        return _with_mock_circular_result(
            Drawing(
                filename="missing_row.svg",
                size=("400px", "300px"),
                viewBox="0 0 400 300",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    with pytest.raises(ValidationError, match="must include each loaded record exactly once"):
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                cfg=apply_config_overrides(None, None),
                selected_features_set=["CDS"],
                legend="none",
            ),
            layout=CircularMultiRecordOptions(
                multi_record_positions=["#1@1", "#2@2"],
            ),
        )


@pytest.mark.circular
def test_multi_record_positions_with_non_positive_row_raises_validation_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _build_record("row_err_a", 20, length=1000),
        _build_record("row_err_b", 220, length=900),
    ]

    def fake_single(gb_record: SeqRecord, _inputs: CircularAssemblyInputs, **_kwargs: Any) -> Drawing:
        _ = gb_record
        return _with_mock_circular_result(
            Drawing(
                filename="row_err.svg",
                size=("400px", "300px"),
                viewBox="0 0 400 300",
                debug=False,
            )
        )

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    with pytest.raises(ValidationError, match="positive integer row"):
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                cfg=apply_config_overrides(None, None),
                selected_features_set=["CDS"],
                legend="none",
            ),
            layout=CircularMultiRecordOptions(
                multi_record_positions=["#1@0", "#2@1"],
            ),
        )


@pytest.mark.circular
def test_circular_cli_without_multi_record_canvas_keeps_per_record_saves(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    records = [_build_record("cli_c", 20), _build_record("cli_d", 220)]
    calls: dict[str, int] = {"single": 0, "multi": 0, "save": 0}
    single_kwargs: list[dict[str, Any]] = []

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: records)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_single(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["single"] += 1
        single_kwargs.append(dict(_kwargs))
        return Drawing(filename=str(tmp_path / "single.svg"))

    def fake_multi(*_args: Any, **_kwargs: Any) -> Drawing:
        calls["multi"] += 1
        return Drawing(filename=str(tmp_path / "multi.svg"))

    def fake_save(
        *_args: Any,
        output_dir: str | None = None,
        output_prefix: str | None = None,
        **_kwargs: Any,
    ) -> list[str]:
        calls["save"] += 1
        return [str(Path(output_dir or ".") / f"{output_prefix}.svg")]

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_single)
    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)
    monkeypatch.setattr(request_render_module, "save_figure_to", fake_save)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--format",
            "svg",
            "--plot_title",
            "CLI Shared Title",
            "--plot_title_position",
            "top",
            "--plot_title_font_size",
            "30",
            "--keep_full_definition_with_plot_title",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert calls["single"] == len(records)
    assert calls["multi"] == 0
    assert calls["save"] == len(records)
    assert single_kwargs
    assert all(
        kwargs["options"].plot_title == "CLI Shared Title"
        for kwargs in single_kwargs
    )
    assert all(
        kwargs["options"].output.plot_title_position == "top"
        for kwargs in single_kwargs
    )
    assert all(
        kwargs["options"].plot_title_font_size == pytest.approx(30.0)
        for kwargs in single_kwargs
    )
    assert all(
        kwargs["options"].keep_full_definition_with_plot_title is True
        for kwargs in single_kwargs
    )


@pytest.mark.circular
def test_circular_cli_multi_record_canvas_passes_keep_full_definition_option(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    records = [_build_record("cli_a", 20), _build_record("cli_b", 220)]
    captured_kwargs: dict[str, Any] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: records)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "build_circular_diagram",
        lambda *_args, **_kwargs: Drawing(filename=str(tmp_path / "single.svg")),
    )

    def fake_multi(*_args: Any, **_kwargs: Any) -> Drawing:
        captured_kwargs["options"] = _kwargs["options"]
        return Drawing(filename=str(tmp_path / "multi.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_multi)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--format",
            "svg",
            "--multi_record_canvas",
            "--keep_full_definition_with_plot_title",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert captured_kwargs["options"].keep_full_definition_with_plot_title is True


@pytest.mark.circular
@pytest.mark.parametrize("ratio", ["0", "-0.1", "1.5"])
def test_circular_cli_rejects_invalid_multi_record_min_radius_ratio(ratio: str) -> None:
    with pytest.raises(SystemExit):
        circular_cli_module._get_args(
            [
                "--gbk",
                "dummy.gb",
                "--multi_record_min_radius_ratio",
                ratio,
            ]
        )


@pytest.mark.circular
@pytest.mark.parametrize("ratio", ["-0.1", "nan", "inf"])
def test_circular_cli_rejects_invalid_multi_record_column_gap_ratio(ratio: str) -> None:
    with pytest.raises(SystemExit):
        circular_cli_module._get_args(
            [
                "--gbk",
                "dummy.gb",
                "--multi_record_column_gap_ratio",
                ratio,
            ]
        )


@pytest.mark.circular
@pytest.mark.parametrize("ratio", ["-0.1", "nan", "inf"])
def test_circular_cli_rejects_invalid_multi_record_row_gap_ratio(ratio: str) -> None:
    with pytest.raises(SystemExit):
        circular_cli_module._get_args(
            [
                "--gbk",
                "dummy.gb",
                "--multi_record_row_gap_ratio",
                ratio,
            ]
        )


@pytest.mark.circular
def test_circular_cli_definition_layout_defaults() -> None:
    args = circular_cli_module._get_args(["--gbk", "dummy.gb"])
    assert args.plot_title is None
    assert args.multi_record_column_gap_ratio == pytest.approx(0.10)
    assert args.multi_record_row_gap_ratio == pytest.approx(0.05)
    assert args.plot_title_position == "none"
    assert args.plot_title_font_size is None
    assert args.keep_full_definition_with_plot_title is False


@pytest.mark.circular
def test_circular_cli_parses_keep_full_definition_option() -> None:
    args = circular_cli_module._get_args(
        ["--gbk", "dummy.gb", "--keep_full_definition_with_plot_title"]
    )
    assert args.keep_full_definition_with_plot_title is True


@pytest.mark.circular
def test_circular_cli_parses_tick_label_font_size_option() -> None:
    args = circular_cli_module._get_args(
        ["--gbk", "dummy.gb", "--tick_label_font_size", "18"]
    )
    assert args.tick_label_font_size == pytest.approx(18.0)


@pytest.mark.circular
@pytest.mark.parametrize("value", ["0", "-1"])
def test_circular_cli_rejects_invalid_tick_label_font_size(value: str, tmp_path: Path) -> None:
    # D-27: the typed configuration owns the font-size domain for every surface.
    record = Path(__file__).resolve().parent / "fixtures" / "regex_rules.gb"
    with pytest.raises(ValidationError, match="objects.ticks.tick_labels.font_size"):
        circular_cli_module.circular_main(
            ["--gbk", str(record), "-o", str(tmp_path / "out"), "-f", "svg",
             "--tick_label_font_size", value]
        )
    assert not (tmp_path / "out.svg").exists()


@pytest.mark.circular
@pytest.mark.parametrize(
    ("option", "value"),
    [
        ("--plot_title_position", "center"),
        ("--plot_title_position", "left"),
        ("--definition_position", "bottom"),
        ("--multi_record_title_mode", "shared"),
        ("--multi_record_definition_mode", "shared"),
        ("--shared_definition_position", "bottom"),
        ("--shared_definition_font_size", "30"),
    ],
)
def test_circular_cli_rejects_unsupported_definition_layout_options(
    option: str,
    value: str,
) -> None:
    with pytest.raises(SystemExit):
        circular_cli_module._get_args(
            [
                "--gbk",
                "dummy.gb",
                option,
                value,
            ]
        )


@pytest.mark.circular
def test_multi_record_default_hides_plot_title_and_keeps_record_summary_content() -> None:
    records = [
        _build_record_with_source(
            "rec_alpha",
            organism="Organism alpha",
            strain="Strain A",
            feature_start=20,
            length=1500,
        ),
        _build_record_with_source(
            "rec_beta",
            organism="Organism beta",
            strain="Strain B",
            feature_start=240,
            length=900,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}

    shared_groups = root.findall(".//svg:g[@id='plot_title']", ns)
    assert len(shared_groups) == 0

    for record in records:
        record_texts = _extract_group_texts(root, f"{record.id}_definition")
        assert record_texts
        assert record_texts[0] == record.id
        assert record.id in record_texts
        assert any(text.endswith("bp") for text in record_texts)
        assert any(text.endswith("% GC") for text in record_texts)
        assert record.features[0].qualifiers["organism"][0] not in record_texts
        assert record.features[0].qualifiers["strain"][0] not in record_texts
        record_font_sizes = _extract_group_font_sizes(root, f"{record.id}_definition")
        assert all(size == pytest.approx(18.0) for size in record_font_sizes)


@pytest.mark.circular
def test_multi_record_shared_record_summary_includes_replicon_when_available() -> None:
    records = [
        _build_record_with_source(
            "rec_chr",
            organism="Organism chr",
            strain="Strain chr",
            feature_start=20,
            length=1500,
            chromosome="1",
        ),
        _build_record_with_source(
            "rec_plasmid",
            organism="Organism plasmid",
            strain="Strain plasmid",
            feature_start=240,
            length=900,
            plasmid="pVNTG2",
        ),
        _build_record_with_source(
            "rec_no_replicon",
            organism="Organism none",
            strain="Strain none",
            feature_start=120,
            length=1000,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    expected_replicon_by_record = {
        "rec_chr": "Chromosome 1",
        "rec_plasmid": "pVNTG2",
    }
    for record in records:
        group_id = f"{record.id}_definition"
        record_texts = _extract_group_texts(root, group_id)
        assert record_texts
        assert any(text.endswith("bp") for text in record_texts)
        assert any(text.endswith("% GC") for text in record_texts)

        expected_replicon = expected_replicon_by_record.get(record.id)
        if expected_replicon is not None:
            assert record_texts[0] == expected_replicon
            assert record_texts[1] == record.id
            record_font_weights = _extract_group_font_weights(root, group_id)
            assert record_font_weights[0] == "bold"
        else:
            # No replicon qualifier: keep current summary fallback (accession first).
            assert record_texts[0] == record.id


@pytest.mark.circular
def test_plot_title_font_size_override_only_changes_plot_title() -> None:
    records = [
        _build_record_with_source(
            "rec_font_a",
            organism="Organism font A",
            strain="Strain A",
            feature_start=20,
            length=1500,
        ),
        _build_record_with_source(
            "rec_font_b",
            organism="Organism font B",
            strain="Strain B",
            feature_start=240,
            length=900,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="top",
            cfg=apply_config_overrides(None, {"objects.definition.circular.plot_title_font_size": 30}),
        ),
    )
    root = ET.fromstring(canvas.tostring())

    plot_title_font_sizes = _extract_group_font_sizes(root, "plot_title")
    assert plot_title_font_sizes == [30.0]
    shared_font_weights = _extract_group_font_weights(root, "plot_title")
    assert shared_font_weights == ["normal"]

    for record in records:
        record_font_sizes = _extract_group_font_sizes(root, f"{record.id}_definition")
        assert all(size == pytest.approx(18.0) for size in record_font_sizes)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("organism", "strain", "expected_shared"),
    [
        ("Species only", "", "Species only"),
        ("", "Strain only", "Strain only"),
    ],
)
def test_plot_title_single_line_with_missing_species_or_strain(
    organism: str,
    strain: str,
    expected_shared: str,
) -> None:
    records = [
        _build_record_with_source(
            "rec_partial_a",
            organism=organism,
            strain=strain,
            length=1000,
        ),
        _build_record_with_source(
            "rec_partial_b",
            organism="Other species",
            strain="Other strain",
            length=800,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="top",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    shared_texts = _extract_group_texts(root, "plot_title")
    assert shared_texts == [expected_shared]


@pytest.mark.circular
def test_plot_title_position_moves_shared_group_vertically() -> None:
    records = [
        _build_record_with_source(
            "rec_top_bottom_a",
            organism="Organism top bottom A",
            strain="Strain A",
            length=1300,
        ),
        _build_record_with_source(
            "rec_top_bottom_b",
            organism="Organism top bottom B",
            strain="Strain B",
            length=700,
        ),
    ]

    none_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="none",
        ),
    )
    top_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="top",
        ),
    )
    bottom_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="bottom",
        ),
    )

    none_root = ET.fromstring(none_canvas.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}
    assert none_root.findall(".//svg:g[@id='plot_title']", ns) == []

    y_top = _extract_group_translate_y(ET.fromstring(top_canvas.tostring()), "plot_title")
    y_bottom = _extract_group_translate_y(
        ET.fromstring(bottom_canvas.tostring()),
        "plot_title",
    )

    assert y_top < y_bottom


@pytest.mark.circular
def test_single_record_bottom_plot_title_uses_summary_center_definition() -> None:
    record = _build_record_with_source(
        "single_shared_bottom",
        organism="Single shared organism",
        strain="Single shared strain",
        length=1200,
        chromosome="1",
    )

    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="bottom",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    assert _extract_group_texts(root, "plot_title") == ["Single shared organism Single shared strain"]
    record_texts = _extract_group_texts(root, f"{record.id}_definition")
    assert record_texts[:2] == ["Chromosome 1", record.id]
    assert any(text.endswith("bp") for text in record_texts)
    assert any(text.endswith("% GC") for text in record_texts)
    assert "Single shared organism" not in record_texts
    assert "Single shared strain" not in record_texts

    axis_center_y, definition_center_y = _extract_single_axis_and_definition_center_y(
        root,
        record_id=record.id,
    )
    assert definition_center_y == pytest.approx(axis_center_y, abs=1.1)


@pytest.mark.circular
@pytest.mark.parametrize("plot_title_position", ["top", "bottom"])
def test_single_record_plot_title_clears_external_labels(
    plot_title_position: str,
) -> None:
    record = next(SeqIO.parse(Path("tests/test_inputs/HmmtDNA.gbk"), "genbank"))
    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.strandedness": False,
                    "canvas.circular.track_type": "middle",
                    "labels.circular.scope": "outer",
                    "objects.definition.circular.font_size": 18,
                },
            ),
            selected_features_set=["CDS", "tRNA", "rRNA"],
            legend="right",
            plot_title="Precomputed TLOSATX rings around Homo sapiens mtDNA",
            plot_title_position=plot_title_position,
        ),
    )
    root = ET.fromstring(canvas.tostring())
    metadata = _composition_metadata(root)
    _primary_left, primary_top, _primary_right, primary_bottom = (
        _composition_item_bounds(metadata, "primary")
    )
    _title_left, title_top, _title_right, title_bottom = (
        _composition_item_bounds(metadata, "title")
    )

    if plot_title_position == "top":
        assert primary_top - title_bottom >= 20.0 - 1e-6
    else:
        assert title_top - primary_bottom >= 20.0 - 1e-6


@pytest.mark.circular
def test_single_record_plot_title_can_keep_full_center_definition() -> None:
    record = _build_record_with_source(
        "single_shared_full_definition",
        organism="Single shared organism",
        strain="Single shared strain",
        length=1200,
        chromosome="1",
    )

    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="top",
            keep_full_definition_with_plot_title=True,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    assert _extract_group_texts(root, "plot_title") == ["Single shared organism Single shared strain"]
    record_texts = _extract_group_texts(root, f"{record.id}_definition")
    assert "Single shared organism" in record_texts
    assert "Single shared strain" in record_texts
    assert any(text.endswith("bp") for text in record_texts)
    assert any(text.endswith("% GC") for text in record_texts)

    axis_center_y, definition_center_y = _extract_single_axis_and_definition_center_y(
        root,
        record_id=record.id,
    )
    assert definition_center_y == pytest.approx(axis_center_y, abs=1.1)


@pytest.mark.circular
def test_single_record_custom_plot_title_overrides_default_when_visible() -> None:
    record = _build_record_with_source(
        "single_custom_title",
        organism="Default single organism",
        strain="Default single strain",
        length=1200,
    )

    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title="Custom Circular Title",
            plot_title_position="top",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    assert _extract_group_texts(root, "plot_title") == ["Custom Circular Title"]
    record_texts = _extract_group_texts(root, f"{record.id}_definition")
    assert record_texts[0] == record.id
    assert any(text.endswith("bp") for text in record_texts)
    assert any(text.endswith("% GC") for text in record_texts)
    assert "Default single organism" not in record_texts
    assert "Default single strain" not in record_texts


@pytest.mark.circular
def test_single_record_plot_title_keeps_plain_text_around_inline_italics() -> None:
    record = _build_record_with_source(
        "single_mixed_content_title",
        organism="Default single organism",
        strain="Default single strain",
        length=1200,
    )
    plot_title = (
        "Erythromycin A biosynthetic gene cluster from "
        "<i>Saccharopolyspora erythraea</i>"
    )

    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title=plot_title,
            plot_title_position="top",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    assert _extract_group_texts(root, "plot_title") == [
        "Erythromycin A biosynthetic gene cluster from Saccharopolyspora erythraea"
    ]
    assert _extract_group_italic_tspan_texts(root, "plot_title") == ["Saccharopolyspora erythraea"]


@pytest.mark.circular
def test_single_record_hidden_plot_title_ignores_custom_title_and_keeps_full_definition() -> None:
    record = _build_record_with_source(
        "single_layout",
        organism="Single organism",
        strain="Single strain",
        length=1200,
    )

    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title="Hidden Circular Title",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}

    assert root.findall(".//svg:g[@id='plot_title']", ns) == []
    record_texts = _extract_group_texts(root, f"{record.id}_definition")
    assert "Single organism" in record_texts
    assert "Single strain" in record_texts


@pytest.mark.circular
@pytest.mark.parametrize(
    ("plot_title_position", "keep_full_definition_with_plot_title"),
    [
        ("none", False),
        ("top", False),
        ("bottom", False),
        ("top", True),
        ("bottom", True),
    ],
)
def test_multi_record_center_definition_aligns_with_record_axis(
    plot_title_position: str,
    keep_full_definition_with_plot_title: bool,
) -> None:
    records = [
        _build_record_with_source(
            "center_align_a",
            organism="Center align A",
            strain="Strain A",
            length=1400,
        ),
        _build_record_with_source(
            "center_align_b",
            organism="Center align B",
            strain="Strain B",
            length=900,
        ),
        _build_record_with_source(
            "center_align_c",
            organism="Center align C",
            strain="Strain C",
            length=700,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position=plot_title_position,
            keep_full_definition_with_plot_title=keep_full_definition_with_plot_title,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    for index, record in enumerate(records):
        axis_center_y, definition_center_y = _extract_record_axis_and_definition_center_y(
            root,
            record_index=index,
            record_id=record.id,
        )
    assert definition_center_y == pytest.approx(axis_center_y, abs=1.1)


@pytest.mark.circular
def test_single_record_legend_top_bottom_positions_expand_and_move() -> None:
    record = _build_record_with_source(
        "legend_top_bottom_single",
        organism="Single legend organism",
        strain="Single legend strain",
        length=1400,
    )

    top_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="top",
        ),
    )
    left_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="left",
        ),
    )
    bottom_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="bottom",
        ),
    )
    none_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )

    top_root = ET.fromstring(top_canvas.tostring())
    left_root = ET.fromstring(left_canvas.tostring())
    bottom_root = ET.fromstring(bottom_canvas.tostring())
    none_root = ET.fromstring(none_canvas.tostring())

    top_x, top_y = _extract_group_translate_xy(top_root, "legend")
    bottom_x, bottom_y = _extract_group_translate_xy(bottom_root, "legend")
    left_y = _extract_group_translate_y(left_root, "legend")

    assert top_x != 0.0 or top_y != 0.0
    assert bottom_x != 0.0 or bottom_y != 0.0
    assert top_y < left_y < bottom_y

    none_height = _extract_viewbox_height(none_root)
    top_height = _extract_viewbox_height(top_root)
    bottom_height = _extract_viewbox_height(bottom_root)
    assert top_height > none_height
    assert bottom_height > none_height


@pytest.mark.circular
@pytest.mark.parametrize(
    ("legend_position", "show_labels", "track_type"),
    [
        ("top", False, "tuckin"),
        ("bottom", False, "tuckin"),
        ("top", True, "spreadout"),
        ("bottom", True, "spreadout"),
    ],
)
def test_single_record_top_bottom_legend_centers_between_edge_and_content(
    legend_position: str,
    show_labels: bool,
    track_type: str,
) -> None:
    record = _build_dense_record_with_source(
        f"legend_midpoint_{legend_position}_{track_type}_{'labels' if show_labels else 'nolabels'}",
        organism="Legend midpoint organism",
        strain="Legend midpoint strain",
        length=2600,
    )
    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            selected_features_set=["CDS", "rRNA", "tRNA"],
            legend=legend_position,
            cfg=apply_config_overrides(None, {
                "labels.circular.scope": "outer" if show_labels else "none",
                "canvas.circular.track_type": track_type,
            }),
        ),
    )
    root = ET.fromstring(canvas.tostring())
    metadata = _composition_metadata(root)
    _primary_left, primary_top, _primary_right, primary_bottom = (
        _composition_item_bounds(metadata, "primary")
    )
    _legend_left, legend_top, _legend_right, legend_bottom = (
        _composition_item_bounds(metadata, "legend")
    )
    if legend_position == "top":
        assert primary_top - legend_bottom == pytest.approx(24.0, abs=1e-6)
    else:
        assert legend_top - primary_bottom == pytest.approx(24.0, abs=1e-6)


@pytest.mark.circular
def test_multi_record_legend_top_bottom_positions_expand_and_move() -> None:
    records = [
        _build_record_with_source(
            "legend_grid_top_bottom_a",
            organism="Legend grid A",
            strain="Strain A",
            length=1300,
        ),
        _build_record_with_source(
            "legend_grid_top_bottom_b",
            organism="Legend grid B",
            strain="Strain B",
            length=900,
        ),
    ]

    top_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="top",
        ),
    )
    left_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="left",
        ),
    )
    bottom_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="bottom",
        ),
    )
    none_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )

    top_root = ET.fromstring(top_canvas.tostring())
    left_root = ET.fromstring(left_canvas.tostring())
    bottom_root = ET.fromstring(bottom_canvas.tostring())
    none_root = ET.fromstring(none_canvas.tostring())

    _, top_y = _extract_group_translate_xy(top_root, "legend")
    left_y = _extract_group_translate_y(left_root, "legend")
    _, bottom_y = _extract_group_translate_xy(bottom_root, "legend")
    assert top_y < left_y < bottom_y

    none_height = _extract_viewbox_height(none_root)
    top_height = _extract_viewbox_height(top_root)
    bottom_height = _extract_viewbox_height(bottom_root)
    assert top_height > none_height
    assert bottom_height > none_height


@pytest.mark.circular
def test_multi_record_top_legend_keeps_minimum_top_padding() -> None:
    records = [
        _build_record_with_source(
            "legend_top_padding_a",
            organism="Legend top padding A",
            strain="Strain A",
            length=1300,
        ),
        _build_record_with_source(
            "legend_top_padding_b",
            organism="Legend top padding B",
            strain="Strain B",
            length=900,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="top",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    metadata = _composition_metadata(root)
    _legend_left, legend_top, _legend_right, _legend_bottom = (
        _composition_item_bounds(metadata, "legend")
    )
    assert legend_top == pytest.approx(16.0, abs=1e-6)


@pytest.mark.circular
def test_multi_record_bottom_plot_title_stays_below_legend() -> None:
    records = [
        _build_record_with_source(
            "legend_bottom_shared_a",
            organism="Legend bottom shared A",
            strain="Strain A",
            length=1300,
        ),
        _build_record_with_source(
            "legend_bottom_shared_b",
            organism="Legend bottom shared B",
            strain="Strain B",
            length=900,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="bottom",
            plot_title_position="bottom",
            keep_full_definition_with_plot_title=True,
        ),
    )
    root = ET.fromstring(canvas.tostring())
    metadata = _composition_metadata(root)
    _legend_left, _legend_top, _legend_right, legend_bottom = (
        _composition_item_bounds(metadata, "legend")
    )
    _title_left, title_top, _title_right, _title_bottom = (
        _composition_item_bounds(metadata, "title")
    )
    assert title_top - legend_bottom == pytest.approx(20.0, abs=1e-6)


@pytest.mark.circular
def test_single_record_bottom_plot_title_stays_below_legend() -> None:
    record = _build_record_with_source(
        "single_bottom_shared",
        organism="Single bottom shared",
        strain="Strain shared",
        length=1300,
    )

    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="bottom",
            plot_title_position="bottom",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    metadata = _composition_metadata(root)
    _legend_left, _legend_top, _legend_right, legend_bottom = (
        _composition_item_bounds(metadata, "legend")
    )
    _title_left, title_top, _title_right, _title_bottom = (
        _composition_item_bounds(metadata, "title")
    )
    assert title_top - legend_bottom == pytest.approx(20.0, abs=1e-6)


@pytest.mark.circular
def test_multi_record_custom_plot_title_overrides_default_shared_title() -> None:
    records = [
        _build_record_with_source(
            "custom_shared_a",
            organism="Custom shared A",
            strain="Strain A",
            length=1300,
        ),
        _build_record_with_source(
            "custom_shared_b",
            organism="Custom shared B",
            strain="Strain B",
            length=900,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title="Custom Shared Plot Title",
            plot_title_position="top",
        ),
    )
    root = ET.fromstring(canvas.tostring())

    assert _extract_group_texts(root, "plot_title") == ["Custom Shared Plot Title"]


@pytest.mark.circular
@pytest.mark.parametrize("legend_position", ["left", "right"])
def test_multi_record_left_right_plot_title_bottom_keeps_margins(
    legend_position: str,
) -> None:
    records = [
        _build_record_with_source(
            "legend_side_shared_a",
            organism="Legend side shared A",
            strain="Strain A",
            length=1300,
        ),
        _build_record_with_source(
            "legend_side_shared_b",
            organism="Legend side shared B",
            strain="Strain B",
            length=900,
        ),
    ]

    baseline_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend=legend_position,
            plot_title_position="none",
        ),
    )
    baseline_root = ET.fromstring(baseline_canvas.tostring())

    bottom_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend=legend_position,
            plot_title_position="bottom",
        ),
    )
    bottom_root = ET.fromstring(bottom_canvas.tostring())
    bottom_height = _extract_viewbox_height(bottom_root)
    baseline_primary = _composition_item_bounds(
        _composition_metadata(baseline_root),
        "primary",
    )
    metadata = _composition_metadata(bottom_root)
    primary = _composition_item_bounds(metadata, "primary")
    title = _composition_item_bounds(metadata, "title")

    assert primary == pytest.approx(baseline_primary, abs=1e-6)
    assert title[1] - primary[3] == pytest.approx(20.0, abs=1e-6)
    assert bottom_height - title[3] == pytest.approx(16.0, abs=1e-6)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("side_position", "corner_position"),
    [("left", "upper_left"), ("right", "upper_right")],
)
def test_single_record_side_legend_matches_upper_corner_edge_margin(
    side_position: str,
    corner_position: str,
) -> None:
    record = _build_multi_feature_record_with_source(
        f"single_side_margin_{side_position}",
        organism="Single side legend organism",
        strain="Single side legend strain",
        length=2600,
    )
    selected_features = ["CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]

    side_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=selected_features,
            legend=side_position,
        ),
    )
    corner_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=selected_features,
            legend=corner_position,
        ),
    )

    side_root = ET.fromstring(side_canvas.tostring())
    corner_root = ET.fromstring(corner_canvas.tostring())

    viewbox_width = _extract_viewbox_width(side_root)
    legend_left, legend_right = _extract_legend_horizontal_bounds(side_root)
    corner_top, _corner_bottom = _extract_legend_vertical_bounds(corner_root)

    side_edge_margin = legend_left if side_position == "left" else viewbox_width - legend_right
    # The legend bounds are read from path data (PATH_ROUNDING).
    assert side_edge_margin == pytest.approx(corner_top, abs=PATH_ROUNDING)
    assert legend_left >= -PATH_ROUNDING
    assert legend_right <= viewbox_width + PATH_ROUNDING


@pytest.mark.circular
@pytest.mark.parametrize(
    ("side_position", "corner_position"),
    [("left", "upper_left"), ("right", "upper_right")],
)
def test_multi_record_side_legend_matches_upper_corner_edge_margin(
    side_position: str,
    corner_position: str,
) -> None:
    records = [
        _build_multi_feature_record_with_source(
            f"multi_side_margin_{side_position}_a",
            organism="Multi side legend A",
            strain="Strain A",
            length=2600,
        ),
        _build_multi_feature_record_with_source(
            f"multi_side_margin_{side_position}_b",
            organism="Multi side legend B",
            strain="Strain B",
            length=2100,
        ),
    ]
    selected_features = ["CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]

    side_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=selected_features,
            legend=side_position,
        ),
    )
    corner_canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=selected_features,
            legend=corner_position,
        ),
    )

    side_root = ET.fromstring(side_canvas.tostring())
    corner_root = ET.fromstring(corner_canvas.tostring())

    viewbox_width = _extract_viewbox_width(side_root)
    legend_left, legend_right = _extract_legend_horizontal_bounds(side_root)
    corner_top, _corner_bottom = _extract_legend_vertical_bounds(corner_root)

    side_edge_margin = legend_left if side_position == "left" else viewbox_width - legend_right
    # The legend bounds are read from path data (PATH_ROUNDING).
    assert side_edge_margin == pytest.approx(corner_top, abs=PATH_ROUNDING)
    assert legend_left >= -PATH_ROUNDING
    assert legend_right <= viewbox_width + PATH_ROUNDING


def _axis_circle_squares(root: ET.Element) -> list[tuple[float, float, float, float]]:
    """The canvas bounds of each record's axis circle, through every translate above it."""
    ns = {"svg": "http://www.w3.org/2000/svg"}
    parents = {child: parent for parent in root.iter() for child in parent}
    squares: list[tuple[float, float, float, float]] = []
    for circle in root.findall(".//svg:g[@id]/svg:circle", ns):
        group = parents[circle]
        if not str(group.attrib["id"]).startswith("Axis"):
            continue
        x = float(circle.attrib.get("cx", 0.0))
        y = float(circle.attrib.get("cy", 0.0))
        node: ET.Element | None = group
        while node is not None:
            assert "rotate" not in node.attrib.get("transform", "")
            dx, dy = _parse_translate(node.attrib.get("transform", ""))
            x, y = x + dx, y + dy
            node = parents.get(node)
        radius = float(circle.attrib["r"])
        squares.append((x - radius, y - radius, x + radius, y + radius))
    return squares


def _legend_canvas_root(position: str, record_count: int | None) -> ET.Element:
    """A Circular canvas without labels: one record alone (``None``) or a grid."""
    records = [
        _build_multi_feature_record_with_source(
            f"legend_obstacles_{index}",
            organism=f"Legend obstacle organism {index}",
            strain=f"Strain {index}",
            length=2600 - (500 * index),
        )
        for index in range(record_count or 1)
    ]
    options: dict[str, Any] = {
        "cfg": apply_config_overrides(None, {"labels.circular.scope": "none"}),
        "selected_features_set": ["CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"],
        "legend": position,
    }
    canvas = (
        diagram_api_module.assemble_circular_diagram_from_record(records[0], CircularAssemblyInputs(**options))
        if record_count is None
        else assemble_circular_diagram_from_records(records, CircularAssemblyInputs(**options))
    )
    return ET.fromstring(canvas.tostring())


@pytest.mark.circular
@pytest.mark.parametrize("record_count", [None, 1, 2], ids=["single", "grid-1", "grid-2"])
@pytest.mark.parametrize("corner", ["upper_left", "upper_right", "lower_left", "lower_right"])
def test_corner_legend_clears_every_record(corner: str, record_count: int | None) -> None:
    root = _legend_canvas_root(corner, record_count)
    legend = _composition_item_bounds(_composition_metadata(root), "legend")
    squares = _axis_circle_squares(root)

    assert len(squares) == (record_count or 1)
    for square in squares:
        assert (
            legend[2] <= square[0] or square[2] <= legend[0]
            or legend[3] <= square[1] or square[3] <= legend[1]
        ), f"the {corner} Legend {legend} overlaps a record's axis circle {square}"


@pytest.mark.circular
@pytest.mark.parametrize("record_count", [None, 2], ids=["single", "grid-2"])
def test_overlay_obstacles_do_not_depend_on_the_legend_position(record_count: int | None) -> None:
    """The Web re-places a drawn Legend from these obstacles, also from a side to a corner."""

    def local_obstacles(position: str) -> list[tuple[float, ...]]:
        metadata = _composition_metadata(_legend_canvas_root(position, record_count))
        primary = metadata["primary"]["finalBounds"]
        return sorted(
            tuple(
                round(value, 6)
                for value in (
                    obstacle["x"] - primary["x"],
                    obstacle["y"] - primary["y"],
                    obstacle["width"],
                    obstacle["height"],
                )
            )
            for obstacle in metadata["overlayObstacles"]
        )

    corner = local_obstacles("upper_left")
    assert corner
    for position in ("right", "bottom", "none", "lower_right"):
        assert local_obstacles(position) == corner, position


_LONG_PLOT_TITLE = "Escherichia coli O157:H7 str. Sakai chromosome and plasmids"


def _boxes_overlap(
    first: tuple[float, float, float, float],
    second: tuple[float, float, float, float],
) -> bool:
    return (
        first[0] < second[2] and second[0] < first[2]
        and first[1] < second[3] and second[1] < first[3]
    )


@pytest.mark.circular
@pytest.mark.parametrize(
    ("track_type", "corner"),
    [("spreadout", "upper_left"), ("middle", "lower_left"), ("tuckin", "upper_right"), ("middle", "lower_right")],
)
def test_corner_legend_keeps_its_corner_height_on_a_real_figure(
    tmp_path: Path, track_type: str, corner: str
) -> None:
    """Lambda without labels: the Legend does not fit beside the ring in its corner, so it moves sideways at the
    corner's height and the canvas grows sideways, never above or below the circle (PD-OI-2224)."""
    output = tmp_path / "lambda"
    circular_cli_module.circular_main(
        ["--gbk", "tests/test_inputs/NC_001416.gb", "--track_type", track_type, "-l", corner,
         "-f", "svg", "-o", str(output)]
    )
    root = ET.parse(f"{output}.svg").getroot()
    metadata = _composition_metadata(root)
    primary = _composition_item_bounds(metadata, "primary")
    legend = _composition_item_bounds(metadata, "legend")
    if corner.startswith("upper"):
        assert legend[1] == pytest.approx(primary[1])
    else:
        assert legend[3] == pytest.approx(primary[3])
    clearance = DEFAULT_COMPOSITION_SPACING.overlay_clearance_px
    for obstacle in metadata["overlayObstacles"]:
        box = (obstacle["x"], obstacle["y"], obstacle["x"] + obstacle["width"], obstacle["y"] + obstacle["height"])
        grown = (box[0] - clearance, box[1] - clearance, box[2] + clearance, box[3] + clearance)
        assert not _boxes_overlap(legend, grown), f"Legend {legend} within {clearance} px of {box}"
    edge = DEFAULT_COMPOSITION_SPACING.edge_padding_px
    assert float(root.attrib["height"].removesuffix("px")) == pytest.approx(primary[3] - primary[1] + 2 * edge)


@pytest.mark.circular
@pytest.mark.parametrize("grid", [False, True], ids=["single", "grid-3"])
@pytest.mark.parametrize(
    ("corner", "title_position"),
    [("upper_left", "top"), ("lower_right", "bottom")],
)
def test_title_keeps_its_gap_when_a_corner_legend_moves_sideways(
    corner: str, title_position: str, grid: bool
) -> None:
    """A corner Legend with no room in its corner moves sideways at its corner's height, never onto the title's side,
    so the title keeps its gap from the records and stays clear of the Legend (OV-1605, PD-OI-2224)."""
    names = ("NC_001416.gb", "NC_005856.1.gb", "NC_005859.1.gb") if grid else ("NC_001416.gb",)
    records = [next(SeqIO.parse(Path("tests/test_inputs") / name, "genbank")) for name in names]
    # A 20 px Legend is too large for the records' corner, so the planner grows the canvas for it.
    legend_font_size = {"objects.legends.font_size.long": 20.0, "objects.legends.font_size.short": 20.0}
    options: dict[str, Any] = {
        "cfg": apply_config_overrides(None, legend_font_size),
        "legend": corner,
        "plot_title": _LONG_PLOT_TITLE,
        "plot_title_position": title_position,
    }
    canvas = (
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                **options,
            ),
            layout=CircularMultiRecordOptions(
                multi_record_positions=["#1@1", "#2@2", "#3@3"],
            ),
        )
        if grid
        else diagram_api_module.assemble_circular_diagram_from_record(records[0], CircularAssemblyInputs(**options))
    )
    metadata = _composition_metadata(ET.fromstring(canvas.tostring()))
    primary = _composition_item_bounds(metadata, "primary")
    legend = _composition_item_bounds(metadata, "legend")
    title = _composition_item_bounds(metadata, "title")

    if title_position == "top":
        assert legend[1] == pytest.approx(primary[1])
        gap = primary[1] - title[3]
    else:
        assert legend[3] == pytest.approx(primary[3])
        gap = title[1] - primary[3]
    # The Legend does not fit inside the records' corner, so the canvas grew sideways for it.
    assert legend[0] < primary[0] if corner.endswith("left") else legend[2] > primary[2]
    assert gap == pytest.approx(DEFAULT_COMPOSITION_SPACING.title_gap_px)
    assert not _boxes_overlap(title, legend), f"title {title} overlaps the Legend {legend}"


@pytest.mark.circular
def test_circular_top_legend_uses_horizontal_entry_layout() -> None:
    record = SeqRecord(Seq("A" * 1600), id="legend_layout_top")
    record.features = [
        SeqFeature(
            FeatureLocation(0, 1600, strand=1),
            type="source",
            qualifiers={"organism": ["Legend layout"], "strain": ["Layout"]},
        ),
        SeqFeature(
            FeatureLocation(50, 200, strand=1),
            type="CDS",
            qualifiers={"product": ["protein_cds"]},
        ),
        SeqFeature(
            FeatureLocation(350, 460, strand=1),
            type="tRNA",
            qualifiers={"product": ["protein_trna"]},
        ),
        SeqFeature(
            FeatureLocation(700, 920, strand=1),
            type="rRNA",
            qualifiers={"product": ["protein_rrna"]},
        ),
    ]

    top_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS", "tRNA", "rRNA"],
            legend="top",
        ),
    )
    right_canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS", "tRNA", "rRNA"],
            legend="right",
        ),
    )

    top_texts = _extract_legend_text_transforms(ET.fromstring(top_canvas.tostring()))
    right_texts = _extract_legend_text_transforms(ET.fromstring(right_canvas.tostring()))
    assert len(top_texts) >= 2
    assert len(right_texts) >= 2

    top_unique_y = {round(y, 3) for _, y, _ in top_texts}
    right_unique_y = {round(y, 3) for _, y, _ in right_texts}
    assert len(top_unique_y) < len(top_texts)
    assert len(right_unique_y) == len(right_texts)


@pytest.mark.circular
@pytest.mark.parametrize("legend_position", ["top", "bottom"])
def test_single_record_top_bottom_legend_centers_each_wrapped_row(
    legend_position: str,
) -> None:
    record = _build_multi_feature_record_with_source(
        f"single_legend_center_{legend_position}",
        organism="Legend row center organism",
        strain="Legend row center strain",
        length=2600,
    )
    selected_features = ["CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]

    canvas = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=selected_features,
            legend=legend_position,
        ),
    )
    root = ET.fromstring(canvas.tostring())
    row_centers = _extract_horizontal_legend_row_centers(root)

    assert len(row_centers) >= 2
    expected_center = row_centers[0][1]
    for _row_y, center_x in row_centers[1:]:
        assert center_x == pytest.approx(expected_center, abs=5.0)


@pytest.mark.circular
@pytest.mark.parametrize("legend_position", ["top", "bottom"])
def test_multi_record_top_bottom_legend_centers_each_wrapped_row(
    legend_position: str,
) -> None:
    records = [
        _build_multi_feature_record_with_source(
            "multi_legend_center_a",
            organism="Multi legend center A",
            strain="Strain A",
            length=2600,
        ),
        _build_multi_feature_record_with_source(
            "multi_legend_center_b",
            organism="Multi legend center B",
            strain="Strain B",
            length=2100,
        ),
    ]
    for record in records:
        # Two halves of different GC, so the GC tracks draw their Legend rows (a flat track draws none).
        record.seq = Seq("A" * (len(record.seq) // 2) + "G" * (len(record.seq) - len(record.seq) // 2))
    selected_features = ["CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=selected_features,
            legend=legend_position,
        ),
    )
    root = ET.fromstring(canvas.tostring())
    row_centers = _extract_horizontal_legend_row_centers(root)

    assert len(row_centers) >= 2
    expected_center = row_centers[0][1]
    for _row_y, center_x in row_centers[1:]:
        assert center_x == pytest.approx(expected_center, abs=2.0)


@pytest.mark.circular
def test_multi_record_visible_plot_title_uses_default_shared_title_when_blank() -> None:
    records = [
        _build_record_with_source(
            "legacy_a",
            organism="Legacy organism A",
            strain="Legacy strain A",
            length=1400,
        ),
        _build_record_with_source(
            "legacy_b",
            organism="Legacy organism B",
            strain="Legacy strain B",
            length=800,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="top",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    assert _extract_group_texts(root, "plot_title") == ["Legacy organism A Legacy strain A"]

    for record in records:
        record_texts = _extract_group_texts(root, f"{record.id}_definition")
        assert record.features[0].qualifiers["organism"][0] not in record_texts
        assert record.features[0].qualifiers["strain"][0] not in record_texts


@pytest.mark.circular
def test_multi_record_plot_title_can_keep_full_definitions() -> None:
    records = [
        _build_record_with_source(
            "legacy_full_a",
            organism="Legacy organism A",
            strain="Legacy strain A",
            length=1400,
        ),
        _build_record_with_source(
            "legacy_full_b",
            organism="Legacy organism B",
            strain="Legacy strain B",
            length=800,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="top",
            keep_full_definition_with_plot_title=True,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    assert _extract_group_texts(root, "plot_title") == ["Legacy organism A Legacy strain A"]
    for record in records:
        record_texts = _extract_group_texts(root, f"{record.id}_definition")
        assert record.features[0].qualifiers["organism"][0] in record_texts
        assert record.features[0].qualifiers["strain"][0] in record_texts


@pytest.mark.circular
def test_multi_record_hidden_plot_title_keeps_summary_when_keep_full_enabled() -> None:
    records = [
        _build_record_with_source(
            "legacy_none_a",
            organism="Legacy organism A",
            strain="Legacy strain A",
            length=1400,
        ),
        _build_record_with_source(
            "legacy_none_b",
            organism="Legacy organism B",
            strain="Legacy strain B",
            length=800,
        ),
    ]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=["CDS"],
            legend="none",
            plot_title_position="none",
            keep_full_definition_with_plot_title=True,
        ),
    )
    root = ET.fromstring(canvas.tostring())

    for record in records:
        record_texts = _extract_group_texts(root, f"{record.id}_definition")
        assert record.features[0].qualifiers["organism"][0] not in record_texts
        assert record.features[0].qualifiers["strain"][0] not in record_texts


@pytest.mark.circular
def test_build_circular_diagram_passes_plot_title_position_option(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    record = _build_record("build_options_record", 30)
    captured_kwargs: dict[str, Any] = {}

    def fake_single(_record: SeqRecord, inputs: CircularAssemblyInputs, **kwargs: Any) -> Drawing:
        captured_kwargs.update(vars(inputs), **kwargs)
        return Drawing(filename="dummy.svg")

    monkeypatch.setattr(
        diagram_api_module,
        "assemble_circular_diagram_from_record",
        fake_single,
    )

    diagram_api_module.build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            plot_title="Build Shared Title",
            plot_title_font_size=28,
            keep_full_definition_with_plot_title=True,
            output=CircularOutputOptions(plot_title_position="bottom"),
        ),
    )

    assert captured_kwargs["plot_title"] == "Build Shared Title"
    assert captured_kwargs["plot_title_font_size"] == pytest.approx(28.0)
    assert captured_kwargs["plot_title_position"] == "bottom"
    assert captured_kwargs["keep_full_definition_with_plot_title"] is True


def test_direct_bounds_grid_packs_unequal_rows_with_exact_visible_gaps() -> None:
    bounds = (
        diagram_api_module.Aabb(10.0, 20.0, 110.0, 100.0),
        diagram_api_module.Aabb(-20.0, -5.0, 30.0, 45.0),
        diagram_api_module.Aabb(5.0, 10.0, 85.0, 70.0),
    )

    layout = diagram_api_module._pack_circular_record_bounds(
        bounds,
        [2, 1],
        column_gap_px=12.0,
        row_gap_px=7.0,
    )
    placed = tuple(
        bound.translated(*translation)
        for bound, translation in zip(bounds, layout.translations)
    )

    assert placed[1].min_x - placed[0].max_x == pytest.approx(12.0)
    assert placed[2].min_y - max(placed[0].max_y, placed[1].max_y) == pytest.approx(7.0)
    assert placed[2].min_x == pytest.approx(
        0.5 * (layout.bounds.width - placed[2].width)
    )
    assert layout.bounds.width == pytest.approx(162.0)
    assert layout.bounds.height == pytest.approx(147.0)


def test_direct_bounds_grid_contains_every_placed_record_for_the_composition() -> None:
    """A record's labels can reach its box edge, and the grid's composition
    refuses an overlay obstacle outside its primary box: the grid box contains
    each record box as placed, even where the sum of widths and gaps rounds one
    ulp short of the translated edge."""
    from gbdraw.layout.composition import CompositionItem, CompositionRequest

    bounds = (
        diagram_api_module.Aabb(-130.0, 0.0, 265.0, 100.0),
        diagram_api_module.Aabb(103.9, 0.0, 943.0, 100.0),
    )

    layout = diagram_api_module._pack_circular_record_bounds(
        bounds,
        [2],
        column_gap_px=50.1,
        row_gap_px=0.0,
    )
    placed = tuple(
        bound.translated(*translation)
        for bound, translation in zip(bounds, layout.translations)
    )

    assert all(
        layout.bounds.min_x <= box.min_x
        and layout.bounds.min_y <= box.min_y
        and box.max_x <= layout.bounds.max_x
        and box.max_y <= layout.bounds.max_y
        for box in placed
    )
    CompositionRequest(
        primary=CompositionItem("primary", layout.bounds),
        overlay_obstacles=placed,
    )


def test_direct_bounds_grid_zero_ratios_make_visible_edges_touch() -> None:
    bounds = (
        diagram_api_module.Aabb(20.0, 30.0, 120.0, 130.0),
        diagram_api_module.Aabb(-10.0, 5.0, 70.0, 85.0),
        diagram_api_module.Aabb(0.0, -20.0, 90.0, 40.0),
        diagram_api_module.Aabb(15.0, 10.0, 65.0, 60.0),
    )

    layout = diagram_api_module._pack_circular_record_bounds(
        bounds,
        [2, 2],
        column_gap_px=0.0,
        row_gap_px=0.0,
    )
    placed = tuple(
        bound.translated(*translation)
        for bound, translation in zip(bounds, layout.translations)
    )

    assert placed[1].min_x == pytest.approx(placed[0].max_x)
    assert placed[3].min_x == pytest.approx(placed[2].max_x)
    assert min(placed[2].min_y, placed[3].min_y) == pytest.approx(
        max(placed[0].max_y, placed[1].max_y)
    )


@pytest.mark.circular
def test_one_record_grid_preserves_single_record_local_bounds_and_content() -> None:
    record = _build_record_with_source(
        "one_record_grid_parity",
        organism="One record grid organism",
        strain="Grid strain",
        length=1600,
    )
    cfg = apply_config_overrides(
        None,
        {
            "canvas.show_gc": False,
            "canvas.show_skew": False,
            "labels.circular.scope": "none",
        },
    )

    single = diagram_api_module.assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=cfg,
            selected_features_set=["CDS"],
            legend="none",
        ),
    )
    grid = assemble_circular_diagram_from_records(
        [record],
        CircularAssemblyInputs(
            cfg=cfg,
            selected_features_set=["CDS"],
            legend="none",
        ),
    )

    single_result = diagram_api_module._require_circular_assembly_result(single)
    grid_root = ET.fromstring(grid.tostring())
    grid_primary = _composition_item_bounds(
        _composition_metadata(grid_root),
        "primary",
    )
    assert grid_primary[2] - grid_primary[0] == pytest.approx(
        single_result.content_bounds.width
    )
    assert grid_primary[3] - grid_primary[1] == pytest.approx(
        single_result.content_bounds.height
    )

    ns = {"svg": "http://www.w3.org/2000/svg"}
    single_axis = ET.fromstring(single.tostring()).find(".//svg:g[@id='Axis']/svg:circle", ns)
    grid_axis = grid_root.find(".//svg:g[@id='Axis_0']/svg:circle", ns)
    assert single_axis is not None
    assert grid_axis is not None
    assert float(grid_axis.attrib["r"]) == pytest.approx(float(single_axis.attrib["r"]))
    assert _extract_group_texts(grid_root, "one_record_grid_parity_definition") == (
        _extract_group_texts(ET.fromstring(single.tostring()), "one_record_grid_parity_definition")
    )


@pytest.mark.circular
@pytest.mark.parametrize(
    "legend_position",
    [
        "none",
        "left",
        "right",
        "top",
        "bottom",
        "upper_left",
        "upper_right",
        "lower_left",
        "lower_right",
    ],
)
def test_multi_record_shared_composer_supports_every_legend_position(
    legend_position: str,
) -> None:
    records = [_build_record("legend_a", 30), _build_record("legend_b", 240)]
    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "labels.circular.scope": "none",
                },
            ),
            selected_features_set=["CDS"],
            legend=legend_position,
        ),
    )
    root = ET.fromstring(canvas.tostring())
    metadata = _composition_metadata(root)
    legends = root.findall(".//svg:g[@id='legend']", {"svg": "http://www.w3.org/2000/svg"})

    assert metadata["legendSide"] == legend_position
    if legend_position == "none":
        assert metadata["legend"] is None
        assert legends == []
    else:
        assert metadata["legend"] is not None
        assert len(legends) == 1


@pytest.mark.circular
def test_multi_record_composition_marks_only_global_targets_and_centers_title() -> None:
    records = [_build_record("roles_a", 30), _build_record("roles_b", 240)]
    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "labels.circular.scope": "none",
                },
            ),
            selected_features_set=["CDS"],
            legend="right",
            plot_title="Shared composition title",
            plot_title_position="top",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    metadata = _composition_metadata(root)
    primary = _composition_item_bounds(metadata, "primary")
    title = _composition_item_bounds(metadata, "title")

    assert 0.5 * (title[0] + title[2]) == pytest.approx(
        0.5 * (primary[0] + primary[2]),
        abs=1e-6,
    )
    assert len(root.findall('.//*[@data-gbdraw-composition-role="primary"]')) == 2
    assert len(root.findall('.//*[@data-gbdraw-composition-role="legend"]')) == 1
    assert len(root.findall('.//*[@data-gbdraw-composition-role="title"]')) == 1


@pytest.mark.circular
def test_multi_record_grid_layout_never_serializes_subcanvases(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def forbidden_tostring(*_args: Any, **_kwargs: Any) -> str:
        raise AssertionError("grid layout must not serialize record subcanvases")

    monkeypatch.setattr(Drawing, "tostring", forbidden_tostring)
    canvas = assemble_circular_diagram_from_records(
        [_build_record("no_reparse_a", 30), _build_record("no_reparse_b", 240)],
        CircularAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "labels.circular.scope": "none",
                },
            ),
            selected_features_set=["CDS"],
            legend="none",
        ),
    )
    assert isinstance(canvas, Drawing)


def test_the_record_merge_renames_ids_of_earlier_records_without_changing_the_contents() -> None:
    """The id plan names each record's ids against every earlier record (M9) from the ids alone;
    each part is copied by its plan, and the stored contents are copied, not changed."""

    from gbdraw.api.diagram import (
        _placed_record_ids,
        _record_element_ids,
        merge_circular_record,
        merge_circular_record_part,
        plan_circular_record_ids,
    )
    from gbdraw.render.group_content import GroupContent, GroupKey, GroupKind
    from gbdraw.svg.elements import Group, Path

    def content() -> GroupContent:
        group = Group(id="Axis")
        group.add(Path(d="M0,0", id="shared", fill="url(#hatch)"))
        pattern = Drawing().pattern(id="hatch")
        return GroupContent.of(group, (pattern,))

    contents = (content(), content())
    placed_attributes = (("id", "Axis"), ("data-gbdraw-composition-role", "primary"))
    key = GroupKey("record", GroupKind.AXIS_CIRCLE)
    planned = [
        (
            (tuple(_record_element_ids(stored.definitions[0])),),
            (_placed_record_ids(stored, placed_attributes, index),),
        )
        for index, stored in enumerate(contents)
    ]
    plans = plan_circular_record_ids(planned)
    merged = []
    for index, (stored, plan, (definition_ids, part_ids)) in enumerate(zip(contents, plans, planned, strict=True)):
        part = merge_circular_record_part(
            stored,
            placed_attributes,
            record_index=index,
            request_index=index,
            bind_record_identity=False,
            planned_ids=part_ids[0],
            renames=plan.part_renames[0],
            renamed=plan.renamed,
        )
        merged.append(
            merge_circular_record(
                ((part, key),),
                ((stored, 0),),
                record_index=index,
                request_index=index,
                record_id="A",
                bind_record_identity=False,
                definition_ids=definition_ids,
                plan=plan,
            )
        )
    first, second = merged
    # A copy whose ids are not the ones the plan named fails instead of renaming the wrong elements.
    with pytest.raises(RuntimeError, match="record id plan does not match the copied tree at id 0"):
        merge_circular_record_part(
            contents[1],
            placed_attributes,
            record_index=1,
            request_index=1,
            bind_record_identity=False,
            planned_ids=("Axis_0", "shared"),
            renames=plans[1].part_renames[0],
            renamed=plans[1].renamed,
        )

    assert dict(first.attributes) == {
        "id": "record_0",
        "data-gbdraw-record-id": "A",
        "data-gbdraw-record-index": "0",
    }
    (second_axis,) = second.children
    assert second_axis.attribs == {"id": "Axis_1"}
    (second_path,) = second_axis.elements
    assert second_path.attribs["id"] == "shared__record_2"
    assert second_path.attribs["fill"] == "url(#hatch__record_2)"
    assert second.definition_ids == ("hatch__record_2",)
    # The record's text is its part's stored text, placed.
    assert second.children_text == (
        '<g id="Axis_1"><path d="M0,0" fill="url(#hatch__record_2)" id="shared__record_2" /></g>'
    )
    # The stored contents keep their ids and roles.
    for stored in contents:
        (path,) = stored.children
        assert path.attribs["id"] == "shared"
        assert stored.definitions[0].attribs["id"] == "hatch"


def _record_part_content() -> Any:
    """One placed content with a bound feature (a stage function: module level, so it is keyed)."""

    from gbdraw.render.group_content import GroupContent
    from gbdraw.svg.elements import Group, Path

    group = Group(id="part")
    path = Path(d="M0,0", id="shared")
    path.attribs["data-gbdraw-feature-id"] = "f1"
    group.add(path)
    return GroupContent.of(group)


def test_a_record_part_is_keyed_by_its_record_index_and_its_renames() -> None:
    """The same content with the same planned ids builds again in another record (its feature
    identity is bound to the record) and with other renames; the same call hits."""

    from gbdraw.api.diagram import _placed_record_ids, merge_circular_record_part
    from gbdraw.api.prepared import PreparedBiologicalInputCache
    from gbdraw.render_stages import render_stage

    attributes = (("id", "part"),)
    diagnostics: dict[str, object] = {}
    with PreparedBiologicalInputCache().transaction(resource_paths={}, diagnostics=diagnostics):
        content = render_stage("circular_record_content", _record_part_content)
        planned = _placed_record_ids(content, attributes, 0)
        assert planned == _placed_record_ids(content, attributes, 1) == ("part", "shared")

        def part(record_index: int, renames: tuple[tuple[int, str], ...]) -> Any:
            return render_stage(
                "record_part",
                merge_circular_record_part,
                content,
                attributes,
                record_index=record_index,
                request_index=record_index,
                bind_record_identity=True,
                planned_ids=planned,
                renames=renames,
                renamed=(),
            )

        first = part(0, ())
        assert part(0, ()) is first
        other_record = part(1, ())
        other_renames = part(0, ((1, "shared__record_2"),))
    metrics = diagnostics["metrics"]
    assert isinstance(metrics, dict)
    assert (metrics["renderStageBuild:record_part"], metrics["renderStageHit:record_part"]) == (3, 1)
    assert 'data-gbdraw-record-index="0"' in first.children_text
    assert 'data-gbdraw-record-index="1"' in other_record.children_text
    assert 'id="shared__record_2"' in other_renames.children_text


# The record id plans of the merge that ``record_part`` replaced, recorded on its last
# commit (893fc77eb): per record, each tree's (ordinal, new id) renames and the
# record's renamed map, as canonical JSON (sha256), and the renames per record. The lambda plan names the GC
# skew clip id, a hash of the skew path: it moved when the skew windows were centred (OV-2870; bc424518... before)
# and when the inside tracks moved outward with the tick labels inside the scale (OV-3300; 66f463d4... before).
_GOLDEN_RECORD_ID_PLANS = {
    # Every slot group takes its slot's id without a stack too (OV-3084): the second record's slot groups, and the
    # label path ids derived from them, now share the first record's ids, so the plan renames those as well.
    "whole + region": ("2136eab09857e9d6b2b5821a36a8d4dfe1f26e49eb9dc47207d967007c612adb", [0, 26]),
    # orf-401's "tail fiber protein" label goes outside instead of running across orf206b, the feature drawn over it
    # (OV-4182): the second record has one embedded label path fewer to rename (68911758..., 97 renames before).
    "lambda twice, radial labels": ("915367d32de66939143a8a6d5cb9466e6c5e72a03b28672dace05f53e54650ec", [0, 96]),
}


def test_the_record_id_plan_names_the_ids_the_merge_named(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Two records whose ids collide: the plan from the ids alone gives the renames the
    merge with the ``previous`` chain gave (definitions first, then the parts in order)."""

    import hashlib

    gbk = Path("tests/test_inputs/HmmtDNA.gbk").resolve()
    table = tmp_path / "records.tsv"
    table.write_text(f"gbk\tregion\treverse_complement\n{gbk}\t1-16569\t0\n{gbk}\t1-9000\t0\n")
    lambda_gb = str(Path("tests/test_inputs/NC_001416.gb").resolve())
    cases = {
        "whole + region": ["--records_table", str(table), "--multi_record_canvas"],
        "lambda twice, radial labels": [
            "--gbk", lambda_gb, lambda_gb, "--multi_record_canvas", "--labels", "both", "--label_placement", "radial",
        ],
    }
    plans: list[Any] = []
    real = diagram_api_module.plan_circular_record_ids

    def capture(records: Any) -> Any:
        plans.extend(real(records))
        return plans[-len(records):]

    monkeypatch.setattr(diagram_api_module, "plan_circular_record_ids", capture)
    for label, arguments in cases.items():
        plans.clear()
        circular_cli_module.circular_main([*arguments, "-o", str(tmp_path / "out"), "-f", "svg", "--overwrite"])
        tables = [
            [
                [[list(rename) for rename in renames] for renames in (*plan.definition_renames, *plan.part_renames)],
                [list(pair) for pair in plan.renamed],
            ]
            for plan in plans
        ]
        digest = hashlib.sha256(json.dumps(tables, separators=(",", ":")).encode()).hexdigest()
        counts = [sum(len(renames) for renames in (*plan.definition_renames, *plan.part_renames)) for plan in plans]
        assert (digest, counts) == _GOLDEN_RECORD_ID_PLANS[label], label


def test_the_record_id_plan_keeps_every_id_unique_and_names_renames_by_record() -> None:
    """Random id lists with collisions, ``__record_`` suffix collisions and ``_2`` chains."""

    import random

    from gbdraw.api.diagram import plan_circular_record_ids

    rng = random.Random(1311)
    pool = ["a", "b", "c", "a__record_2", "a__record_2_2", "b__record_3", "record_1", "record_2"]
    for _round in range(200):
        records = [
            (
                tuple(tuple(rng.choice(pool) for _ in range(rng.randint(0, 3))) for _ in range(rng.randint(0, 2))),
                tuple(tuple(rng.choice(pool) for _ in range(rng.randint(0, 5))) for _ in range(rng.randint(0, 3))),
            )
            for _ in range(rng.randint(1, 4))
        ]
        plans = plan_circular_record_ids(records)
        # Every name in use: the record groups' ids too, which an element of an earlier record may hold.
        final: set[str] = set()
        for record_index, ((definitions, parts), plan) in enumerate(zip(records, plans, strict=True)):
            final.add(f"record_{record_index}")
            renamed: dict[str, str] = {}
            for ids, renames in zip((*definitions, *parts), (*plan.definition_renames, *plan.part_renames), strict=True):
                new_ids = dict(renames)
                for ordinal, raw_id in enumerate(ids):
                    name = new_ids.get(ordinal, raw_id)
                    if ordinal in new_ids:
                        assert raw_id in final
                        assert re.fullmatch(re.escape(f"{raw_id}__record_{record_index + 1}") + r"(_[0-9]+)?", name)
                        renamed.setdefault(raw_id, name)
                    else:
                        assert raw_id not in final
                    assert name not in final
                    final.add(name)
            assert dict(plan.renamed) == renamed and list(dict(plan.renamed)) == list(renamed)


def _captured_record_placements(monkeypatch: pytest.MonkeyPatch) -> list[tuple[Any, Any]]:
    """The placed contents of two records with one id, radial labels on
    (text on paths, clip paths, record identity binding), and their definitions."""

    calls: list[tuple[Any, Any]] = []
    real = diagram_api_module.placed_record_contents

    def capture(drawing: Any) -> Any:
        result = real(drawing)
        calls.append(result)
        return result

    binds: list[bool] = []
    real_part = diagram_api_module.merge_circular_record_part

    def part(*args: Any, **kwargs: Any) -> Any:
        binds.append(kwargs["bind_record_identity"])
        return real_part(*args, **kwargs)

    monkeypatch.setattr(diagram_api_module, "placed_record_contents", capture)
    monkeypatch.setattr(diagram_api_module, "merge_circular_record_part", part)
    _assemble_lambda_twice_radial()
    monkeypatch.setattr(diagram_api_module, "placed_record_contents", real)
    monkeypatch.setattr(diagram_api_module, "merge_circular_record_part", real_part)
    assert len(calls) == 2 and binds and all(binds)
    return calls


def _assemble_lambda_twice_radial() -> Drawing:
    record = next(SeqIO.parse(Path("tests/test_inputs") / "NC_001416.gb", "genbank"))
    return assemble_circular_diagram_from_records(
        [record, record],
        CircularAssemblyInputs(
            cfg=apply_config_overrides(
                None, {"labels.circular.scope": "both", "labels.circular.placement": "radial"}
            ),
        ),
    )


def _element_pairs(original: Any, copied: Any):
    yield original, copied
    assert len(original.elements) == len(copied.elements)
    for child, copied_child in zip(original.elements, copied.elements):
        yield from _element_pairs(child, copied_child)


def test_an_element_tree_copy_shares_no_state_with_its_source(monkeypatch: pytest.MonkeyPatch) -> None:
    """``copy_element_tree`` (the record merge's copy, perf-0140 D-07): new
    elements, attribute dicts, child lists and kept state; a text path
    refers to the copy of its path; changing either tree leaves the other."""

    from gbdraw.render.group_content import copy_element_tree, element_text
    from gbdraw.svg.elements import Group

    sources = [
        child
        for placed, _positions in _captured_record_placements(monkeypatch)
        for content, _attributes, _key in placed
        for child in (*content.children, *content.definitions)
    ]
    root = Group(id="sources")
    root.elements = list(sources)
    before = element_text(root)
    copied_root = copy_element_tree(root)
    copies = {id(source): copied for source, copied in _element_pairs(root, copied_root)}
    kinds: set[str] = set()
    for source, copied in _element_pairs(root, copied_root):
        kinds.add(type(source).__name__)
        assert copied is not source and type(copied) is type(source)
        assert copied.attribs == source.attribs and copied.attribs is not source.attribs
        assert copied.elements is not source.elements
        for name, value in source.__dict__.items():
            if isinstance(value, (list, dict)) and name != "elements":
                assert copied.__dict__[name] == value and copied.__dict__[name] is not value, name
        if hasattr(source, "href") and not isinstance(source.href, str):
            assert copied.href is copies.get(id(source.href), copied.href)
            assert copied.href is not source.href
    assert {"Path", "Text", "TextPath", "Line", "ClipPath"} <= kinds
    assert element_text(copied_root) == before

    # Change the copy everywhere a merge step changes it, and more.
    for _source, copied in _element_pairs(root, copied_root):
        copied.attribs["id"] = f"{copied.attribs.get('id', '')}__copy"
        copied.attribs.pop("data-gbdraw-composition-role", None)
        if hasattr(copied, "commands"):
            copied.commands.append("M 0 0")
    copied_root.elements[0].elements.append(Group(id="added"))
    assert element_text(root) == before

    # And the source: the copy keeps what it had.
    copied_text = element_text(copied_root)
    try:
        for source in sources:
            for element in diagram_api_module._walk_svgwrite_elements(source):
                element.attribs["data-changed"] = "1"
        assert element_text(copied_root) == copied_text
    finally:
        for source in sources:
            for element in diagram_api_module._walk_svgwrite_elements(source):
                element.attribs.pop("data-changed", None)
    assert element_text(root) == before


def test_the_record_merge_copy_gives_what_a_deep_copy_gives(monkeypatch: pytest.MonkeyPatch) -> None:
    """The merged records (ids renamed against the earlier record, text path
    references, bound record identity) are those ``copy.deepcopy`` gave, and
    the stored contents are unchanged."""

    import copy

    from gbdraw.render.group_content import ContentGroup, GroupKind, element_text

    def merged(copier: Any) -> list[tuple[str, tuple[str, ...]]]:
        monkeypatch.setattr(diagram_api_module, "copy_element_tree", copier)
        drawing = _assemble_lambda_twice_radial()
        return [
            (element.content.text, tuple(element_text(definition) for definition in element.content.definitions))
            for element in drawing.elements
            if isinstance(element, ContentGroup) and element.key.kind is GroupKind.RECORD
        ]

    calls = _captured_record_placements(monkeypatch)
    stored_before = [
        element_text(child) for placed, _p in calls for content, _a, _k in placed for child in content.children
    ]
    real = diagram_api_module.copy_element_tree
    deep_copied = merged(copy.deepcopy)
    copied = merged(real)

    assert len(copied) == 2 and copied == deep_copied
    assert "__record_2" in copied[1][0]
    assert [
        element_text(child) for placed, _p in calls for content, _a, _k in placed for child in content.children
    ] == stored_before

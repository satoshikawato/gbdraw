from pathlib import Path
from gbdraw.session_drawings import DRAWING_NAMES
from tests.utils.web_markup import read_english_index


WEB_INDEX = (
    Path(__file__).resolve().parents[1] / "gbdraw" / "web" / "index.html"
)


# The Generate button's name follows the run state, so the English reader leaves its binding as written.
GENERATE_BUTTON_MARKUP = (
    ":aria-label=\"!processing ? t('Generate Diagram') : generationCancelRequested"
    " ? t('Canceling...') : t('Processing...')\" @click=\"runAnalysis\""
)


def test_circular_legend_selector_exposes_every_supported_corner() -> None:
    index = read_english_index(WEB_INDEX)

    for position in ("upper_left", "upper_right", "lower_left", "lower_right"):
        assert (
            f'<option value="{position}" v-if="mode === \'circular\'">'
            in index
        )


def test_first_circular_tutorial_controls_have_stable_accessible_selectors() -> None:
    index = read_english_index(WEB_INDEX)

    # The drawing bar: tutorials select the first Circular drawing as the tab
    # named by its default name (D-15-98), found by its drawing ID.
    assert DRAWING_NAMES == {"circular": "Circular", "linear": "Linear"}
    assert 'role="tablist" aria-label="Drawings"' in index
    tab_start = index.index('<button v-for="tab in drawingBarTabs"')
    tab = index[tab_start : index.index("</button>", tab_start)]
    for attribute in (
        'role="tab"',
        ":data-drawing-id=\"tab.kind === 'offer' ? null : tab.id\"",
        ':data-drawing-offer="tab.kind === \'offer\' ? tab.mode : null"',
        ":aria-selected=\"tab.selected ? 'true' : 'false'\"",
        "@click=\"tab.kind === 'offer' ? drawingBar.newDrawing(tab.mode) : selectDrawing(tab.id)\"",
        "{{ tab.label }}",
    ):
        assert attribute in tab, attribute
    assert 'ref="input" :multiple="multiple"' in index
    assert (
        ':aria-label="$attrs[\'data-input-aria-label\'] || label" '
        '@change="handleFile"' in index
    )
    assert (
        'role="group" :aria-label="t(\'{name} selection\', '
        '{ name: $attrs[\'data-input-aria-label\'] || label })"' in index
    )

    for label, control_id in (
        ("Output Prefix", "output-prefix"),
        ("Species", "circular-species"),
        ("Track Preset", "circular-track-preset"),
        ("Legend position", "legend-position"),
        ("Label Mode", "circular-label-mode"),
    ):
        assert f'<label for="{control_id}"' in index, label
        assert f'id="{control_id}"' in index, label

    for name in ("Separate Strands", "Hide GC Content", "Hide GC Skew"):
        assert f'aria-label="{name}"' in index

    assert '<summary aria-label="Titles and Record Labels">' in index
    assert '<summary aria-label="Legend settings">' in index
    assert '<summary aria-label="Labels">' in index
    assert GENERATE_BUTTON_MARKUP in index
    assert 'role="region" aria-label="Result Preview"' in index
    assert 'aria-label="SVG" @click="downloadSVG"' in index
    # PD-OI-057: every help tip is one focusable disclosure button.
    tip_start = index.index('<script type="text/x-template" id="help-tip-template">')
    tip_template = index[tip_start : index.index("</script>", tip_start)]
    assert tip_template.count("<button") == 1
    assert 'v-else' not in tip_template
    assert ':aria-expanded="visible"' in tip_template
    assert '@keydown.esc="onEscape"' in tip_template


def test_first_linear_tutorial_controls_have_stable_accessible_selectors() -> None:
    index = read_english_index(WEB_INDEX)

    for label, control_id in (
        ("Track Layout", "linear-track-layout"),
        ("Show Labels", "linear-show-labels"),
    ):
        assert f'<label for="{control_id}"' in index, label
        assert f'id="{control_id}"' in index, label

    assert '<summary aria-label="Layout">' in index
    assert '<summary aria-label="Axis & Scale">' in index
    assert 'aria-label="Show Coordinate Scale (Linear)"' in index
    assert 'aria-label="Linear scale style"' in index
    assert 'role="group" aria-label="Set all adjacent comparisons"' in index
    for name in (
        "Set no comparison",
        "Run LOSAT for all adjacent pairs",
        "Upload BLAST TSV for all adjacent pairs",
    ):
        assert f'aria-label="{name}"' in index
    command_group = index[
        index.index('aria-label="Set all adjacent comparisons"'):
        index.index(
            'role="status"',
            index.index('aria-label="Set all adjacent comparisons"'),
        )
    ]
    # The pressed command shows the comparison state; no status line repeats it.
    for action in ("losat", "none", "upload"):
        assert f":aria-pressed=\"linearComparisonGlobalAction === '{action}'\"" in command_group
    assert 'role="status" aria-live="polite"' in index
    assert 'data-linear-comparison-disclosure="settings"' in index
    assert 'aria-label="Comparison Settings"' in index
    assert 'data-linear-comparison-losat-mode' in index
    assert 'aria-label="LOSAT Mode"' in index
    assert 'data-linear-comparison-losat-mode-option="modeOption.key"' in index
    assert ':aria-pressed="modeOption.active"' in index
    assert '@click="setLinearComparisonLosatMode(modeOption.key)"' in index
    assert 'id="linear-comparison-losat-mode"' not in index
    assert 'data-linear-comparison-losatp-mode' in index
    assert 'aria-label="LOSATP mode"' in index
    assert '@change="setLinearComparisonLosatpMode($event.target.value)"' in index
    assert "sectionKeys.settings.includes('losatp-mode')" in index
    assert 'Comparison search method' not in index
    assert 'role="alert" :aria-label="title"' in index
    assert ':error="errorLog"' in index
    # The Linear Add files zone replaces the Add sequence button and its row.
    assert index.count("<file-uploader data-linear-file-add ") == 1
    assert 'aria-label="Add sequence"' not in index
    assert 'addLinearSeq()' not in index


def test_file_card_header_actions_sit_outside_the_summary() -> None:
    # The File card header's actions (Move, Remove) are siblings of the
    # disclosure, never inside its <summary>: a control inside a summary is
    # nested interactive content (axe nested-interactive, OV-2898).
    index = read_english_index(WEB_INDEX)
    start = index.index('id="file-card-template"')
    template = index[start : index.index("</script>", start)]
    summary = template[template.index("<summary") : template.index("</summary>")]
    for tag in ("<button", "<input", "<select", "<a ", "tabindex"):
        assert tag not in summary, tag
    actions = template[template.index("</details>") :]
    assert "$emit('move', -1)" in actions
    assert "$emit('move', 1)" in actions
    assert "$emit('remove', $event.currentTarget)" in actions


def test_linear_input_comparison_and_generate_controls_follow_semantic_dom_order() -> None:
    index = read_english_index(WEB_INDEX)

    assert 'data-linear-record-list' in index
    assert (
        'v-for="displayRow in linearComparisonTimeline.rows"' in index
    )
    assert 'v-for="(source, sourceIndex) in linearSourceGroups"' in index
    # Each Linear source group is a File card (the shared shell, app/file-card.js) that
    # carries its uid as `data-linear-source-card`.
    linear_card = index[index.index('v-for="(source, sourceIndex) in linearSourceGroups"'):]
    linear_card = linear_card[:linear_card.index(">")]
    assert 'mode="linear"' in linear_card
    assert ':uid="source.uid"' in linear_card
    assert "v-bind=\"dataOf('card')\"" in index
    file_card = (WEB_INDEX.parent / "js" / "app" / "file-card.js").read_text(encoding="utf-8")
    assert "dataOf: (part) => ({ [`data-${props.mode}-source-${part}`]: props.uid })" in file_card
    assert (
        'v-for="({ sequence: seq, index: idx }) in source.records"'
        in index
    )
    assert ':key="seq.uid"' in index
    assert ':data-linear-record-card="seq.uid"' in index
    assert ':data-linear-record-uid="seq.uid"' in index
    assert ':data-linear-record-options="seq.uid"' in index
    assert 'data-linear-comparison-card' in index
    assert 'data-linear-comparison-timeline' in index
    assert 'data-linear-comparison-disclosure="selected-pairs"' in index
    assert (
        ':data-linear-comparison-boundary="`${displayRow.boundaryAfter.'
        'upperRow}->${displayRow.boundaryAfter.lowerRow}`"' in index
    )
    assert (
        '<fieldset\n'
        '                                        v-for="pair in '
        'displayRow.boundaryAfter.pairs"' in index
    )
    assert ':data-edge-key="pair.edgeKey"' in index
    assert ':data-linear-comparison-pair-row="pair.edgeKey"' in index
    assert ':data-linear-comparison-pair-upload="pair.edgeKey"' in index
    assert '@change="setLinearComparisonGapAction(pair.edgeKey, ' in index
    assert (
        '@update:model-value="uploadLinearComparisonCardFile(pair.edgeKey, '
        '$event)"' in index
    )
    assert (
        '@change="setResolvedLinearComparisonLosatFilename('
        'pair.edgeKey, $event.target.value)"' in index
    )
    assert (
        '@click="deactivateResolvedLinearComparisonLosatFilename('
        'pair.edgeKey)"' in index
    )

    add_action = index.index("<file-uploader data-linear-file-add ")
    record_list = index.index("data-linear-record-list")
    comparison = index.index("data-linear-comparison-card")
    timeline = index.index("data-linear-comparison-timeline")
    basic = index.index('<div class="card basic-settings"')
    generate = index.index('<div class="generate-bar')
    advanced = index.index("data-linear-advanced-comparison")
    # UI-12 (Owner decision 2026-10-07): Generate is the last settings Tab stop.
    about = index.index('<settings-section-title section="about">')
    settings_end = index.index("<!-- Resize Handle -->")
    assert record_list < add_action < comparison < timeline < basic < advanced
    assert about < generate < settings_end
    assert index.count(GENERATE_BUTTON_MARKUP) == 1

    first_record_uploader = index.index('label="GenBank / DDBJ File"', record_list)
    first_record_options = index.index(':data-linear-record-options="seq.uid"')
    assert first_record_uploader < first_record_options < comparison

    assert 'aria-label="Selected pairs"' in index
    assert 'aria-label="Advanced comparison and layout"' in index
    assert (
        ':data-linear-unplaced-draft="unplaced.draft.id"' in index
    )
    assert "linearComparisonTimeline.unplacedDrafts" in index
    assert "Adjacent-row pairs (same position in each row)" in index
    assert "All adjacent-row pairs (cross-product)" in index
    assert ">Omit all</button>" in index

    assert "linearAdjacentComparisonRows" not in index
    assert "linearResolvedLosatEdges" not in index
    assert ">Adjacent gaps</" not in index
    assert ">Selected pairs and retained drafts</" not in index
    # Each pair row holds its own Raw LOSAT result; no second list follows Advanced.
    assert ">Raw LOSAT results</div>" not in index
    raw_result = index.index(':data-linear-raw-result="pair.edgeKey"')
    assert timeline < raw_result < basic


def test_phase_one_web_ergonomics_are_encoded_in_the_template() -> None:
    index = read_english_index(WEB_INDEX)
    depth_tracks = (WEB_INDEX.parent / "js" / "app" / "depth-tracks.js").read_text(
        encoding="utf-8"
    )

    assert '<details :open="mode === \'linear\'">' in index
    assert '<details open class="mt-2' not in index
    assert (
        '<details v-if="linearSeqs.some((seq) => hasLinearDepthFiles(seq))" '
        'data-linear-depth-settings' in index
    )
    # A File card shows its move buttons only while its list holds more than one
    # file; a Linear card is removable from its header unless it is the sole
    # blank File 1 (`linearSourceRemovable`), which replaces the Remove last
    # sequence button.
    assert '<template v-if="count > 1">' in index
    linear_card = index[index.index('v-for="(source, sourceIndex) in linearSourceGroups"'):]
    linear_card = linear_card[:linear_card.index(">")]
    assert ':count="linearSourceGroups.length"' in linear_card
    assert ':removable="linearSourceRemovable(source)"' in linear_card
    assert 'aria-label="Remove last sequence"' not in index
    assert 'class="linear-secondary-summary"' in index
    assert 'label="GenBank / DDBJ File"' in index
    assert '{{ linearSourceDepthSummary(source) }}' in index
    assert "if (attachedCount === 0) return t('No depth track attached');" in depth_tracks
    assert 'Attached to all records' in index
    assert 'Requires at least 2 loaded sequences to compare' in index
    assert 'v-if="linearComparisonUi.intentKey !== \'none\'"' not in index
    assert 'v-if="linearComparisonUi.intentKey === \'custom\'"' in index
    assert 'placeholder="e.g., <i>' not in index
    assert "'e.g., <i>" not in index
    assert '[class~="text-[9px]"]' in index
    assert '[class~="text-[10px]"]' in index
    assert index.count(
        '<help-tip id="help-linear-separate-strands" text="Display features on '
        'separate strands for better distinction."></help-tip>'
    ) == 1

    def option_has_tip(start: int) -> bool:
        after_label = index[index.index("</label>", start) + len("</label>"):]
        return after_label.lstrip().startswith("<help-tip")

    for name in (
        "Resolve Overlaps",
        "Multi-Record Canvas",
        "Hide GC Content",
        "Hide GC Skew",
    ):
        assert not option_has_tip(index.index(f"<span>{name}</span>")), name
    # Only the Linear Show Depth option carries a tip.
    first_depth = index.index("<span>Show Depth</span>")
    second_depth = index.index("<span>Show Depth</span>", first_depth + 1)
    assert index.count("<span>Show Depth</span>") == 2
    assert sorted([option_has_tip(first_depth), option_has_tip(second_depth)]) == [False, True]


def test_file_uploader_exposes_a_native_keyboard_trigger() -> None:
    index = read_english_index(WEB_INDEX)

    template_start = index.index(
        '<script type="text/x-template" id="file-uploader-template">'
    )
    template = index[template_start : index.index("</script>", template_start)]
    assert 'role="button"' in template
    assert ':tabindex="uploadAvailable ? 0 : -1"' in template
    assert ':aria-disabled="!uploadAvailable"' in template
    assert (
        ':aria-label="drop ? t(\'Add {name}\', '
        '{ name: $attrs[\'data-input-aria-label\'] || label }) : t(\'Choose {name}\', '
        '{ name: $attrs[\'data-input-aria-label\'] || label })"' in template
    )
    assert '@keydown.enter.prevent="uploadAvailable && $refs.input.click()"' in template
    assert '@keydown.space.prevent="uploadAvailable && $refs.input.click()"' in template
    stylesheet = (WEB_INDEX.parent / "css" / "tailwind.input.css").read_text(encoding="utf-8")
    assert '.upload-zone:focus-visible' in stylesheet


def test_losatn_tutorial_controls_and_match_popup_are_accessible() -> None:
    index = read_english_index(WEB_INDEX)
    svg_actions = (
        WEB_INDEX.parent
        / "js"
        / "app"
        / "feature-editor"
        / "svg-actions.js"
    ).read_text(encoding="utf-8")
    components = (WEB_INDEX.parent / "js" / "components.js").read_text(
        encoding="utf-8"
    )

    for label in (
        "LOSAT execution",
        "LOSAT total threads",
        "LOSAT parallel runs",
        "LOSAT threads per run",
        "LOSATN task",
    ):
        assert f'aria-label="{label}"' in index

    assert (
        ':aria-label="t(\'Raw LOSAT filename for #{from} to #{to}\', '
        '{ from: linearRecordNumber(pair.queryCard), to: linearRecordNumber(pair.subjectCard) })"' in index
    )
    assert (
        ':aria-label="t(\'Save Raw LOSAT TSV for #{from} to #{to}\', '
        '{ from: linearRecordNumber(pair.queryCard), to: linearRecordNumber(pair.subjectCard) })"' in index
    )
    assert (
        ':data-input-aria-label="t(\'BLAST TSV for #{from} to #{to}\', '
        '{ from: linearRecordNumber(pair.queryCard), to: linearRecordNumber(pair.subjectCard) })"' in index
    )
    assert 'label="BLAST TSV"' in index
    assert ':data-linear-comparison-pair-upload="pair.edgeKey"' in index
    assert ':test-id="`linear-genbank-${sourceIndex + 1}`"' in index
    assert ':data-testid="testId || undefined"' in index
    assert "'testId'" in components
    assert 'role="dialog"' in index
    assert ": t('Pairwise match details')\"" in index
    assert "element.setAttribute('role', 'button')" in svg_actions
    assert "element.setAttribute('tabindex', '0')" in svg_actions
    assert "t('Pairwise match {n}', { n: index + 1 })" in svg_actions
    assert "e.key !== 'Enter' && e.key !== ' '" in svg_actions

"""Native failure identity, bounded correction facts, and browser privacy."""
from __future__ import annotations

import json
import logging
from pathlib import Path
import re
from types import SimpleNamespace

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame
import pytest

from gbdraw.api import DepthTrackInput
from gbdraw.exceptions import ComparisonIdentityError, ExportError, ParseError, ValidationError
from gbdraw.features.colors import build_specific_color_rules
from gbdraw.features.visibility import compile_feature_visibility_rules
from gbdraw.io.record_select import parse_record_selector, select_record
from gbdraw.io.table_text import read_literal_table, table_text_stream
from gbdraw.labels.filtering import _build_label_override_rules, _build_whitelist_map
from tests.test_web_catalog_sequences import _rendered
from tests.utils.comparison_tables import ribbon_group
from gbdraw.web_support.error_adapter import OPERATIONS, serialize_web_error, private_web_execution


@pytest.fixture(scope='module')
def helpers():
    source = (Path(__file__).resolve().parents[1] / 'gbdraw/web/js/app/python-helpers.js').read_text()
    namespace = {}
    exec(source.split('`', 1)[1].rsplit('`', 1)[0], namespace)
    return namespace


@pytest.mark.parametrize(('value', 'indexes', 'reason'), [
    ('private;', '', 'EMPTY_ENDPOINT'), ('private;second', '0', 'INDEX_ALIGNMENT'),
    ('private', '-1', 'SOURCE_INDEX'), ('private', 'invalid', 'SOURCE_INDEX'),
    ('private', '0', 'SOURCE_VIEW_CONFLICT'),
])
def test_comparison_identity_producer_preserves_valueerror(value, indexes, reason):
    group = ribbon_group(
        [object()],
        subject_index=0,
        feature_dom_index=SimpleNamespace(by_source_index={(0, 0): 'other'}, by_view_id={(0, 'private'): ['private']}),
    )
    with pytest.raises(ValueError) as caught:
        group._rendered_feature_svg_id_values(value, record_index=0, feature_index_value=indexes)
    assert isinstance(caught.value, ComparisonIdentityError)
    payload = serialize_web_error(caught.value, operation='generate', stage='render')
    assert payload['code'] == 'COMPARISON_IDENTITY'
    assert payload['context'] == {'reason': reason}
    assert 'private' not in json.dumps(payload)


@pytest.mark.parametrize('kind', ['color', 'label'])
def test_actual_helper_retains_explicit_regex_cause(helpers, kind, tmp_path, monkeypatch, capsys):
    pattern = '😀[PRIVATE_PATTERN_SENTINEL'
    rule = dict(feat='CDS', qual='product', val=pattern, line=1) if kind == 'color' else dict(
        recordId='*', featureType='CDS', qualifier='product', valueRegex=pattern, line=1)
    record = SeqRecord(Seq('ATGAAATAA'), id='private', features=[
        SeqFeature(FeatureLocation(0, 9, strand=1), type='CDS', qualifiers={'product': ['unrelated']})])
    # The Worker's own entry reads the inputs the last Generate prepared; its error boundary is the same
    # for the native function, which this test calls without that cache.
    monkeypatch.setitem(helpers['_WEB_JSON_HELPERS'], 'evaluate_catalog_rules_json',
                        (helpers['evaluate_catalog_rules_json'], 'evaluateCatalogRules'))
    with _rendered(tmp_path, record) as (request, paths, output, _item):
        arguments = (json.dumps(request), json.dumps(paths), output, json.dumps([rule]), kind,
                     '[]' if kind == 'label' else 'null', 'null')
        # The native function still raises its original re.error/ParseError with cause.
        with pytest.raises((re.error, ParseError)) as native:
            helpers['evaluate_catalog_rules_json'](*arguments)
        assert isinstance(native.value.__cause__, re.error)
        capsys.readouterr()
        bounded = json.loads(helpers['call_web_json_helper']('evaluate_catalog_rules_json', *arguments))['error']
        if kind == 'color':
            # A color row without a file line (an editor row) is refused without a row (OV-4624, D-100).
            unlined = json.dumps([{key: value for key, value in rule.items() if key != 'line'}])
            unnumbered = json.loads(helpers['call_web_json_helper'](
                'evaluate_catalog_rules_json', *arguments[:3], unlined, *arguments[4:]))['error']
    assert bounded['code'] == 'REGEX_SYNTAX'
    assert bounded['operation'] == 'evaluateCatalogRules'
    assert bounded['stage'] == 'rule-validation'
    assert bounded['context']['position'] == 1  # Python characters, not UTF-16
    assert bounded['context']['reason'] == 'UNTERMINATED_SET'
    assert bounded['context']['row'] == 1
    assert 'PRIVATE_PATTERN_SENTINEL' not in json.dumps(bounded)
    if kind == 'color':
        assert (unnumbered['code'], 'row' in unnumbered['context']) == ('REGEX_SYNTAX', False)
    assert capsys.readouterr() == ('', '')


@pytest.mark.parametrize(('call', 'code', 'context'), [
    (lambda: parse_record_selector('#0'), 'RECORD_SELECTION', {'reason': 'POSITIVE_INTEGER'}),
    (lambda: select_record([], parse_record_selector('#2')), 'RECORD_SELECTION', {'reason': 'OUT_OF_RANGE', 'recordCount': 0}),
    (lambda: select_record([SimpleNamespace(id='private'), SimpleNamespace(id='private')], parse_record_selector('private')), 'RECORD_SELECTION', {'reason': 'AMBIGUOUS'}),
    (lambda: DepthTrackInput(source=[]), 'DEPTH_INVALID', {'field': 'depth', 'reason': 'REQUIRED'}),
    (lambda: DepthTrackInput(source='file', height=-1), 'INPUT_INVALID', {'field': 'height', 'reason': 'POSITIVE_OR_AUTO'}),
    (lambda: _build_label_override_rules(DataFrame([dict(record_id='*', feature_type='CDS', qualifier='', value='valid', label_text='private')])), 'TABLE_INVALID', {'field': 'qualifier', 'row': 1, 'reason': 'REQUIRED'}),
])
def test_known_native_validation_correction_is_not_unknown(call, code, context):
    with pytest.raises((ValueError, ValidationError)) as caught:
        call()
    result = serialize_web_error(caught.value, operation='generate', stage='request-validation')
    assert result['code'] == code
    assert result['context'] == context


@pytest.mark.parametrize(('message', 'code', 'context'), [
    ('bitscore must be a finite value >= 0', 'INPUT_INVALID', {'field': 'bitscore', 'reason': 'NONNEGATIVE'}),
])
def test_known_template_adapter_keeps_only_allowlisted_facts(message, code, context):
    result = serialize_web_error(ValidationError(message), operation='generate', stage='render')
    assert result['code'] == code
    assert result['context'] == context
    assert 'PRIVATE_' not in json.dumps(result)


@pytest.mark.parametrize(('label', 'columns'), [
    ('label override file', 5), ('feature visibility file', 5), ('filter list file', 3),
    ('qualifier priority file', 2), ('default colors file', 2), ('color table', 5),
])
def test_a_styling_table_row_with_extra_cells_names_its_row_and_column_count(label, columns):
    with pytest.raises(ParseError) as caught:
        read_literal_table(
            table_text_stream(['ok\n', '\t'.join(['cell'] * (columns + 1)) + '\n']),
            names=[f'c{index}' for index in range(columns)], label=label, filepath='PRIVATE_PATH_SENTINEL',
        )
    result = serialize_web_error(caught.value, operation='generate', stage='render')
    assert result['code'] == 'TABLE_INVALID'
    assert result['context'] == {'row': 2, 'columnCount': columns}
    assert 'PRIVATE_' not in json.dumps(result)


@pytest.mark.parametrize(
    ('reader', 'text', 'missing'),
    [
        ('feature visibility', '*\tCDS\tproduct\tkinase\tshow\n*\tCDS\n', "['qualifier', 'value', 'action']"),
        ('color table', 'CDS\tproduct\tx\t#ff0000\tcap\nCDS\tproduct\t\t#00ff00\n', "['value']"),
    ],
)
def test_a_styling_table_row_with_an_empty_required_cell_names_its_row(reader, text, missing, tmp_path):
    from gbdraw.features.visibility import read_feature_visibility_file
    from gbdraw.io.colors import read_color_table

    path = tmp_path / 'PRIVATE_PATH_SENTINEL.tsv'
    path.write_text(text, encoding='utf-8')
    read = {'feature visibility': read_feature_visibility_file, 'color table': read_color_table}[reader]
    with pytest.raises(ValidationError) as caught:
        read(str(path))
    assert str(caught.value) == f"Missing values in '{path}' at line 2. Missing columns: {missing}."
    result = serialize_web_error(caught.value, operation='generate', stage='request-validation')
    assert result['code'] == 'TABLE_INVALID'
    assert result['context'] == {'reason': 'REQUIRED', 'row': 2}
    assert 'PRIVATE_' not in json.dumps(result)


def test_unknown_and_unmapped_validation_are_distinct_and_private(helpers, monkeypatch, capsys):
    sentinel = 'PRIVATE_SENTINEL' * 5000
    error = RuntimeError('unknown extension ' + sentinel)
    error.__cause__ = RuntimeError(sentinel)
    error._web_error_secondary = [{'code': 'CLEANUP_FAILED', 'stage': 'cleanup', 'message': sentinel}]
    assert serialize_web_error(error, operation='generate', stage='request-validation') == {
        'code': 'UNKNOWN', 'operation': 'generate', 'stage': 'request-validation', 'context': {}, 'secondary': []}
    assert serialize_web_error(ValidationError(sentinel), operation='generate', stage='request-validation')['code'] == 'VALIDATION_UNCLASSIFIED'
    # B9: in the engine stages the same inputs fail again, so both are a render
    # failure that names only the exception class.
    assert serialize_web_error(error, operation='generate', stage='render') == {
        'code': 'RENDER_FAILED', 'operation': 'generate', 'stage': 'render',
        'context': {'exceptionType': 'RuntimeError'}, 'secondary': []}
    assert serialize_web_error(ValidationError(sentinel), operation='generate', stage='result-admission')['context'] == {
        'exceptionType': 'ValidationError'}
    def fail():
        print(sentinel)
        logging.error(sentinel)
        raise error
    monkeypatch.setitem(helpers['_WEB_JSON_HELPERS'], 'evaluate_catalog_rules_json', (fail, 'evaluateCatalogRules'))
    result = json.loads(helpers['call_web_json_helper']('evaluate_catalog_rules_json'))
    assert result['error']['code'] == 'UNKNOWN'
    assert sentinel not in json.dumps(result)
    assert capsys.readouterr() == ('', '')
    # The scope restores native logging and does not change native cause/capture.
    previous = logging.root.manager.disable
    with pytest.raises(RuntimeError), private_web_execution():
        raise error
    assert logging.root.manager.disable == previous
    assert isinstance(error.__cause__, RuntimeError)


def test_visibility_syntax_cause_and_missing_position_remain_native():
    with pytest.raises(ParseError) as caught:
        compile_feature_visibility_rules(DataFrame([dict(record_id='*', feature_type='CDS', qualifier='product', value='[', action='show')]))
    assert isinstance(caught.value.__cause__, re.error)
    result = serialize_web_error(caught.value, operation='generate', stage='render')
    assert result['code'] == 'REGEX_SYNTAX'
    assert result['context']['row'] == 1
    unknown_position = serialize_web_error(re.error('synthetic private reason'), operation='evaluateCatalogRules', stage='helper')
    assert 'position' not in unknown_position['context']
    assert unknown_position['context']['reason'] == 'SYNTAX_ERROR'


_UNCLOSED = "'(' (missing ), unterminated subpattern at position 0)"
_COLOR_ROW = [dict(feature_type='CDS', qualifier_key='product', value='(', color='red', caption='')]


# The four rule tables a pattern is refused in: the message the command line prints, and the row the Web gets.
@pytest.mark.parametrize(('call', 'message', 'row'), [
    (lambda: build_specific_color_rules(DataFrame(_COLOR_ROW), [4]),
     f"Invalid regex in specific color table at row 4: {_UNCLOSED}", 4),
    (lambda: build_specific_color_rules(DataFrame(_COLOR_ROW), [None]),
     f"Invalid regex in specific color table: {_UNCLOSED}", None),
    (lambda: _build_label_override_rules(DataFrame([dict(record_id='*', feature_type='CDS', qualifier='product', value='(', label_text='x')])),
     f"Invalid regex in label override table at row 1: {_UNCLOSED}", 1),
    (lambda: _build_whitelist_map(DataFrame([dict(feature_type='CDS', qualifier='product', keyword='(')], index=[2])),
     f"Invalid regex in label whitelist table at row 3: {_UNCLOSED}", 3),
    (lambda: compile_feature_visibility_rules(DataFrame([dict(record_id='*', feature_type='CDS', qualifier='product', value='(', action='show')])),
     f"Invalid regex in feature visibility table at row 1: {_UNCLOSED}", 1),
])
def test_a_rule_table_regex_refusal_carries_its_row_as_a_diagnostic(call, message, row):
    with pytest.raises(ParseError) as caught:
        call()
    assert str(caught.value) == message
    assert isinstance(caught.value.__cause__, re.error)
    located = {} if row is None else {'row': row}
    assert caught.value.diagnostic == {'code': 'REGEX_SYNTAX', **located}
    assert serialize_web_error(caught.value, operation='generate', stage='render') == {
        'code': 'REGEX_SYNTAX', 'operation': 'generate', 'stage': 'rule-validation',
        'context': {'reason': 'UNTERMINATED_GROUP', 'position': 0, 'positionUnit': 'python-character', **located}}


def test_a_regex_refusal_names_the_row_of_its_diagnostic_not_of_its_message():
    try:
        re.compile('(')
    except re.error as cause:
        refusal = ParseError('Invalid regex in label override table at row 2: PRIVATE',
                             diagnostic={'code': 'REGEX_SYNTAX', 'row': 7})
        refusal.__cause__ = cause
    payload = serialize_web_error(refusal, operation='evaluateCatalogRules', stage='helper')
    assert (payload['stage'], payload['context']) == ('rule-validation', {
        'reason': 'UNTERMINATED_GROUP', 'position': 0, 'positionUnit': 'python-character', 'row': 7})


@pytest.mark.parametrize('table', ['label override', 'feature visibility'])
@pytest.mark.parametrize(('token', 'column', 'field'), [
    ('record_id', 'record_id', 'record_id'), ('feature_type', 'feature_type', 'feature_type'),
    ('qualifier', 'qualifier', 'qualifier'), ('value regex', 'value', 'pattern'),
])
def test_a_missing_rule_token_carries_its_row_and_field_as_a_diagnostic(table, token, column, field):
    cells = dict(record_id='*', feature_type='CDS', qualifier='product', value='x')
    cells[column] = ''
    label = table == 'label override'
    frame = DataFrame([{**cells, **(dict(label_text='x') if label else dict(action='show'))}], index=[4])
    with pytest.raises(ValidationError) as caught:
        (_build_label_override_rules if label else compile_feature_visibility_rules)(frame)
    assert str(caught.value) == f"Missing {token} token in {table} table at row 5."
    assert caught.value.diagnostic == {'code': 'TABLE_INVALID', 'row': 5, 'field': field, 'reason': 'REQUIRED'}
    assert serialize_web_error(caught.value, operation='generate', stage='render') == {
        'code': 'TABLE_INVALID', 'operation': 'generate', 'stage': 'render',
        'context': {'field': field, 'row': 5, 'reason': 'REQUIRED'}}


def test_native_visibility_action_retains_row_and_correction():
    with pytest.raises(ValidationError) as caught:
        compile_feature_visibility_rules(DataFrame([dict(record_id='*', feature_type='CDS', qualifier='product', value='valid', action='PRIVATE_ACTION')]))
    model = serialize_web_error(caught.value, operation='generate', stage='render')
    assert model['code'] == 'TABLE_INVALID'
    assert model['context'] == {'field': 'action', 'row': 1, 'reason': 'VISIBILITY_ACTION'}
    assert 'PRIVATE_' not in json.dumps(model)


def test_visibility_action_refusal_carries_its_row_as_a_diagnostic():
    # The producer names the row in its diagnostic, so the Web reads it without parsing the message text.
    rows = [dict(record_id='*', feature_type='CDS', qualifier='product', value='valid', action=action)
            for action in ('show', 'PRIVATE_ACTION')]
    with pytest.raises(ValidationError) as caught:
        compile_feature_visibility_rules(DataFrame(rows))
    assert str(caught.value) == (
        "Invalid action in feature visibility table at row 2: 'PRIVATE_ACTION'. Use show, off, or exclude_matching. "
        "Accepted aliases are on, hide, false, and 0; suppress is deprecated and maps to exclude_matching.")
    assert caught.value.diagnostic == {'code': 'TABLE_INVALID', 'row': 2, 'field': 'action', 'reason': 'VISIBILITY_ACTION'}
    without_row = ValidationError('Invalid action.', diagnostic=caught.value.diagnostic)
    assert serialize_web_error(without_row, operation='generate', stage='render')['context'] == {
        'field': 'action', 'row': 2, 'reason': 'VISIBILITY_ACTION'}


def test_render_json_failure_reports_actual_request_stage(helpers, capsys):
    model = helpers['run_canonical_request_wrapper']('{PRIVATE_JSON', '{}', '/PRIVATE_PATH')['error']
    assert model == {'code': 'HELPER_PROTOCOL', 'operation': 'generate',
                     'stage': 'request-validation', 'context': {'reason': 'JSON_FORMAT'}}
    assert capsys.readouterr() == ('', '')


def test_explicit_cause_cycles_and_invalid_identifiers_stay_bounded():
    error = RuntimeError('PRIVATE_ERROR')
    error.__cause__ = error
    error._web_error_stage = ['PRIVATE_STAGE']
    model = serialize_web_error(error, operation=['PRIVATE_OPERATION'], stage=['PRIVATE_STAGE'])
    assert model == {'code': 'UNKNOWN', 'operation': 'unknown', 'stage': 'unknown', 'context': {}}


@pytest.mark.parametrize(('validator', 'field', 'reason'), [
    ('normalize_collinearity_anchor_mode', 'collinear_anchor_mode', 'COLLINEAR_ANCHOR_MODE'),
    ('normalize_collinearity_color_mode', 'collinear_color_mode', 'COLLINEAR_COLOR_MODE'),
    ('normalize_collinearity_search_scope', 'collinear_search_scope', 'ADJACENT_ALL'),
])
def test_native_comparison_choice_corrections(validator, field, reason):
    from gbdraw.analysis import collinearity
    with pytest.raises(ValidationError) as caught:
        getattr(collinearity, validator)('PRIVATE_OPTION')
    result = serialize_web_error(caught.value, operation='convertLosatpPairsToGenomicPayload', stage='helper')
    assert result['code'] == 'INPUT_INVALID'
    assert result['context'] == {'field': field, 'reason': reason}


def test_missing_gff_fasta_match_keeps_correction_without_record_name():
    error = ParseError(
        "No matching FASTA record found for GFF record PRIVATE_RECORD. "
        "Please ensure that all GFF records have corresponding FASTA entries."
    )
    model = serialize_web_error(error, operation='generate', stage='render')
    assert model['code'] == 'FASTA_REQUIRED'
    assert model['context'] == {'reason': 'GFF_FASTA_MATCH'}
    assert 'PRIVATE_' not in json.dumps(model)


def test_unknown_config_path_keeps_correction_without_private_path():
    from gbdraw.config.modify import validate_config_overrides
    with pytest.raises(ValidationError) as caught:
        validate_config_overrides({'PRIVATE_PATH': 1})
    model = serialize_web_error(caught.value, operation='validateConfigOverrides', stage='helper')
    assert model['code'] == 'INPUT_INVALID'
    assert model['context'] == {'field': 'configOverrides', 'reason': 'UNKNOWN_CONFIG_PATH'}
    assert 'PRIVATE_' not in json.dumps(model)


def test_undecodable_input_is_unreadable_not_unclassified_validation(helpers, tmp_path):
    # CI-08: UnicodeDecodeError is a ValueError, so the validation flag hid the
    # INPUT_UNREADABLE branch and a gzip GenBank read VALIDATION_UNCLASSIFIED.
    error = UnicodeDecodeError('utf-8', b'\x1f\x8b', 0, 1, 'invalid start byte')
    assert serialize_web_error(error, operation='listSequenceRecords', stage='helper')['code'] == 'INPUT_UNREADABLE'
    wrapped = ValidationError('Could not decode PRIVATE')
    wrapped.__cause__ = error
    assert serialize_web_error(wrapped, operation='generate', stage='request-validation')['code'] == 'INPUT_UNREADABLE'
    damaged = tmp_path / 'PRIVATE.gbk'
    damaged.write_bytes(b'\x1f\x8b\x08\x00' + bytes(range(128, 256)))
    result = json.loads(helpers['list_sequence_records'](str(damaged), 'genbank'))
    # A gzip file reads like a plain one; a damaged gzip stream is a file cut off or damaged (OV-1258).
    assert result['error'] == {'code': 'INPUT_UNREADABLE', 'operation': 'listSequenceRecords',
                               'stage': 'helper', 'context': {'reason': 'GENBANK_PARSE'}}
    import gzip
    gzipped = tmp_path / 'PRIVATE.gbk.gz'
    gzipped.write_bytes(gzip.compress(HMMT_GENBANK.read_bytes()))
    listed = json.loads(helpers['list_sequence_records'](str(gzipped), 'genbank'))
    assert [record['record_id'] for record in listed['records']] == ['NC_012920.1']


HMMT_GENBANK = Path(__file__).resolve().parent / 'test_inputs' / 'HmmtDNA.gbk'


def test_a_genbank_file_cut_off_names_the_cause_at_inspection_and_generate(helpers, tmp_path):
    # OV-1258: a GenBank file cut off inside its feature table was "An input
    # could not be read" with no reason.
    path = tmp_path / 'PRIVATE.gbk'
    path.write_bytes(HMMT_GENBANK.read_bytes()[:3000])
    listed = json.loads(helpers['list_sequence_records'](str(path), 'genbank'))
    assert listed['error']['code'] == 'INPUT_UNREADABLE'
    assert listed['error']['context'] == {'reason': 'GENBANK_PARSE'}
    from gbdraw.io.genome import load_gbks
    with pytest.raises(ParseError) as caught:
        load_gbks([str(path)])
    model = serialize_web_error(caught.value, operation='generate', stage='render')
    assert (model['code'], model['context']) == ('INPUT_UNREADABLE', {'reason': 'GENBANK_PARSE'})


def test_a_genbank_record_without_sequence_is_an_input_error_not_an_engine_failure(helpers, tmp_path):
    # OV-1258: a LOCUS without ORIGIN read as RENDER_FAILED "Python exception: ValueError".
    path = tmp_path / 'PRIVATE.gbk'
    path.write_text('LOCUS       PRIVATE 10 bp DNA linear 01-JAN-2000\nFEATURES\nORIGIN\n//\n')
    listed = json.loads(helpers['list_sequence_records'](str(path), 'genbank'))
    assert listed['error']['code'] == 'INPUT_UNREADABLE'
    assert listed['error']['context'] == {'reason': 'SEQUENCE_UNDEFINED'}
    from Bio import SeqIO
    record = next(SeqIO.parse(str(path), 'genbank'))
    try:
        bytes(record.seq)
    except ValueError as error:
        model = serialize_web_error(error, operation='generate', stage='render')
    assert (model['code'], model['context']) == ('INPUT_UNREADABLE', {'reason': 'SEQUENCE_UNDEFINED'})
    assert 'PRIVATE' not in json.dumps(listed)


GFF_INPUTS = Path(__file__).resolve().parent / 'test_inputs'


@pytest.mark.parametrize(('gff', 'fasta', 'reason'), [
    (b'##gff-version 3\n', None, 'GFF_NO_FEATURES'),
    (None, b'PRIVATE plain text\n', 'FASTA_NO_ENTRIES'),
    (None, b'', 'FASTA_NO_ENTRIES'),
])
def test_a_gff3_or_fasta_slot_file_without_entries_says_which(helpers, tmp_path, gff, fasta, reason):
    # OV-1257: these read "Input validation failed" or "Supply a matching FASTA input".
    gff_path = tmp_path / 'PRIVATE.gff3'
    fasta_path = tmp_path / 'PRIVATE.fasta'
    gff_path.write_bytes(gff if gff is not None else (GFF_INPUTS / 'NC_013668.gff3').read_bytes())
    fasta_path.write_bytes(fasta if fasta is not None else (GFF_INPUTS / 'NC_013668.fasta').read_bytes())
    listed = json.loads(helpers['list_gff_fasta_records'](str(gff_path), str(fasta_path)))
    assert listed['error'] == {'code': 'NO_RECORDS', 'operation': 'listGffFastaRecords',
                               'stage': 'helper', 'context': {'reason': reason}}


def test_a_fasta_with_text_before_its_first_entry_reads_under_every_biopython(helpers, tmp_path):
    # Biopython 1.85 skips text before the first ">" line and 1.88 refuses it;
    # gbdraw reads such a file the same way under both.
    gff_path = tmp_path / 'PRIVATE.gff3'
    fasta_path = tmp_path / 'PRIVATE.fasta'
    gff_path.write_bytes((GFF_INPUTS / 'NC_013668.gff3').read_bytes())
    fasta_path.write_bytes(b'notes before the entries\n\n' + (GFF_INPUTS / 'NC_013668.fasta').read_bytes())
    listed = json.loads(helpers['list_gff_fasta_records'](str(gff_path), str(fasta_path)))
    assert 'error' not in listed
    assert [record['record_id'] for record in listed['records']] == ['NC_013668.3']


@pytest.mark.parametrize(('content', 'reason'), [
    (b'', 'EMPTY_FILE'),
    (b'\n  \r\n', 'EMPTY_FILE'),
    (b'\n>PRIVATE_ID description\nACGT\n', 'FASTA_IN_GENBANK'),
    (b'<?xml version="1.0"?>\n<svg PRIVATE/>\n', 'NOT_GENBANK'),
    (b'PRIVATE plain text\n', 'NOT_GENBANK'),
])
def test_a_genbank_slot_file_without_records_says_what_it_looks_like(helpers, tmp_path, content, reason):
    # UJ-07: every file without a GenBank record read "No records were found".
    path = tmp_path / 'PRIVATE.gbk'
    path.write_bytes(content)
    result = json.loads(helpers['list_sequence_records'](str(path), 'genbank'))
    assert result['error'] == {'code': 'NO_RECORDS', 'operation': 'listSequenceRecords',
                               'stage': 'helper', 'context': {'reason': reason}}
    assert 'PRIVATE' not in json.dumps(result)


@pytest.mark.parametrize('stage', ['render', 'result-admission', 'request-validation'])
def test_a_memory_error_is_the_memory_refusal_by_its_class_raised_or_as_a_cause(stage):
    # PD-OI-125 (OV-3027): the SVG writer raised ExportError from the MemoryError of a large figure; it was a RENDER_FAILED
    # ("fails the same way"). The class decides, anywhere in the explicit cause chain that the adapter reads (the
    # first 8 links, gbdraw.exceptions.explicit_causes), never the message.
    wrapped = ExportError('Failed to generate SVG: PRIVATE_SENTINEL')
    wrapped.__cause__ = MemoryError('PRIVATE_SENTINEL')
    twice = ValueError('PRIVATE_SENTINEL')
    twice.__cause__ = ExportError('Failed to generate SVG: PRIVATE_SENTINEL')
    twice.__cause__.__cause__ = MemoryError('PRIVATE_SENTINEL')
    for error in (MemoryError(), wrapped, twice):
        result = serialize_web_error(error, operation='generate', stage=stage)
        assert result == {'code': 'OUT_OF_MEMORY', 'operation': 'generate', 'stage': stage, 'context': {}}
    # A message that names memory is not a MemoryError.
    assert serialize_web_error(ExportError('MemoryError'), operation='generate', stage='render')['code'] == 'RENDER_FAILED'


def test_every_web_json_helper_tags_an_operation_the_error_boundary_keeps(helpers):
    """Each Python helper the Worker calls names its failures by an operation that `serialize_web_error` keeps;
    any other tag reaches the page as `unknown`."""
    tags = {name: operation for name, (_, operation) in helpers['_WEB_JSON_HELPERS'].items()}
    assert {name: tag for name, tag in tags.items() if tag not in OPERATIONS} == {}
    assert tags['synthesize_catalog_color_rules_json'] == 'synthesizeColorRules'

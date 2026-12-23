"""Exercise the exact embedded Python render/helper boundary for Node transport tests."""
from __future__ import annotations

import builtins
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

# Resolve native producers from the same checkout as the embedded Web helpers.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from gbdraw.api import CircularDiagramOptions, CircularDiagramRequest, ColorOptions, InMemoryRecordSource, RecordInput
from gbdraw import exceptions
from gbdraw.session import build_session_document
from gbdraw.api import render as api_render
from gbdraw.web_support import request_render
from tests.test_web_catalog_sequences import _rendered
from tests.utils.session_drawing_view import drawing_view

# A native failure inside a real engine phase: the phase function it replaces.
ENGINE_PHASES = {'render': 'render_request', 'result-admission': 'build_feature_catalog_item'}


def python_helpers():
    source = (Path(__file__).resolve().parents[3] / 'gbdraw/web/js/app/python-helpers.js').read_text()
    namespace = {}
    exec(source.split('`', 1)[1].rsplit('`', 1)[0], namespace)
    return namespace


def render_failure(namespace, pattern, display_start=None, genbank_text=None, config_overrides=None):
    record = SeqRecord(Seq('ATGC' * 25), id='PRIVATE_RECORD_SENTINEL')
    record.annotations['molecule_type'] = 'DNA'
    # The one drawing of the Session 49 the Python writer writes, as its one-drawing view.
    session_document = build_session_document(CircularDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
        options=CircularDiagramOptions(colors=ColorOptions(color_table=DataFrame([
            dict(feature_type='CDS', qualifier_key='product', value='VALID_PLACEHOLDER', color='#ff0000', caption='')
        ]))),
    ))
    document = drawing_view(session_document.to_dict())
    if display_start is not None:
        document['renderRequest']['records'][0]['display']['startCoordinate'] = display_start
    if config_overrides is not None:
        document['renderRequest']['diagramOptions']['configOverrides'].update(config_overrides)
    with TemporaryDirectory(prefix='structured-error-') as root:
        workspace = Path(root) / 'gbdraw-web-render-1'
        resources = workspace / 'resources'
        resources.mkdir(parents=True)
        (workspace / '.gbdraw-worker-render-workspace').touch()
        paths = {}
        for index, resource_id in enumerate(document['resources']):
            path = resources / f'{index}.bin'
            data = session_document.resources.read(resource_id)
            if resource_id == 'colors-color-table':
                data = data.replace(b'VALID_PLACEHOLDER', pattern.encode('utf-8'))
            if genbank_text is not None and resource_id.endswith('-genbank'):
                data = genbank_text.encode('utf-8')
            path.write_bytes(data)
            paths[resource_id] = str(path)
        result = namespace['run_canonical_request_wrapper'](
            json.dumps(document['renderRequest']), json.dumps(paths), str(workspace))
        assert not workspace.exists()
        return result


def engine_phase_failure(namespace, name, stage):
    exception = getattr(exceptions, name, None) or getattr(builtins, name)

    def fail(*_args, **_kwargs):
        raise exception('PRIVATE_EXCEPTION_SENTINEL')

    phase = ENGINE_PHASES[stage]
    original = getattr(request_render, phase)
    setattr(request_render, phase, fail)
    try:
        return render_failure(namespace, 'VALID_PLACEHOLDER')
    finally:
        setattr(request_render, phase, original)


def svg_write_memory_failure(namespace):
    """The engine runs out of memory while it writes the SVG: the writer raises ExportError from the MemoryError
    (gbdraw/api/render.py save_figure_to), as the second human chromosome 1 render did (OV-3027)."""

    def fail(*_args, **_kwargs):
        raise MemoryError()

    original = api_render.write_svg_document
    api_render.write_svg_document = fail
    try:
        return render_failure(namespace, 'VALID_PLACEHOLDER')
    finally:
        api_render.write_svg_document = original


def catalog_rules_failure(namespace, with_feature, arguments):
    """The rule match of the diagram Worker over a committed request of one record (with one CDS whose product is
    'unrelated', or none), with the rule arguments the test sends. The Worker's entry reads the inputs the last
    Generate prepared; its error boundary is the same for the native function, which this oracle calls."""

    features = [SeqFeature(FeatureLocation(0, 9, strand=1), type='CDS', qualifiers={'product': ['unrelated']})]
    record = SeqRecord(Seq('ATGAAATAA'), id='private', features=features if with_feature else [])
    helpers = namespace['_WEB_JSON_HELPERS']
    helpers['evaluate_catalog_rules_json'] = (namespace['evaluate_catalog_rules_json'], 'evaluateCatalogRules')
    with TemporaryDirectory(prefix='catalog-rules-') as root, _rendered(Path(root), record) as (request, paths, output, _):
        return json.loads(namespace['call_web_json_helper'](
            'evaluate_catalog_rules_json', json.dumps(request), json.dumps(paths), output, *arguments))


def main():
    payload = json.load(sys.stdin)
    namespace = python_helpers()
    if payload.get('raise'):
        result = [engine_phase_failure(namespace, name, stage) for name, stage in payload['raise']]
    elif payload.get('svgWriteMemoryError'):
        result = svg_write_memory_failure(namespace)
    elif any(payload.get(key) is not None for key in ('displayStart', 'genbankText', 'configOverrides')):
        result = render_failure(namespace, 'VALID_PLACEHOLDER', payload.get('displayStart'), payload.get('genbankText'),
                                payload.get('configOverrides'))
    elif payload.get('catalogRules'):
        result = catalog_rules_failure(namespace, payload['catalogRules']['withFeature'], payload['catalogRules']['args'])
    elif payload.get('render'):
        result = render_failure(namespace, payload['pattern'])
    else:
        result = json.loads(namespace['call_web_json_helper'](payload['helper'], *payload['args']))
    print(json.dumps(result))


if __name__ == '__main__':
    main()

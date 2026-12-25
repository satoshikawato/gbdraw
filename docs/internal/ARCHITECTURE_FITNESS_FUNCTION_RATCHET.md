# gbdraw architecture fitness-function ratchet

Status: normative repository policy

This document defines how gbdraw evaluates architecture-bearing changes. It is
the authority for ratchet definitions, review evidence, exceptions, and merge
decisions. `CLAUDE.md` owns the repository architecture, and
`gbdraw/web/CLAUDE.md` records the current Web runtime path and module owners.
Those documents link here when a change can alter an owner or path.

The normative CI lifecycle, independent Gate and Review results, workflow
ownership, and self-authorization boundaries are defined in
[`WEB_CHANGE_POLICY.md`](./WEB_CHANGE_POLICY.md). A Review result can require
human attention without changing the executable Gate result.

Architecture-to-behavior traceability, product-impact classification, Decision
Pack semantics, and product-decision eligibility are defined in
[`PRODUCT_IMPACT_RATCHET.md`](./PRODUCT_IMPACT_RATCHET.md). That policy does not
redefine semantic owner, canonical path, `OE`, `PE`, or `CB`, and it cannot
waive an architecture Gate failure.

The initial executable scope is the Web application. Human review applies to
architecture-bearing changes across the repository. The ratchet protects
convergence without treating fewer files or fewer lines as an architecture
goal.

## Architecture models and reflexion results

The ratchet compares declared intent with facts derived from source:

```text
Intended architecture model
  = this normative policy
  + inert architecture-rule registry
  + privileged path policy
  + exact accepted violations, when present

Source architecture model
  = trusted detector results for imports and registered evidence
  + executable ownership and canonical-entry markers
  + exact compatibility evidence

Reflexion result
  = pure comparison of intended authority with source facts
```

The intended model is split by concern. No file independently owns the entire
model. The source model contains only facts produced by registered detectors.
Heuristic names may be reported, but they are not evidence of semantic
ownership.

A reflexion result uses these source observations:

- `CONFORMING`: the required owner, path, or relation is present.
- `DIVERGENT`: source contains an unapproved owner, relation, path, or other
  registered violation.
- `ABSENT_REQUIRED`: a required owner, path, or relation is missing.

Frozen rules add baseline relations for accepted, new, and fixed violations.
The report fields and decisions are defined under [Enforcement modes](#enforcement-modes-and-results).

## Definitions

### Architecture fitness function

An architecture fitness function is a deterministic or explicitly reviewed
test of whether a selected architectural characteristic remains within its
intended constraints. Each fitness function must state its architectural
meaning, owner, scope, and decision rule.

A fitness function may be a hard invariant, an exact frozen-rule ratchet, a
differential metric, or a non-blocking trend diagnostic. A count alone is not
an architecture fitness function.

### Module

A module is a physical source file. Module count is not an architecture
maturity measure by itself.

A module may be added as the single owner of a new capability, as private
decomposition under an existing owner, or as a consolidation that removes the
superseded decision points in the same change.

### Semantic owner

A semantic owner is a location that independently determines at least one of
these properties:

- canonical representation or default value;
- validity, normalization, or migration;
- a state mutation invariant or resource lifecycle;
- equivalence or fallback selection;
- an authoritative transformation between representations.

A caller that invokes an owner without deciding these matters is not another
semantic owner.

### Privileged operator

A privileged operator is a location permitted to execute a sensitive
operation, such as constructing a Worker, replacing the current Result,
building the canonical render request, staging resource payloads, or admitting
SVG.

Several privileged operator locations can be valid while one semantic owner
defines the operation. The existing `allowedPrivilegedOwners` key in
`tools/web-change-policy.json` names an operator-location allowlist despite its
historical key name.

### Importer

An importer depends on another module's interface. High fan-in to one canonical
owner can be desirable. Uncontrolled privileged fan-out from feature modules is
not.

### Canonical path

A canonical path is the one supported production path by which behavior reaches
its authoritative boundary. Adapters may translate surface input, but they must
not create an independent schema, validation rule, normalization rule,
lifecycle, or fallback path.

### Compatibility path

A compatibility path is an active reader, migrator, branch, fallback, dual
schema, retired-field promotion, or protocol switch that exists only to accept
or preserve a superseded contract.

Persisted-format compatibility requires evidence that the old contract existed
in the first-parent history of `main` or in a release tag, a representative
positive fixture, a named schema namespace, and a removal condition when
removal is possible.

### Private decomposition

Private decomposition is a helper under an existing owner that introduces no
new mutable authority, validation, normalization, migration, lifecycle,
canonical path, privileged dependency, or unnecessary public export.

### Architecture-bearing change

A change is architecture-bearing when it adds, removes, moves, duplicates, or
redefines any of the following:

- a semantic owner or canonical path;
- a compatibility path;
- a privileged operator or importer;
- reactive source-of-truth state;
- a Worker or resource lifecycle;
- a parser or interpreter for an externally owned semantic system;
- a public contract or persisted representation;
- an abstraction that replaces or parallels an execution path.

Line count and file count do not decide whether a change is
architecture-bearing.

### Accepted deterministic violation

An accepted deterministic violation is one stable, exact violation identity
that is temporarily tolerated so a valuable rule can be enabled on an existing
base. It is not a privileged permission, metric snapshot, broad ignore,
compatibility contract, or approval of the current design.

### Active detector evidence contract

An active detector evidence contract is a versioned detector ID referenced by
an active rule. The ID fixes the subject category, source scope, positive and
negative classification semantics, and canonical subject grammar.

Detector code is reviewed trusted code. Fixtures and unchanged-base output
comparisons characterize it, but cannot prove semantic equivalence for
arbitrary source. During the initial rollout, an executable change to an active
detector or any transitive shared detection helper requires a new detector ID.

### Pure evaluator

The pure evaluator receives normalized source facts and already-loaded inert
authority as data. It returns deterministic schema, set, graph, and decision
results. It does not discover source facts or read, write, or own repository
authority.

## Reviewed architecture-debt model

For capability \(c\), semantic owner excess is:

\[
OE_c = \max(0, O_c - T_c)
\]

\(O_c\) is the number of independent repository locations that determine the
capability's semantics. \(T_c\) is the required number of owners, normally one.
When semantics are delegated to an external platform, \(T_c\) can be zero
inside the repository.

Total owner excess is:

\[
OE = \sum_c OE_c
\]

For behavior \(b\), canonical path excess is:

\[
PE_b = \max(0, P_b - 1)
\]

\(P_b\) is the number of independently meaningful production paths that
implement the behavior. Total path excess is:

\[
PE = \sum_b PE_b
\]

Compatibility burden is:

\[
CB = \text{number of active compatibility paths}
\]

The reviewed vector is:

\[
D_{reviewed} = (OE, PE, CB)
\]

Do not reduce this vector to a weighted score. A decrease in one component must
not hide an increase in another.

`OE`, `PE`, and `CB` are gbdraw-specific architecture fitness functions used in
review. Static analysis must not claim to calculate their complete
repository-wide values. A file-level detector cannot identify every independent
decision within a file, and an unregistered decision may have no deterministic
marker. Machine reports must name the observation they actually count, such as
registered definition locations or observed canonical entry edges.

### Exact changed-scope arithmetic

Full changed-scope sets and arithmetic are exception evidence. They are required
only when at least one of these conditions applies:

- `delta(OE) > 0`;
- `delta(PE) > 0`;
- `delta(CB) > 0` for a new persisted compatibility path;
- an accepted deterministic violation is added;
- multiple canonical owners or paths are intentionally retained; or
- a hard invariant receives a time-bounded waiver.

The last case records governance evidence; it does not turn a failing
deterministic check into a passing one. Authority and checker changes still
follow the separation and bootstrap order in `WEB_CHANGE_POLICY.md`.

For an exception, humans select the changed capabilities, behaviors,
compatibility namespaces, and complete before and after sets. Static analysis
may provide observations for that review, but it cannot infer complete
repository-wide `OE`, `PE`, or `CB` values.

Declare one owner-excess row for every changed capability. Each row has a stable
row ID, the semantic owner sets before and after, `O before`, `T before`, `O
after`, and `T after`. The declared sets and inputs must reproduce:

\[
OE_{before} = \max(0, O_{before} - T_{before})
\]

\[
OE_{after} = \max(0, O_{after} - T_{after})
\]

\[
\operatorname{delta}(OE) = OE_{after} - OE_{before}
\]

Declare one path-excess row for every changed behavior. Each row has a stable
row ID, the canonical production path sets before and after, `P before`, and `P
after`. The declared sets and inputs must reproduce `PE before`, `PE after`, and
`delta(PE)` using the path-excess formula above.

Declare one compatibility-burden row for every changed compatibility namespace.
Each compatibility path has a stable ID. The before and after ID sets must
reproduce `CB before`, `CB after`, and `delta(CB) = CB after - CB before`.

Sum every declared row for each component to obtain the exact changed-scope
totals:

```text
OE before -> OE after; delta(OE) = OE after - OE before
PE before -> PE after; delta(PE) = PE after - PE before
CB before -> CB after; delta(CB) = CB after - CB before
```

Every displayed value and delta is an integer. Multiple changed capabilities,
behaviors, or compatibility namespaces require multiple rows; sum those rows
explicitly. If an exception packet has no changed rows for a component, declare
`none` and record `0 -> 0; delta = 0` for that component.

## Required author evidence

An ordinary non-increasing change records concise decision evidence:

- what owner, path, or responsibility changes;
- its canonical location before and after;
- the superseded location removed, or the reason it remains;
- user-visible behavior verification;
- applicable deterministic checks;
- for each heavy derived value it adds, moves, or removes: owner, trigger,
  input, consumer, lifetime, and retired path (see
  [Computation ownership](#computation-ownership)); and
- rollback.

This concise form covers private decomposition, a one-for-one owner move, path
consolidation, deletion, and unchanged architecture when none of the exception
conditions above applies. It does not require an empty multi-row table or a
dedicated maintainer approval permalink.

For an `ARCHITECTURE_EXCEPTION`, the author records the exact changed-scope rows
and totals. The declaration includes:

- the capability or behavior and why the selected scope is complete;
- semantic owner sets, `O`, `T`, `OE`, and `delta(OE)` before and after for each
  changed capability;
- canonical production path sets, `P`, `PE`, and `delta(PE)` before and after for
  each changed behavior;
- compatibility path stable-ID sets, `CB`, and `delta(CB)` before and after for
  each changed compatibility namespace;
- the exact changed-scope totals obtained by summing all declared rows;
- superseded semantic owners, canonical production paths, and compatibility
  paths in three separate lists;
- the classification of each new module;
- the best non-exception alternative and why it was not selected;
- an expiry or concrete removal condition;
- persisted-compatibility, performance, scientific-output, and deterministic
  checker evidence when applicable; and
- the maintainer's approval (see [Manual architecture review](#manual-architecture-review)).

Use `none` for an empty exception set. Do not replace complete sets with
unsupported repository-wide totals. `<= 0`, `non-positive`, or `yes` alone is
insufficient exception evidence. A favorable delta over an incomplete scope can
hide a parallel owner or path and is invalid.

## Merge acceptance

Architecture merge acceptance uses the independent Gate and Review axes:

```text
Gate = PASS only when every applicable deterministic condition passes
Review = REQUIRED for architecture-bearing or exception work
```

The executable Gate requires all applicable conditions below:

```text
intended behavior is verified by its test or output gate
AND newly introduced registered deterministic violations = 0
AND an implementation PR does not expand the accepted-violation set
AND first-party dependency cycles, including self-imports, = 0
AND unauthorized privileged surface = 0
AND new production dependencies = 0
AND gated performance or scientific-output regressions = 0
AND guard and authority separation remains intact
```

For an ordinary non-increasing change, human review confirms the concise
evidence, complete owner/path scope, and these bounds:

```text
delta(OE) <= 0
AND delta(PE) <= 0
AND delta(CB) <= 0
AND every superseded owner or path is removed in the same change
AND the declared changed-capability scope is complete
```

These inequalities define ordinary acceptance, not a mandatory table format.
Reviewers may ask for more detail when concise evidence does not establish the
bounds or completeness.

An exception may proceed only with the complete packet and the maintainer's
approval described in [Manual architecture review](#manual-architecture-review). Positive debt, a new persisted compatibility path,
retained multiple owners or paths, or an accepted deterministic violation is
never authorized by a label, a passing size review, incomplete arithmetic, or
silence. A hard invariant remains Gate-failing until a separately authorized
and correctly sequenced executable authority change represents the disposition.

A new capability may begin with one new semantic owner without increasing owner
excess. It must also begin with one canonical path.

A change is architecture-convergent when supported behavior is preserved or
improved, the vector does not worsen, and at least one component decreases.

## Computation ownership

Heavy derived values have one owner and are built only for the operation that
needs them. This fitness function keeps repeated construction from returning
unnoticed. It is verified by ordinary Web tests and review. It is not a
registered deterministic rule in `tools/web-architecture-rules.json` and adds
no checker state. A failing CW test fails the job that runs it.

| ID | Rule |
| --- | --- |
| CW-01 | Operation acceptance, selection display, help, and status updates do not build or traverse the canonical request, generated tables, full feature metadata, or SVG and History checkpoints. A comparison switch dispatches no Python or LOSAT work. |
| CW-02 | For one construction purpose, one operation, and one semantic input, a target table or index is built at most once. Real additional consumers use the owner's result. |
| CW-03 | When every label and visibility override is empty, override output builds no feature metadata or index. |
| CW-04 | Required validation, sanitization, and each Generate's rendering are never skipped. Each Generate leaves the page holding an admitted feature catalog equal to a fresh Generate's; it skips serializing, sending, and admitting the catalog only when the page already holds the same catalog revision (a build id with the Worker's epoch; `gbdraw/web/CLAUDE.md`, Runtime data flow). A sanitized children text may be reused only for the same sha256 revision: sanitization is a pure function of its text, so a reused result is the earlier sanitization of byte-identical text, not a skipped one. For the pieces Python writes (whole SVG elements, escaped, no `<!` or `<?`; Python raises otherwise) the joined sanitized pieces equal the sanitization of the whole document; tests verify this, and admission does not claim it for other text. |
| CW-05 | Removing a display-only consumer also removes the producer, subscription, and saved state that existed only for it. |
| CW-06 | The owner can state the scope, input dependency, and lifetime of any reuse. Operation-local reuse is preferred. A long-lived cache needs measured need and an invalidation test. |

"Same" in CW-02 is semantic, not function-name or pointer identity. The owner
defines it from data, record and source identity, overrides, and mode, using
existing operation and source revisions. None of these is a CW-02 duplicate:
- independent before and after observations, even when values coincide;
- a new operation or an explicit retry;
- required validation and rendering.

CW-02 does not mean "compute once and never again".

Initial automated scope:
- values: generated label-override table serialization for bulk label edits;
- operations: comparison switching (No comparison and LOSAT, LOSATN and
  LOSATP), ordinary input (keystroke and blur), and Generate acceptance.

Other computations follow these rules as design-review principles. No
mechanism tracks computation application-wide.

A CW verification passes only when all of these hold:
- the observation sits at the real construction boundary and uses the
  existing `recordStructuralMetric` test hook, History diagnostics, and
  test-helper Worker tracking;
- the metric sink is installed, and a positive control in the same test
  records the metric;
- the test proves that the operation happened, for example that the
  selection changed and History recorded it;
- a missing metric fails. A missing value is not read as zero, and a
  constant-zero record does not prove that work is absent;
- temporary mutations make the targeted tests fail and are then reverted. At
  minimum they are: removing the empty-override early exit, reintroducing
  full feature traversal from status, and duplicating construction on a real
  path. When no second real consumer exists, sensitivity is checked by
  duplicating construction on the real path, not by adding a hypothetical
  consumer.

Observation adds no generic computation registry, observation-only
production state manager, whole-genome hashing, or new dependency tracker.
Review checks both construction counts and response time, so a fast machine
cannot hide duplicated work. [`gbdraw/web/CLAUDE.md`](../../gbdraw/web/CLAUDE.md)
names the current owners.

## Type checking

This is the rule `TYPE-DEBT` of `tools/web-design-rule-guards.json`.

- mypy, pinned in the `typecheck` extra and configured in `[tool.mypy]` of
  `pyproject.toml`, checks `gbdraw/` except `gbdraw/web/`. Third-party
  packages are `Any` to it, so their imports need no `# type: ignore`.
- A file's type debt is its mypy errors plus its `# type: ignore` comments.
  `TYPE_DEBT_BASELINE` in `tests/test_type_check_ratchet.py` is its ceiling
  per file: a file stays at or below its entry, and a file without an entry,
  including a new file, has no debt. Lowering or removing an entry is
  optional. Fix the type, use `typing.cast`, or fix the code instead of adding
  `# type: ignore`.
- Adding or raising an entry is an authority-only change. It and relaxing
  `[tool.mypy]` need the Owner's approval.

The Web modules have their own type rules (R14 in
[`gbdraw/web/CLAUDE.md`](../../gbdraw/web/CLAUDE.md)).

## Python structure

This is the rule `PY-STRUCTURE` of `tools/web-design-rule-guards.json`.
`tests/test_python_structure_ratchet.py` reads `gbdraw/` except `gbdraw/web/`
and holds the layer table, the limits, and the baselines.

- Layers: `LAYERS` puts each unit (a subpackage of `gbdraw`, a module directly
  under it, or `__init__`) in a layer. A module imports from its own layer and
  lower ones. `UPWARD_IMPORTS` lists the upward imports the rule started with,
  marking those only inside functions, so moving one to module level is new;
  a new one fails with its file and line. Imports under `if TYPE_CHECKING:` do
  not count.
- Cycles: module-level imports form no cycle. An import inside a function can
  close one; `IMPORT_CYCLE_SIZES` gives each module in such a cycle its size,
  so no module joins a cycle and no cycle grows.
- Function size: a function stays within `MAX_FUNCTION_STATEMENTS`
  statements and `MAX_FUNCTION_PARAMETERS` parameters. `FUNCTION_STATEMENTS`
  and `FUNCTION_PARAMETERS` hold the larger functions at their size. A
  function's statements are those in its body, the statements of the
  functions and classes nested in it included. A docstring is not a
  statement, and the body of a `lambda` counts as one. Comments, blank lines,
  and line breaks change no count, so rewording or rewrapping a function
  neither lowers nor raises it.
- The statement limit was set on 2026-11-10, when the rule moved from 150
  lines to statements: 150 lines at the median density of the functions of
  100 to 200 lines that day, 2.6 lines a statement, is 58 statements.
- Adding or raising a baseline entry and raising a limit are authority-only
  changes that need the Owner's approval. Lowering or removing an entry is
  optional.
- `LAYERS` is not registered. The Gate keeps the test file from changing beside
  production code, but a pull request that changes only `LAYERS` passes it.
  Moving a unit to another layer loosens the rule for the units it passes, so
  such a pull request waits for the Owner's approval and does not auto-merge.
  A new unit goes into `LAYERS` in a pull request without production code,
  before the code that adds it.

## Web function size

This is the rule `WEB-FUNCTION-SIZE` of `tools/web-design-rule-guards.json`.
`tests/web/function-size-ratchet.test.mjs` reads the modules under
`gbdraw/web/js/`, except the generated `*.generated.js` ones, with the pinned
TypeScript, and holds the limit and the baseline.

- A function stays within `MAX_FUNCTION_STATEMENTS` statements.
  `FUNCTION_STATEMENTS` holds the larger functions at their size; a listed
  function may shrink but not grow.
- A function is each function declaration, function expression, arrow
  function, method, accessor, and constructor, nested ones included. Its
  statements are those in its body, the statements of the functions and
  classes nested in it included, so a nested function counts in the functions
  around it as well: a `create*` factory counts with every function inside it.
  A block and an empty statement are not statements; an arrow function's
  expression body (`=> value`) counts as one, its implicit `return`. Comments,
  JSDoc, blank lines, and line breaks change no count.
- The limit was set on 2026-11-10 the way the Python one was: 150 lines at the
  median density of the Web functions of 100 to 200 lines that day, 1.76
  lines a statement, is 85 statements. Web code has more statements to a line
  than Python code, whose docstrings and wrapped calls take more lines.
- A function is named `<path under gbdraw/web/js/>::<qualified name>`, the
  names of the functions, classes, and named object literals around it and its
  own, joined by `.`. A function expression takes the name it is bound to,
  through the calls around it; a callback bound to no name is named after the
  call it is passed to, such as `forEach()`. Functions with one name in one
  module count as the longest of them. The test's header gives the details.
- A listed function that moves to another module or takes another name is a
  new entry. A split moves out parts within the limit and lowers the entry of
  the function they leave.
- Adding or raising an entry and raising the limit are authority-only changes
  that need the Owner's approval. Lowering or removing an entry is optional.

The same test keeps the logic written in each composition root from growing.
A composition root of the Web owner graph (`compositionRoots` in
`tools/web-owner-graph-detectors.mjs`) should hold wiring: it creates the
owners, passes them to each other as ports, and returns what the app uses.
Logic written in it is reached only through the root, so it cannot be tested
or reused on its own, and it can grow back as wiring leaves the root.

- The root function of a composition root is its top-level function that
  calls a `create*` factory imported from another module; each composition
  root has exactly one.
- The logic of a root is every function of two or more statements whose
  nearest enclosing function is the root function: a `const f = () => {...}`
  statement, a function passed inline to a factory as a port, a method of an
  object literal built in the root, a computed getter, and a watch callback
  alike. Each counts with all its statements, counted as above, so a function
  nested in it counts once, in it.
- A function of one statement written directly in the root function, such as
  the port `drawingTabs: () => state.drawingTabs.value`, is wiring and does
  not count: adding a port is what a composition root is for. A port of two or
  more statements counts, so logic does not leave the count by moving into an
  inline port. A one-statement function inside a counted function counts with
  that function, as the port object of a wrapper such as
  `loadSessionFromFile = (event) => importSessionFromFile(event, {...})` does.
- This check does not count statements written directly in the root body
  (setup-time `if`, `for`, or `try` blocks) or the other top-level functions of
  a root module. The root function's whole size stays bounded by
  `MAX_FUNCTION_STATEMENTS` and its `FUNCTION_STATEMENTS` entry.
- `COMPOSITION_ROOT_LOGIC_STATEMENTS` records the total statements of that
  logic per `<path>::<root function>`; the test also reports how many
  functions make up each total and how many one-statement functions it left
  out. A total may shrink but not grow, and a composition root without
  an entry fails. There is no limit per function.
- When the test fails, move the new logic into a module factory and pass it to
  the root as a port, or shrink other logic in the same root by the same
  number of statements.
- Adding or raising an entry (a new composition root, a renamed root function,
  or more logic) is an authority-only change that needs the Owner's approval.
  An entry whose key names no root function now (the module is no longer a
  composition root, or its root function took another name) is reported as
  removable, whatever its value; lowering or removing an entry is optional.

## Line coverage

This is the rule `COVERAGE-FLOOR` of `tools/web-design-rule-guards.json`.

- `Core (Python 3.14)` measures the total line coverage of `gbdraw/` except
  `gbdraw/web/` and fails below `fail_under` in `[tool.coverage.report]` of
  `pyproject.toml` ([Line coverage](SELECTIVE_CI.md#line-coverage) in the CI
  tiers).
- `MAX_UNCOVERED_PERCENT` in `tests/test_coverage_floor.py` holds the floor as
  the share of lines that may stay uncovered: `fail_under` equals 100 minus it.
  The test also fails when a workflow passes `--cov-fail-under` or the `core`
  job runs its tests without `--cov`.
- Raising the floor lowers `MAX_UNCOVERED_PERCENT` in the same pull request and
  is optional. Raising `MAX_UNCOVERED_PERCENT`, which lowers the floor, is an
  authority-only change that needs the Owner's approval.

## SVG 1.1 vocabulary

This is the rule `SVG11-VOCABULARY` of `tools/web-design-rule-guards.json`.

- Every SVG in `tests/reference_outputs/` is well-formed XML with an SVG `svg`
  root. Each element is an SVG 1.1 element that its parent's content model
  allows, and each attribute, namespace declarations included, is one the
  SVG 1.1 DTD declares for that element.
- `tests/test_reference_svg_vocabulary.py` reads the W3C DTD
  `tests/fixtures/svg11-flat-20110816.dtd`, kept unchanged with its notice and
  pinned by its SHA-256, with the Python standard library.
- `SVG11_EXTENSIONS` in the same test lists, as `fnmatch` patterns with a
  reason each, the names outside SVG 1.1 that gbdraw writes on purpose: the
  `data-*` attributes of the interactive metadata, `aria-hidden`, and the
  `xmlns:ev` declaration that svgwrite writes. The test fails when an entry is
  no longer used.
- Adding an entry is an authority-only change that needs the Owner's approval.
  Removing one is optional.

## Scenario declarations

This is the rule `SCENARIO-DECLARATION` of `tools/web-design-rule-guards.json`.

- Every long option of `gbdraw circular`, `gbdraw linear` and `gbdraw render`
  (their `--help`) belongs to a capability of `docs/scenarios/manifest.json`:
  `CLI_OPTION_CAPABILITIES` in `tests/test_scenario_declarations.py` places it
  in the capability whose public owner page documents it.
- A new option is placed there, or, when no capability fits, goes with a new
  capability that has its scenario and public owner in the manifest
  ([Changing documentation](../../CONTRIBUTING.md#changing-documentation)).
- `UNDECLARED_CLI_OPTIONS` in the same test lists the options that no
  capability covers today. Adding an option to it is an authority-only change
  that needs the Owner's approval; moving one to `CLI_OPTION_CAPABILITIES` is
  optional. The test fails when an entry names an option that no longer
  exists.

## axe violations

This is the rule `AXE-VIOLATIONS` of `tools/web-design-rule-guards.json`.

- `tests/web/axe-accessibility.playwright.spec.js` runs axe-core, pinned
  exactly as a devDependency in `package.json`, with its default rules on the
  Web app's start page and after one Circular and one Linear Generate, once
  the finite CSS animations have finished.
- `AXE_VIOLATIONS` in the same spec holds, per state and axe rule id, the
  number of elements that violate the rule today. The test fails when a rule
  finds more elements than its entry allows, or any element where it has no
  entry, and it names the entries that could be lowered.
- Adding or raising an entry is an authority-only change that needs the
  Owner's approval, also when a newer axe-core finds more. Lowering or
  removing one is optional.

## Whole record sequence copies

This is the rule `SEQUENCE-COPIES` of `tools/web-design-rule-guards.json`.

- A record's sequence is read from its input file on demand, through
  `gbdraw/io/record_sequences.py`. A whole copy of it holds 1 byte per base or
  more, so whole copies do not spread.
- `tests/test_record_sequence_copies.py` reads `gbdraw/` except `gbdraw/web/`
  and that module, and finds `str()` or `bytes()` of a `.seq` attribute or of a
  name `seq` or `sequence`, every `reverse_complement()` call, `+` with a `.seq`
  operand, `.join` over `.seq` values, `SeqIO.write`, and `SeqIO.parse` or
  `SeqIO.read` outside the record readers of `gbdraw/io/genome.py`.
- `SITES` in the same test holds, per file, function and kind, the number of
  such sites today. The test fails on a site without an entry or beyond its
  count, and on an entry whose sites are gone.
- Adding or raising an entry is an authority-only change that needs the
  Owner's approval. Lowering or removing one is optional, and is done in the
  pull request that reads that sequence in pieces.

## Feature objects outside the feature table

This is the rule `FEATURE-OBJECTS` of `tools/web-design-rule-guards.json`.

- `gbdraw/io/feature_table.py` is the one module that reads the features of
  a GenBank or EMBL file, into a table, and builds the Biopython `SeqFeature`
  of a row; `gbdraw/io/gff3_records.py` builds them from GFF3 rows. A
  `SeqFeature` costs far more memory than its row, so code that builds feature
  objects or reads them from a record does not spread.
- `tests/test_feature_objects.py` reads `gbdraw/` except `gbdraw/web/` and
  those two modules, and finds `SeqIO.parse` or `SeqIO.read` of a format other than
  a literal `"fasta"`; `parse`, `parse_records` or `feed` of a Biopython
  flat-file scanner (`Bio.GenBank.Scanner`); `_flip` or `_shift` called on a
  name ending in `feature` or `features`; `GFF.parse`; `SeqFeature(`
  construction; every use of `.sub_features`; and reads of `.features` on a
  record (a parameter annotated with `SeqRecord`, or a name `rec`, `crop`,
  `recut`, `source`, or one ending in `record` or `records`, unless it is a
  parameter annotated with another type), including
  `getattr(<record>, "features", ...)`. The test's docstring gives the exact
  forms.
- `SITES` in the same test holds, per kind, the number of such sites today;
  the two kinds of flat-file parse (`SeqIO` and a scanner) count as one. As
  with the two R6 site counts, a total per kind means that moving or renaming
  a function, or moving a site to another module, changes nothing. The test
  fails when a kind's total rises, naming its sites, and when a total falls
  below its entry.
- Adding or raising an entry is an authority-only change that needs the
  Owner's approval. Lowering or removing one is done in the pull request that
  removes those sites; the test fails until it is.

## Evidence examples

These examples use changed-scope sets. They do not assert repository-wide
totals.

### Ownership convergence

```text
Capability: render request construction
Owners before:
  {services/session-request.js, app/legacy-request.js}
O before: 2
T before: 1
OE before: 1
Owners after:
  {services/session-request.js}
O after: 1
T after: 1
OE after: 0
Superseded owner removed:
  app/legacy-request.js
Review result:
  OE 1 -> 0; delta(OE) = -1
```

Moving an owner can preauthorize the destination in inert authority, but the
runtime change must remove the old owner when it activates the new one.

### Canonical path switch

```text
Behavior: Generate reaches render-request construction
Paths before:
  {app/run-analysis.js -> services/session-request.js}
P before: 1
PE before: 0
Paths after:
  {app/generate.js -> services/session-request.js}
P after: 1
PE after: 0
Superseded path removed:
  app/run-analysis.js -> services/session-request.js
Review result:
  PE 0 -> 0; delta(PE) = 0
```

The authority may list both edges during a staged move. Source must still have
exactly one active edge.

### Compatibility contraction

```text
Schema namespace: saved-session
Compatibility paths before:
  {saved-session:v4-to-v5}
CB before: 1
Compatibility paths after:
  none
CB after: 0
Removed path:
  saved-session:v4-to-v5
Review result:
  CB 1 -> 0; delta(CB) = -1
```

A new compatibility ID requires the persisted-format evidence named in the
definition. A branch-only intermediate format is rewritten to the current
format instead of gaining a migration.

### Exact accepted-violation contraction

```text
Accepted subjects before:
  {canonical-path.example:app/old.js->services/example.js}
Observed violations after:
  none
Accepted subjects after:
  none
Authority change:
  remove exactly the fixed subject in the same PR
```

Keeping the fixed subject is stale authority and fails. Removing it while its
violation remains is an invalid authority change and fails.

## Authority and trust boundaries

| Concern | Owner |
| --- | --- |
| Definitions, formulas, exceptions, and acceptance | `docs/internal/ARCHITECTURE_FITNESS_FUNCTION_RATCHET.md` |
| Repository architecture and cross-surface convergence | `CLAUDE.md` |
| Current Web runtime path and module ownership | `gbdraw/web/CLAUDE.md` |
| Executable registered source-fact detection | `tools/web-architecture-detectors.mjs` |
| Pure schema, set, graph, and decision mechanics | `tools/web-architecture-evaluation.mjs` |
| Intended owner and canonical-path rules | `tools/web-architecture-rules.json` |
| Exact accepted violations, when enabled and nonempty | `tools/web-architecture-violations.json` |
| Privileged operator and importer permissions | `tools/web-change-policy.json` |
| Git and file I/O, trusted orchestration, and reporting | `tools/check-web-change-budget.mjs` |
| Cross-cutting executable contracts | `tests/web/architecture-contracts.test.mjs` |
| Fixture-heavy ratchet mechanics | `tests/web/architecture-ratchet-fixtures.test.mjs` |
| Human change declaration | `.github/pull_request_template.md` |
| Architecture-exception approval | Structured manual maintainer review |

`tools/check-web-change-budget.mjs` is the sole Web CLI and CI entry point. A
single entry point does not require one monolithic implementation module. The
detector owns executable source evidence; the evaluator owns only pure
mechanics; inert JSON owns intended paths, counts, modes, and exceptions.

Detector code must not contain intended paths, allowed edges, counts,
enforcement modes, baseline eligibility, accepted violations, compatibility
authorization, or privileged permission arrays. The evaluator must not contain
source scanners, filesystem access, Git calls, environment reads, reporting, or
intended authority.

## Trusted-base evaluation

Runtime conformance is evaluated with trusted target-branch artifacts:

```text
base detector implementation
+ base architecture rules
+ base privileged policy
+ proposed head source facts derived by the base detector
```

Candidate head rules are read only as inert JSON for schema and authority-delta
validation. The trusted-base workflow never imports or executes a proposed head
detector. A head detector, rule, policy, workflow, or accepted-violation change
cannot authorize runtime changed by the same pull request.

Trusted evaluation proceeds in this order:

1. Load the base checker, detector catalog, rules, and privileged policy.
2. Derive base and head source facts with the base detector implementation.
3. Evaluate runtime conformance against base authority.
4. Parse candidate head authority as inert data.
5. Classify the authority direction and validate it against source evidence.
6. Derive the decision and report it in stable rule and subject order.

An authority expansion, relaxation, tightening, contraction, or
reinterpretation is reviewed separately from runtime observation.

## Initial rule schema

The schema version 1 registry supports at most four rules and exactly two
discriminated rule kinds:

- `single-semantic-owner`
- `single-canonical-entry-edge`

`MAXIMUM_RULE_COUNT` in `tools/web-architecture-evaluation.mjs` enforces the cap.
PR #449 raised it from three to four; `tests/web/architecture-ratchet-fixtures.test.mjs`
accepts four rules and rejects a fifth, and `tools/web-architecture-rules.json`
uses all four slots.

The cap and kinds belong to schema version 1. Raising the cap or adding a kind
requires an evidence-backed schema plan. The registry is inert JSON. It must not
contain regular expressions, JavaScript, executable expressions, wildcard
paths, detector-narrowing symbols, or a generic catch-all rule kind.

For `single-semantic-owner`, `exactDefinitionCount` is `1`.
`allowedDefinitionPaths` may include an inactive preauthorized destination, but
source must contain exactly one active definition.

For `single-canonical-entry-edge`, `exactActiveEdgeCount` is `1`. Each allowed
edge has a normalized `from` and `to` path. The detector emits the complete set
of observed edges in its versioned rule-specific scope. Conformance is:

```text
observedEdges is a subset of allowedEdges
AND size(observedEdges) = 1
```

Zero observed edges is `ABSENT_REQUIRED`. An unapproved edge is `DIVERGENT`.
Two active edges are `DIVERGENT`, even when both were preauthorized. An allowed
but inactive edge does not fail. This staging supports an authority-only
preauthorization, one atomic runtime switch, and a later removal of the inactive
old edge without permitting parallel canonical paths.

First-party dependency-cycle enforcement is separate and does not consume a
registry slot.

## Enforcement modes and results

Rules use one of three modes:

- `HARD`: a clean invariant; any divergent or absent-required observation
  fails.
- `REPORT_ONLY`: divergent or absent-required observations are reported but do
  not fail by themselves.
- `FROZEN`: exact accepted base violations pass, new violations fail, and fixed
  authority must contract.

For each rule and relevant subject, the checker emits five independent fields:

```text
observation:
  CONFORMING
  DIVERGENT
  ABSENT_REQUIRED

mode:
  HARD
  FROZEN
  REPORT_ONLY

baselineRelation:
  NOT_APPLICABLE
  ACCEPTED
  NEW
  FIXED

authorityResolution:
  NOT_APPLICABLE
  RETAINED
  EXACT_CONTRACTION
  INVALID_CHANGE

decision:
  PASS
  REPORT
  FAIL
```

`decision` is derived by one pure function from the first four fields. It is not
assigned or stored independently.

| Mode and observation | Baseline relation | Authority resolution | Decision |
| --- | --- | --- | --- |
| `HARD` + `CONFORMING` | `NOT_APPLICABLE` | `NOT_APPLICABLE` | `PASS` |
| `HARD` + `DIVERGENT` or `ABSENT_REQUIRED` | `NOT_APPLICABLE` | `NOT_APPLICABLE` | `FAIL` |
| `REPORT_ONLY` + `CONFORMING` | `NOT_APPLICABLE` | `NOT_APPLICABLE` | `PASS` |
| `REPORT_ONLY` + `DIVERGENT` or `ABSENT_REQUIRED` | `NOT_APPLICABLE` | `NOT_APPLICABLE` | `REPORT` |
| `FROZEN` + `CONFORMING`, with no fixed accepted subject | `NOT_APPLICABLE` | `NOT_APPLICABLE` | `PASS` |
| `FROZEN` + `DIVERGENT` or `ABSENT_REQUIRED` | `ACCEPTED` | `RETAINED` | `PASS` |
| `FROZEN` + active accepted violation after its entry was removed | `ACCEPTED` | `INVALID_CHANGE` | `FAIL` |
| `FROZEN` + `DIVERGENT` or `ABSENT_REQUIRED` | `NEW` | `NOT_APPLICABLE` | `FAIL` |
| `FROZEN` + fixed accepted subject | `FIXED` | `RETAINED` | `FAIL` |
| `FROZEN` + fixed accepted subject | `FIXED` | `EXACT_CONTRACTION` | `PASS` |
| `FROZEN` + invalid store expansion, removal, or mismatch | as derived | `INVALID_CHANGE` | `FAIL` |

Any other combination is an internal checker error and fails closed. Hard and
report-only rules never consult accepted violations and always use
`NOT_APPLICABLE` for baseline relation and authority resolution.

The checker reports measurable inventories as:

```text
before
added
removed
after
delta
```

New modules, exports, watchers, reactive declarations, and heuristic names stay
report-only unless a separately registered deterministic rule gives them an
architectural meaning and decision rule.

## Frozen-rule protocol

Frozen mechanics are conditional. Phase 0 must select at least one materially
valuable deterministic rule with exact existing debt. Otherwise frozen
activation fails closed, accepted-store parsing and evaluation remain absent,
and `tools/web-architecture-violations.json` must not exist.

Phase 0 on 2026-08-18 selected no existing-debt rule. The initial rollout
therefore keeps frozen mechanics unavailable and the accepted-violation store
absent. Adding the first later existing-debt rule requires a new evidence-backed
checker plan.

When frozen mechanics are available, for rule \(r\):

- \(V_r(x)\) is the exact set of violations in revision \(x\).
- \(A_r(x)\) is the exact accepted set recorded for revision \(x\).

```text
New violations:
  N_r = V_r(head) \ A_r(base)

Fixed accepted violations:
  F_r = A_r(base) \ V_r(head)

Contracted fixed authority:
  C_r = F_r \ A_r(head)

Retained stale authority:
  R_r = F_r intersection A_r(head)

Invalid removal of a still-active accepted subject:
  U_r = (A_r(base) intersection V_r(head)) \ A_r(head)
```

A normal implementation PR passes a store change only when:

```text
N_r = empty
A_r(head) = A_r(base) \ F_r
C_r = F_r
R_r = empty
U_r = empty
A_r(head) \ A_r(base) = empty
```

CI never creates, expands, updates, or refreezes the store. Each stored entry
must have a registered rule key, a canonical stable subject without a line
number, a rationale, tracking evidence, and a removal condition when known.
Duplicates, wildcards, regular expressions, broad file exceptions, metric
totals, and privileged permissions are invalid. Delete the file when its final
entry contracts. When frozen mechanics are available, absence of the file means
an empty accepted set.

Accepted-set expansion, when supported, is an authority-only recording decision
for exact untouched-base observations from an already merged eligible
report-only rule. A later authority-only change tightens that rule to frozen.

## Detector and rule onboarding

Every new rule follows a detector-first sequence:

1. Add a versioned rule-specific detector in a checker-only PR. Include a fixed
   fixture corpus and untouched-base characterization. Do not change authority.
2. Add the rule to the inert registry in a later authority-only PR.
3. Activate only the mode supported by untouched-base evidence.

For a clean-base rule, activate `hard` and do not create a violation-store
entry.

For an existing-debt rule after frozen mechanics are available:

1. Merge its detector.
2. Add the rule as `report-only`.
3. Record exact untouched-base observations in a separate authority-only PR.
4. Tighten the rule to `frozen` in a later authority-only PR.
5. Remove each accepted entry in the same runtime PR that fixes its subject.

An active detector ID is immutable as an executable evidence contract. To
change its semantics:

1. Add `*.v2` beside `*.v1` in a checker-only PR and characterize both.
2. Migrate inert authority to `*.v2` in a separate authority-only PR after
   untouched-base validation.
3. Remove the now-unreferenced `*.v1` in a later checker-only PR.

Do not modify a shared helper transitively used by active v1 while adding v2.
Use a version-specific helper when needed. If the canonical subject grammar
changes, migrate rule references and affected accepted subjects together with
an exact old-to-new mapping that neither adds nor drops debt.

## Authority directions

| Change | Direction and condition |
| --- | --- |
| Add a rule after its detector exists | expansion or activation |
| Remove a rule | relaxation, not contraction |
| Change a detector ID, rule kind, or subject encoding | reinterpretation through an already merged versioned detector |
| Add an allowed definition path or edge | expansion or preauthorization |
| Change an exact count | unsupported in schema version 1 |
| `hard` to `frozen` or `report-only` | relaxation |
| `frozen` to `report-only` | relaxation |
| `baselineEligible: false` to `true` | relaxation |
| Remove an allowed definition path | contraction only when head source does not require it |
| Remove an allowed edge | contraction only when the edge is inactive in head source |
| `report-only` to `frozen` or `hard` | tightening only when the destination gate passes |
| `frozen` to `hard` | tightening only when no accepted violation remains |
| `baselineEligible: true` to `false` | tightening only when no accepted violation remains |

An implementation PR cannot combine detector mechanics with authority
activation, expansion, relaxation, tightening, or reinterpretation. There is no
bootstrap exception.

## Manual architecture review

Ordinary architecture-bearing changes use the concise evidence and normal PR
review described above. They do not require a separate approval.

For an `ARCHITECTURE_EXCEPTION`, the author or automated agent writes the
exception evidence in the pull request body: the changed-scope rows and totals,
the superseded sets, the best non-exception alternative, the expiry or removal
condition, the completed CI results, and known limitations. The maintainer
reviews it and approves the exception in an ordinary way: a pull request review
approval, or a comment that says the exception is approved. No structured
comment is required. Writing the evidence is not approval, and an automated
agent must not post the approval. If the sole architecture maintainer is also
the author, that maintainer may approve after reviewing the evidence.

An approval stays valid for later commits that leave the declared exception
unchanged: merging or rebasing onto the base branch, resolving conflicts, and
fixing tests, documentation, or review findings without changing the
changed-scope rows, totals, superseded sets, persisted-compatibility exception,
or expiry. A commit that changes any of these updates the evidence in the pull
request body and needs a new approval.

This is an exception review requirement, not an ordinary CI status. Repository
tests may protect template anchors, but do not inspect GitHub comments, reviews,
or their authors. Workflow presence and branch protection do not prove that an
exception approval exists.

## External precedents

These sources explain the adopted terminology and mechanisms. They are neither
repository authorities nor dependencies.

- Thoughtworks' [architectural fitness function](https://www.thoughtworks.com/en-us/radar/techniques/architectural-fitness-function)
  provides the continuous integrity-check concept.
- Murphy, Notkin, and Sullivan's [software reflexion model](https://www.cs.ubc.ca/~murphy/papers/rm/fse95.html)
  provides the intended-model, source-model, and comparison separation.
- ArchUnit's [freezing rules](https://www.archunit.org/userguide/html/000_Index.html#_freezing_arch_rules)
  provide the accepted-existing, new, and fixed violation pattern. gbdraw keeps
  exact identities and forbids CI refreezing.
- SonarQube's [Clean as You Code](https://docs.sonarsource.com/sonarqube-server/2025.2/user-guide/clean-as-you-code/about-new-code/)
  and [NDepend quality gates](https://www.ndepend.com/docs/quality-gates) provide
  the differential new-debt principle. gbdraw does not import their scoring
  models.
- [ArchSteer](https://www.archsteer.com/) provides a product-level analogue for
  declared, distributed, and actual architecture. gbdraw keeps governance
  repository-local.
- [dependency-cruiser](https://github.com/sverweij/dependency-cruiser) and
  [CodeScene change coupling](https://codescene.io/docs/guides/technical/change-coupling.html)
  inform dependency and historical diagnostics. The initial ratchet adds no
  external governance dependency and keeps historical coupling non-blocking.

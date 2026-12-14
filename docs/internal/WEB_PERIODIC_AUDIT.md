# Web periodic audit and promotion checklist

The 2026-09-30 Web GUI audit
([remediation proposal, section 8.3](web-gui-audit-20260930/01_REMEDIATION_PROPOSAL.md#83-ワークフロー);
[W8, section 3](web-gui-audit-20260930/remediation/W8_verification_workflow.md))
decided that periodic audits use no new gate or workflow. Each audit is a
checklist item in the `dev` to `main` promotion pull request. Steps 5 and 6 are
Phase F of the
[Web owner-coupling prevention plan](WEB_OWNER_COUPLING_PREVENTION_IMPLEMENTATION_PLAN_2026-10-05.md#phase-f--continuous-structural-audit)
in this checklist form, which the Owner chose on 2026-10-06 over a scheduled
workflow. Since the 0.14.0 release (Owner, 2026-10-10: the hand audit of
changed areas is automated), the release-tier `Tests` dispatch runs the
recipes, sweeps, user journeys, and random walk as extra jobs; it adds no gate
and no workflow. This page holds the
procedure and the checklist. The admission rules for a `PROMOTION` stay in
[`WEB_CHANGE_POLICY.md`](WEB_CHANGE_POLICY.md); this page does not change them.

## When to audit

- Before each `dev` to `main` promotion.
- Or earlier, when about 30 runtime PRs have merged into `dev` since the last
  audit.

## Input

1. The capabilities changed since the last promotion. Run this from the
   repository root after `git fetch origin main dev`:

   ```bash
   git diff --name-status --no-renames origin/main...origin/dev | node --input-type=module -e "
   import { readFileSync } from 'node:fs';
   import { classifyChanges } from './tools/ci-impact-policy.mjs';
   const changes = readFileSync(0, 'utf8').trim().split('\n').map((line) => {
     const [status, ...paths] = line.split('\t');
     return { status, paths };
   });
   console.log(classifyChanges(changes).capabilities.join('\n'));"
   ```

2. The previous audit folder (`docs/internal/web-gui-audit-<date>/`) and the
   follow-ups it left open.

## Procedure

1. Dispatch `Tests` on `dev` with `tier=release` (the existing release stage;
   see [`SELECTIVE_CI.md`](SELECTIVE_CI.md)):

   ```bash
   gh workflow run test.yml --ref dev -f tier=release
   ```

   Besides the release jobs, including `Vibrio full generation` (otherwise only
   on `main`), the run has promotion audit jobs that carry out steps 2, 3, 4,
   and 6 on GitHub runners: `Promotion audit / recipes`,
   `Promotion audit / sweep-<name>`, `Promotion audit / journeys-<J1..J7>`, and
   `Promotion audit / random-walk`. Each uploads its evidence as an artifact
   named `promotion-audit-<key>`. `Promotion audit / summary` writes a table
   to the run summary (job, result, artifact link, findings count) and the
   capabilities that no user journey covers, and uploads the merged journey
   contact sheet (`promotion-journeys-contact-sheet`). These jobs are outside
   `Release / gate`; their findings go to the audit and this checklist. A
   local run of one recipe, sweep, or journey stays possible while you
   investigate a finding.
2. Recipe checks. `Promotion audit / recipes` runs every CLI and Python recipe
   check, one scenario at a time, including the LOSATP recipes that the
   `recipe` pytest marker skips. The LOSATP recipes need the managed LOSAT
   runtime, which the job installs with `.github/actions/managed-losat`
   (`gbdraw setup-losat`). If the install fails or another runtime is
   selected, the job skips the scenarios with a
   `comparison.losatp-*` capability in `docs/scenarios/manifest.json`, and the
   summary lists them as run locally rather than as findings; run them locally.
   The local commands:

   ```bash
   PYTHONPATH=$PWD python docs/recipes/run_cli_scenarios.py --all --check
   PYTHONPATH=$PWD python docs/recipes/run_python_scenarios.py --all --check
   ```

   A stale artifact is regenerated with the same runner without `--check`. A
   recipe that fails before the comparison step is a product or documentation
   defect: record it as an audit row instead of regenerating.
3. Sweeps. `Promotion audit / sweep-<name>` runs the sweeps in
   [`tools/audit/`](../../tools/audit/README.md) report-only: parity sweep and
   replay, XSS and viewport sweeps, Gallery round trip, and session load
   timing. A sweep finding is an audit row, not a failed job.
4. Run the user-journey suite; audit by hand only the changed capabilities
   that no journey covers. `Promotion audit / journeys-<J>` runs one journey
   of [`user-journey.audit.spec.js`](../../tools/audit/user-journey.audit.spec.js)
   each: J1 input, Generate, and every export; J2 mode switch with per-mode
   settings; J3 Session round trip across versions; J4 Legend editing and
   History; J5 feature editing and Reset Settings; J6 comparisons; J7 phone
   width. After every step a journey checks for page errors, console errors,
   unhandled rejections, and a busy indicator left behind, and records a
   screenshot and the step's duration. A failed journey is a finding (OV-xx).
   The summary lists the capabilities changed since `origin/main` that no
   journey covers; look at each by hand with a fixed time limit, or record an
   Owner waiver. Reproduce each suspected defect on `dev` before you record it.

5. Compare the owner graph of `main` and `dev`. Run from the repository root
   after `git fetch origin main dev`; it prints every frozen metric on both
   sides and exits 1 when one is higher on `dev`:

   ```bash
   D=$(mktemp -d)
   node tools/report-web-owner-graph.mjs --at origin/main --json > "$D/main.json"
   node tools/report-web-owner-graph.mjs --at origin/dev --json > "$D/dev.json"
   node -e "
   const { readFileSync } = require('node:fs');
   const [main, dev] = ['main', 'dev'].map((name) => JSON.parse(readFileSync(process.argv[1] + '/' + name + '.json', 'utf8')).summary);
   const flat = ({ projectionShapes, ...counts }) => ({
     ...counts,
     ...Object.fromEntries(Object.entries(projectionShapes).map(([domain, count]) => ['shapes:' + domain, count]))
   });
   const [before, after] = [flat(main), flat(dev)];
   const rows = Object.keys({ ...before, ...after }).map((metric) => [metric, before[metric] ?? 0, after[metric] ?? 0]);
   for (const [metric, onMain, onDev] of rows) console.log(metric.padEnd(34), String(onMain).padStart(4), String(onDev).padStart(4), onDev > onMain ? 'HIGHER ON DEV' : '');
   process.exitCode = rows.some(([, onMain, onDev]) => onDev > onMain) ? 1 : 0;
   " "$D"
   ```

   A metric that is higher on `dev` blocks the promotion, unless the R13
   baseline (`tests/web/owner-graph-baseline.test.mjs` on `dev`) records the
   higher count and an authority PR admitted it. To find which merge changed a
   metric, list the first-parent merges between the two:

   ```bash
   node tools/report-web-owner-graph.mjs --range origin/main..origin/dev --first-parent
   ```

   A `*` after a count marks a value that differs from the previous row, so
   the first row that carries it names the merge. The per-PR `Gate` and the push CI of `dev` already enforce
   the R13 baseline; this step adds the trend across the merges of one
   promotion.
6. The seeded live-vs-Generate random walk
   ([`live-generate-random-walk.promotion.spec.js`](../../tests/web/live-generate-random-walk.promotion.spec.js),
   run by `tests/web/playwright/promotion.config.js`; PR and push CI do not run it).
   `Promotion audit / random-walk` runs it with the run ID as the seed, which
   its first step prints, so each promotion gets a new seed. The seed fixes a
   covering plan
   ([`live-random-walk-plan.mjs`](../../tests/web/helpers/live-random-walk-plan.mjs),
   promotion level): every ordered pair of edit kinds that one fixture can run
   (a Result switch runs only in the two-Result batch, Reset Settings and a
   drawing switch only outside it) as adjacent steps and
   within one walk, and every fixture (a Circular Result, a Linear Result, a
   two-Result Circular batch) x kind x popup x Auto Reflow, in walks of at most
   `GBDRAW_RANDOM_WALK_STEPS` steps (default 50); about 800 steps in about 17
   walks, one test per walk. A cap too small for the plan to cover every target
   fails the spec's plan test before any walk runs. The step arguments (feature, color, index) are
   drawn from the seed as well. To replay a walk locally, rebuild the browser
   wheel first when Python under `gbdraw/` changed
   (`python tools/prepare_browser_wheel.py`):

   ```bash
   GBDRAW_RANDOM_WALK_SEED=<run ID> npx playwright test --config=tests/web/playwright/promotion.config.js --workers=1 -g "walk <k> of"
   ```

   After each step (feature fill with each scope choice, label text and
   visibility, Feature Visibility and specific color rules, legend rename,
   color, and sort, Undo, Redo, Result switch, Auto Reflow), the walk requires
   the displayed Result to equal the Result Generate draws from the same draft
   (R3, PD-OI-066), minus `tests/web/contracts/live-generate-parity-allowed.json`.
   The log starts with the seed; a failure names the seed, the fixture, the
   walk, the step index, the steps so far, and the differences. It then
   shrinks the first failing step: it replays the recorded steps from a fresh
   fixture (the step alone, then with each earlier step, then ddmin over the
   steps before it; the step alone and the pairs take at most half the
   replays) within `GBDRAW_RANDOM_WALK_SHRINK_REPLAYS` replays
   (default 40, 0 disables), prints the shortest sequence that still fails as
   the minimal reproduction in the job log, and stores it as
   `walk-shrunk.json` (every walk also stores `walk-steps.json`) in the
   `promotion-audit-random-walk` artifact. Only the first
   `GBDRAW_RANDOM_WALK_SHRINK_WALKS` failing walks of a run (default 2) are
   shrunk, so a regression that fails every walk still ends inside the step's
   limit; the others say "not shrunk: run-wide limit 2 reached" and name their
   `walk-steps.json`. Replay either file with
   `GBDRAW_RANDOM_WALK_REPLAY=<file>` and the command above without `-g`.
   Each mismatch is a finding (OV-xx): log it, and either
   fix it or mark the matching case `test.fail` in the
   `tests/web/live-generate-parity*.playwright.spec.js` specs per R3 (naming
   the finding) before the promotion. Record the seed in the promotion pull
   request.
7. Lower the count baselines that are above their counts. A registered count
   baseline passes at or below its entry
   ([Design-rule co-change](WEB_CHANGE_POLICY.md#design-rule-co-change)), so
   an entry can stay higher than the code needs. On `dev`, run the guard tests
   that hold one and collect their `BASELINE may be lowered` lines:

   ```bash
   holders() { node -p "[...new Set(require('./tools/web-design-rule-guards.json').rules.flatMap((rule) => rule.allowlists).filter(({ kind, path }) => kind.includes('count') && path.endsWith('$1')).map(({ path }) => path))].join(' ')"; }
   node --test $(holders .mjs) 2>&1 | grep 'BASELINE may be lowered'
   python -m pytest $(holders .py) -q 2>&1 | grep 'BASELINE may be lowered'
   ```

   Each line names a baseline and its entries above the observed count, with
   the recorded and observed counts (`NATIVE_TABLE_BASELINE` prints the
   observed sizes only). Lower those entries in one pull request before the
   promotion; no line means there is nothing to lower.

## Carrying evidence forward

A light change can move `dev` after promotion evidence was collected on an
earlier commit E. Evidence from E counts for the promotion head H when
`node tools/ci-impact.mjs classify --base <E> --head <H>` reports the matching
verdict true ([`SELECTIVE_CI.md`](SELECTIVE_CI.md#carrying-evidence-to-a-later-commit)).
Every verdict requires E to be an ancestor of H.

| Evidence | Verdict |
| --- | --- |
| `Tests` dispatched on `dev` with `tier=release`, including its promotion audit jobs (steps 2, 3, 4, and 6) | `releaseEvidenceCarries` |
| Gallery refresh, Gallery tutorial media, and docs GUI capture checks, and the Gallery artifact manifest | `generatedArtifactChecksCarry` |
| Local recipe runs (step 2), `TestOutputComparison`, local `tools/audit/` sweeps (step 3), and the `main`-written Session fixture tests | `localTestEvidenceCarries` |

The promotion body names E, links E's evidence, and includes the `classify`
output. Rerun on H the evidence whose verdict is false. The hand look at
uncovered capabilities (step 4) names the `dev` SHA it looked at and needs no
carry rule.

This rule carries checklist evidence only. `Promotion / gate` still requires
exact-SHA `Dev staging / gate` and `Gallery readiness / gate` evidence on H.
Each push to `dev` earns that evidence; after a light move, the runs inherit
their direct parent's evidence and run only the jobs the change needs
([light-change inheritance](SELECTIVE_CI.md#light-change-inheritance)).

## Output

Write `docs/internal/web-gui-audit-<date>/README.md` in the same format as
[the 2026-09-30 audit](web-gui-audit-20260930/README.md): ID, severity (P1, P2,
P3), symptom, and cause, with the commit audited. For every confirmed defect
class, record one of two decisions:

- add a guard (name the test and the PR stage that runs it); or
- add no guard, and say why.

A defect class that reached `main` or the hosted site also gets a record from
[the incident record template](INCIDENT_RECORD_TEMPLATE.md).

The audit is finished when every P1 is fixed, or the Owner has given an
explicit waiver for it.

## Promotion PR checklist

Copy these items into the `PROMOTION` section of the `dev` to `main` pull
request and complete them.

```markdown
- Periodic audit: `docs/internal/web-gui-audit-<date>/` (audited `dev` SHA: <sha>)
  - [ ] Changed capabilities since `main` <sha>: <list>
  - [ ] `Tests` dispatched on `dev` with `tier=release`: <run URL>; its `Promotion audit / summary` table: <copied or linked>
  - [ ] `Promotion audit / recipes` passes, or each failure is an audit row: <rows>
  - [ ] `Promotion audit / sweep-*` findings recorded: <rows or "none">
  - [ ] User-journey suite on H: <run URL>; uncovered capabilities: <rows or none>, each looked at by hand with a time limit or waived by the Owner
  - [ ] Each confirmed defect class has "guard added" (test, PR) or "no guard" (reason)
  - [ ] Every P1 is fixed, or has an Owner waiver: <links>
  - [ ] Owner graph, `origin/main` against `origin/dev` (Procedure step 5): no frozen metric is higher on `dev`, or each one is recorded in the R13 baseline by an authority PR: <PR>
  - [ ] Random walk (Procedure step 6): seed <run ID>, the promotion covering plan (at most 50 steps per walk), no mismatch, or each mismatch is an OV-xx, with the minimal reproduction from `walk-shrunk.json`, that is fixed or marked `test.fail` in the parity spec: <rows>
  - [ ] Count baselines (Procedure step 7): no `BASELINE may be lowered` line on `dev`, or the named entries were lowered: <PR or "none">
  - [ ] Evidence carried from an ancestor: none, or E <sha>, the `classify --base <E> --head <H>` output, and the verdicts used
  - [ ] Release records for <version>: each `## Unreleased:` heading in `docs/internal/SESSION_FORMAT_HISTORY.md` whose entry this promotion ships starts with `<version>:` instead, and the Supported versions table of `SECURITY.md` lists the <version> line (any other change to that table is the Owner's)
  - [ ] Changelog for <version>: the release pull request into `dev` ran `python tools/changelog.py fold`, so `CHANGELOG.md` lists every entry and `changelog.d/` holds only `README.md` on the promotion head
  - [ ] Release date for <version>: the `CHANGELOG.md` heading of <version> and `date-released` in `CITATION.cff` carry the day the Owner plans to publish the release; if the tag is published on another day, a pull request into `dev` corrects both lines to the tag's date
  - [ ] Release evidence for the tag: the release-tier run above is on H or on an ancestor whose evidence carries to H, its `Release / gate` passed, no newer release-tier run on such a commit failed it, and the promotion merge adds nothing to `main` beyond H, so the release workflow's `Release-tier evidence carries to the tag` job can pass on the tagged commit ([Release evidence check](#release-evidence-check))
```

### First promotion after the 2026-09-30 audit

That promotion carries user-visible changes that the release notes must state.
Check each one on the promotion head, or on an ancestor under
[Carrying evidence forward](#carrying-evidence-forward), and link the evidence:

- [ ] PV-08 and N-01 (D-24): Web-default Circular output changes. Long species
  lines wrap at word boundaries, and the wrap width uses an approximate glyph
  size. `definition_font_size` 18 is the default, so 18 counts as not explicit
  and may wrap; any other value is explicit and never wraps. Check the Gallery
  and the tutorial images.
- [ ] CO-05 (D-23): outfmt 6 tables with more than 12 columns (for example
  `-outfmt "6 std qlen slen"`) are read by their first 12 columns, which must
  have the right types. Columns 13 and later are dropped with an INFO log;
  `main` misread these tables silently. A CLI run given a missing or unreadable
  comparison file now fails instead of skipping it.
- [ ] Q-FRAME (D-18): comparison tables and CLI `-b` are read in the search
  frame (after record selection and crop, original strand). CLI users who
  combined reverse complement with `-b` see their coordinates mean something
  different. Main-saved Sessions are converted once on load.
- [ ] D-17: a Web PDF is 75% of its former physical size (CSS px converted to
  pt), which now matches CLI PDF and the PNG DPI.

## Release evidence check

When the Owner publishes a GitHub Release, `.github/workflows/release.yml`
builds the distributions and, in parallel, runs the job
`Release-tier evidence carries to the tag` (`tools/check-release-evidence.mjs`).
`pypi-publish` needs both jobs, so nothing reaches PyPI when the check fails.
The GitHub Release itself stays published.

The check passes when one `Tests` run carries its release-tier evidence to the
tagged commit T. It reads the newest 100 completed `workflow_dispatch` runs of
`Tests` on `dev`, newest first, and keeps those whose commit carries to T:
`node tools/ci-impact.mjs classify --base <its commit> --head <T>` reports
`releaseEvidenceCarries` true, the same rule as
[Carrying evidence forward](#carrying-evidence-forward), so the commit is an
ancestor of T. Among them, the newest run whose `Release / gate` job has a
result decides:

- `Release / gate` succeeded: the check passes. The run's own result does not
  count, because the report-only `Promotion audit / ...` jobs can fail it.
- `Release / gate` failed, timed out, or failed to start: the check fails,
  even when an older run passed.
- A dev-tier dispatch skips `Release / gate`, and a cancelled gate has no
  result; such runs are passed over.

The job summary names the run it used, or lists why each run does not count,
the promotion's `dev` commit H (the second parent of T), and whether `dev`
still points at H.

When the check fails:

1. If the newest release-tier run on a carrying commit failed its
   `Release / gate`, fix the cause or re-run that run's failed jobs
   (`gh run rerun <Tests run ID> --failed`); a re-run keeps its commit, so this
   works after `dev` has moved too. Then re-run the release workflow's failed
   jobs as in step 2.
2. If `dev` still points at H, dispatch the release tier
   (`gh workflow run test.yml --ref dev -f tier=release`). When its
   `Release / gate` passes, re-run the release workflow's failed jobs
   (`gh run rerun <release run ID> --failed`). The re-run uses the
   distributions already built and waits for the `pypi` environment's approval
   as before.
3. If `dev` has moved past H, a dispatch tests a later commit, which is not
   an ancestor of T, so no new run can carry evidence to T. Tell the Owner;
   the Owner decides how to continue, for example with a new patch release
   from a promotion that has release-tier evidence.

## Hosted site check and rollback

After each push to `main`, and once a day at 21:17 UTC against `main`'s head,
the job `Hosted site serves this main commit` in
`.github/workflows/deploy_web.yml` runs `tools/check-hosted-site.mjs`. It waits
for the `Workers Builds: gbdraw` check run on the commit, then for the
production Worker to serve that commit's build stamp (the `title="Commit …"`
of the version label), and then loads the app once in Chromium. Its job
summary names the commit, the Cloudflare Version ID, and the startup time. A
later `main` commit already on the site counts as "superseded", not as a
failure. The job reports only; it gates nothing.

A failed run is the alert: GitHub sends its failed-workflow notification to
the account that started a push run (the one that merged the promotion) and,
for the daily run, to the account that last changed its `cron` line on `main`.
The account's notification settings for Actions decide whether it comes by
email, on GitHub, or both. GitHub turns a schedule off after 60 days without
activity in the repository; Actions, `Verify hosted Web app`, "Enable
workflow" turns it back on.

Cloudflare challenges GitHub runners on https://gbdraw.app/ (HTTP 403,
`cf-mitigated: challenge`), so the job reads the same Worker at
https://gbdraw.genome-kawato.workers.dev/. It does not check the custom
domain's routing; a local run without `--url` checks https://gbdraw.app/.

When the site is broken after a deploy:

1. Find the last good Version ID: the `Version ID:` line of the
   `Workers Builds: gbdraw` check run on the last good `main` commit
   (`gh api repos/satoshikawato/gbdraw/commits/<sha>/check-runs`), or the
   Cloudflare dashboard's Deployments list.
2. The Owner rolls back; only the Owner has Cloudflare access. In the
   dashboard: Workers & Pages → gbdraw → Deployments, the three-dot menu of
   that version → Rollback. Or run
   `npx wrangler rollback <version-id> --message "<reason>"`. Cloudflare keeps
   the 100 most recent versions for rollback.
3. The Gallery outputs of the restored version (its Sessions, figures and
   media) come from the `gallery-assets` Release, as that version's relay map
   (`gallery/remote-assets.json`) names them. The Release keeps the files that
   a branch head, a tag, or a `main` commit of the last 60 days names
   (`python tools/test_data.py prune`), so such a version keeps working. An
   older untagged `main` version answers 404 for its Gallery outputs: roll
   back to a tagged version or to a `main` version of the last 60 days
   instead.
4. Confirm: dispatch `Verify hosted Web app` with `site_sha` set to the
   restored version's commit
   (`gh workflow run deploy_web.yml -f site_sha=<sha>`).
5. Fix forward. `main` still holds the bad commit, and the next push to
   `main` deploys again, so the fix goes through `dev` and a promotion.
6. Write an incident record from
   [the incident record template](INCIDENT_RECORD_TEMPLATE.md): what users
   saw and for how long, the cause, the recovery with its run links, and the
   guard that would have stopped it, or why there is none.

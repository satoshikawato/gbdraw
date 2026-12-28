import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import test from 'node:test';
import { fileURLToPath } from 'node:url';
import { PromotionReadinessError, readRunAttemptJobs } from '../../tools/check-promotion-readiness.mjs';
import { WARNING_SHARE, formatJobTimeReport, jobTimes, workflowJobLimits } from '../../tools/ci-impact-job-times.mjs';
import { createImpactPlan, knownJobsFor } from '../../tools/ci-impact-policy.mjs';
import { runCiImpactCli } from '../../tools/ci-impact.mjs';

const REPOSITORY_ROOT = resolve(dirname(fileURLToPath(import.meta.url)), '../..');
const WORKFLOW_FILE = '.github/workflows/test.yml';
const REPOSITORY = 'satoshikawato/gbdraw';
const RUN_ID = 4242;
const limitsOfTests = () => workflowJobLimits(readFileSync(resolve(REPOSITORY_ROOT, WORKFLOW_FILE), 'utf8'));
const limitOf = (limits, name) => limits.filter(({ pattern }) => pattern.test(name))
  .sort((left, right) => right.literalLength - left.literalLength)[0];
let nextJobId = 1;
const at = (minutes) => new Date(Date.parse('2026-11-06T01:00:00Z') + minutes * 60000).toISOString().replace('.000', '');
// steps: [name, minutes, conclusion?], one after another from the job's start.
const job = (name, minutes, { status = 'completed', conclusion = 'success', steps = [] } = {}) => {
  const id = nextJobId++;
  let start = 0;
  return {
    id,
    run_id: RUN_ID,
    name,
    status,
    conclusion,
    started_at: '2026-11-06T01:00:00Z',
    completed_at: at(minutes),
    html_url: `https://github.com/${REPOSITORY}/actions/runs/${RUN_ID}/job/${id}`,
    steps: steps.map(([stepName, stepMinutes, stepConclusion = 'success'], index) => {
      const step = {
        name: stepName,
        status: 'completed',
        conclusion: stepConclusion,
        number: index + 1,
        started_at: at(start),
        completed_at: at(start + stepMinutes)
      };
      start += stepMinutes;
      return step;
    })
  };
};

test('every job of the Tests workflow has its limit, and each run name finds its job', () => {
  const limits = limitsOfTests();
  const workflow = readFileSync(resolve(REPOSITORY_ROOT, WORKFLOW_FILE), 'utf8');
  const ids = [...workflow.split('\njobs:\n')[1].matchAll(/^ {2}([a-z0-9-]+):\n/gm)].map(([, id]) => id);
  assert.deepEqual(limits.map(({ id }) => id), ids);
  for (const [name, id, minutes] of [
    ['Core PR (Python 3.10, part 2/4)', 'core-pr', 20],
    ['Core (Python 3.12)', 'core', 55],
    ['Playwright functional (shard 2/18)', 'playwright-functional', 45],
    ['recipe acceptance (Python 3.10)', 'acceptance-supported-main', 20],
    ['Promotion audit / sweep-labels', 'promotion-audit-sweeps', 120],
    ['Promotion audit / summary', 'promotion-audit-summary', 10],
    ['Web change budget', 'web-change-budget', 15],
    ['Fail fast (Core PR)', 'fail-fast-core-pr', 2],
    ['PR / gate', 'pr-gate', 10],
    // A job without timeout-minutes has GitHub's 360-minute limit.
    ['Lint', 'lint', 360]
  ]) {
    assert.equal(limitOf(limits, name)?.id, id, name);
    assert.equal(limitOf(limits, name).limitMinutes, minutes, name);
  }
  // Each step-level timeout-minutes belongs to one named step of its job.
  assert.equal(limits.flatMap(({ steps }) => steps).length, workflow.match(/^ {8}timeout-minutes:/gm).length);
  const browserSteps = limitOf(limits, 'Browser (Python 3.11)').steps;
  assert.deepEqual(browserSteps.map(({ name, limitMinutes }) => [name, limitMinutes]), [
    ['Install Playwright Chromium and system packages', 13],
    ['Run Web JavaScript tests', 15],
    ['Run Python browser tests', 10],
    ['Run package build integration', 5],
    ['Run offline GUI browser contracts', 5]
  ]);
});

test('a job without a name matches its ID and its matrix values; a step limit is its step\'s', () => {
  const limits = workflowJobLimits([
    'name: Example', 'on: push', 'jobs:',
    '  build:', '    runs-on: ubuntu-latest', '    timeout-minutes: 12',
    '    strategy:', '      matrix:', '        python: ["3.10"]',
    '    needs:', '      - setup',
    '    steps:', '      - name: Step', '        timeout-minutes: 3', '        run: true',
    '      - uses: actions/setup-node@v4', '        name: "Node ${{ matrix.python }}"', '        timeout-minutes: 2',
    '      - name: Unlimited', '        run: true',
    '      - name: Commented   # a YAML comment, not part of the name', '        timeout-minutes: 4', '        run: true',
    "      - name: 'It''s quoted' # and commented", '        timeout-minutes: 1', '        run: true',
    '  "quoted":', '  report:', '    name: "Report ${{ matrix.part }} done" # comment', '    steps:', '      - run: true', ''
  ].join('\n'));
  assert.deepEqual(limits.map(({ id, limitMinutes }) => [id, limitMinutes]), [['build', 12], ['report', 360]]);
  assert.deepEqual(limits[0].steps.map(({ name, limitMinutes }) => [name, limitMinutes]),
    [['Step', 3], ['Node ${{ matrix.python }}', 2], ['Commented', 4], ["It's quoted", 1]]);
  assert.ok(limits[0].steps[2].pattern.test('Commented'));
  assert.ok(limits[0].steps[1].pattern.test('Node 3.10'));
  assert.deepEqual(limits[1].steps, []);
  assert.equal(limitOf(limits, 'build (3.10)').id, 'build');
  assert.equal(limitOf(limits, 'build').id, 'build');
  assert.equal(limitOf(limits, 'Report 2 done').id, 'report');
  assert.equal(limitOf(limits, 'Report done'), undefined);
  assert.throws(() => workflowJobLimits('name: none\n'), /no jobs section/);
});

test('the report lists finished jobs at or over the share of their limit', () => {
  const limits = limitsOfTests();
  const times = jobTimes({
    limits,
    jobs: [
      job('Core (Python 3.12)', 46.2),
      // A step with its own limit counts against it; steps without one, and skipped steps, do not.
      job('Browser (Python 3.11)', 16, { steps: [
        ['Set up job', 0.5], ['Run Web JavaScript tests', 12.3], ['Run Python browser tests', 3],
        ['Run package build integration', 0, 'skipped'], ['Post Run Web JavaScript tests', 0.2]
      ] }),
      job('Web contracts (Python 3.11, part 1/2)', 28, { steps: [['Set up job', 0.5], ['Run fast Web JavaScript contracts', 14.5]] }),
      job('Core (Python 3.10)', 55 * WARNING_SHARE),
      job('Core (Python 3.11)', 43.9),
      job('Playwright functional (shard 1/18)', 45, { conclusion: 'cancelled' }),
      job('Core PR (Python 3.10, part 2/4)', 0, { conclusion: 'skipped' }),
      job('PR / gate', 0, { status: 'in_progress', conclusion: null }),
      job('Renamed job', 3)
    ]
  });
  assert.deepEqual(times.map(({ name }) => name), [
    'Core (Python 3.12)', 'Browser (Python 3.11)', 'Browser (Python 3.11) / Run Web JavaScript tests',
    'Browser (Python 3.11) / Run Python browser tests', 'Web contracts (Python 3.11, part 1/2)',
    'Web contracts (Python 3.11, part 1/2) / Run fast Web JavaScript contracts', 'Core (Python 3.10)', 'Core (Python 3.11)', 'Playwright functional (shard 1/18)', 'Renamed job'
  ]);
  const stepTime = times.find(({ name }) => name.endsWith('/ Run Web JavaScript tests'));
  assert.match(stepTime.url, /\/job\/\d+#step:2:1$/);
  const { summary, annotations } = formatJobTimeReport({ times });
  assert.deepEqual(annotations, [
    '::warning title=Job near its time limit::Playwright functional (shard 1/18) took 45.0 of its 45 minutes (100%25).',
    '::warning title=Step near its time limit::Web contracts (Python 3.11, part 1/2) / Run fast Web JavaScript contracts took 14.5 of its 15 minutes (96%25).',
    '::warning title=Job near its time limit::Web contracts (Python 3.11, part 1/2) took 28.0 of its 30 minutes (93%25).',
    '::warning title=Job near its time limit::Core (Python 3.12) took 46.2 of its 55 minutes (84%25).',
    '::warning title=Step near its time limit::Browser (Python 3.11) / Run Web JavaScript tests took 12.3 of its 15 minutes (82%25).',
    '::warning title=Job near its time limit::Core (Python 3.10) took 44.0 of its 55 minutes (80%25).'
  ]);
  assert.match(summary, /^## Job times against their limits\n\nJobs and steps that used 80% or more of their `timeout-minutes`:\n\n- \[Playwright functional \(shard 1\/18\)\]\(https:[^)]+\): 45\.0 of 45 min \(100%\)\n/);
  assert.match(summary, /\n- \[Browser \(Python 3\.11\) \/ Run Web JavaScript tests\]\([^)]+#step:2:1\): 12\.3 of 15 min \(82%\)\n/);
  assert.doesNotMatch(summary, /Run Python browser tests/);
  assert.match(summary, /\n- \[Core \(Python 3\.10\)\]\([^)]+\): 44\.0 of 55 min \(80%\)\n/);
  assert.doesNotMatch(summary, /Core \(Python 3\.11\)/);
  assert.match(summary, /\n- No workflow job matches: Renamed job\n/);

  const quiet = formatJobTimeReport({ times: jobTimes({ limits, jobs: [job('Core (Python 3.11)', 43.9), job('Lint', 1)] }) });
  assert.deepEqual(quiet.annotations, []);
  assert.match(quiet.summary, /- No job or step used 80% or more of its `timeout-minutes`; the highest share: Core \(Python 3\.11\) took 43\.9 of its 55 minutes \(79%\)\./);
});

const gatePlan = (profile) => createImpactPlan({
  profile,
  impact: 'full',
  decision: 'full',
  basis: profile === 'pr' ? 'FULL_CHANGE' : 'MANUAL_FULL_RUN',
  changeBaseSha: 'a'.repeat(40),
  changeHeadSha: 'b'.repeat(40),
  workflowSha: 'c'.repeat(40),
  changedPathCount: 1,
  inheritedEvidence: null
});
const runGate = async ({ jobs = [], status = 200, needsResult = 'success' } = {}) => {
  const plan = gatePlan('dev');
  const calls = [];
  let stdout = '';
  let stderr = '';
  let summary = '';
  const exitCode = await runCiImpactCli({
    argv: ['gate'],
    cwd: REPOSITORY_ROOT,
    env: {
      CI_IMPACT_PLAN_JSON: JSON.stringify(plan),
      CI_IMPACT_NEEDS_JSON: JSON.stringify(Object.fromEntries([['ci-impact', { result: 'success' }],
        ...knownJobsFor('dev').map((id) => [id, { result: needsResult }])])),
      CI_IMPACT_EXPECTED_PROFILE: 'dev',
      CI_IMPACT_EXPECTED_WORKFLOW_SHA: 'c'.repeat(40),
      CI_IMPACT_REPOSITORY: REPOSITORY,
      CI_IMPACT_WORKFLOW_FILE: WORKFLOW_FILE,
      GITHUB_RUN_ID: String(RUN_ID),
      GITHUB_RUN_ATTEMPT: '2',
      GITHUB_TOKEN: 'gate-token',
      GITHUB_STEP_SUMMARY: '/tmp/ci-impact-gate-summary'
    },
    stdout: { write: (text) => { stdout += text; } },
    stderr: { write: (text) => { stderr += text; } },
    appendFileImpl: (_path, content) => { summary += content; },
    fetchImpl: async (source, options) => {
      calls.push(source);
      assert.equal(options.headers.Authorization, 'Bearer gate-token');
      assert.equal(new URL(source).pathname, `/repos/${REPOSITORY}/actions/runs/${RUN_ID}/attempts/2/jobs`);
      return {
        ok: status === 200,
        status,
        headers: { get: () => null },
        json: async () => (status === 200 ? { total_count: jobs.length, jobs } : { message: 'Server Error gate-token' })
      };
    }
  });
  return { exitCode, stdout, stderr, summary, calls };
};

test('the dev gate reports its run attempt\'s jobs near their limits before it validates them', async () => {
  const passed = await runGate({ jobs: [job('Core (Python 3.12)', 48.4), job('Lint', 1)] });
  assert.equal(passed.exitCode, 0, passed.stderr);
  assert.equal(passed.calls.length, 1);
  assert.match(passed.stdout, /^::warning title=Job near its time limit::Core \(Python 3\.12\) took 48\.4 of its 55 minutes \(88%25\)\.\n\{/);
  assert.ok(passed.summary.indexOf('## Job times against their limits') < passed.summary.indexOf('## CI impact aggregate validation'));
  // A gate that fails still reports the job that ran out of time.
  const failed = await runGate({ jobs: [job('Core (Python 3.12)', 55, { conclusion: 'cancelled' })], needsResult: 'cancelled' });
  assert.equal(failed.exitCode, 1);
  assert.match(failed.stderr, /REQUIRED_JOB_NOT_SUCCESSFUL/);
  assert.match(failed.summary, /Core \(Python 3\.12\)\]\([^)]+\): 55\.0 of 55 min \(100%\)/);
});

test('a job-time read failure is a warning, not a gate failure, and redacts the token', async () => {
  const result = await runGate({ status: 500 });
  assert.equal(result.exitCode, 0, result.stderr);
  assert.match(result.stdout, /^::warning title=Job times not read::Job times were not read: \[API_REQUEST_FAILED\] /);
  assert.match(result.summary, /- Job times were not read: \\\[API\\_REQUEST\\_FAILED\\\] /);
  assert.doesNotMatch(`${result.stdout}${result.summary}`, /gate-token/);
});

test('the job reader reads one run attempt and refuses another run\'s jobs', async () => {
  const reply = (body) => ({ ok: true, status: 200, headers: { get: () => null }, json: async () => body });
  const read = (jobs) => readRunAttemptJobs({
    repository: REPOSITORY,
    runId: RUN_ID,
    runAttempt: 1,
    token: 'gate-token',
    fetchImpl: async (source) => {
      const url = new URL(source);
      assert.equal(url.pathname, `/repos/${REPOSITORY}/actions/runs/${RUN_ID}/attempts/1/jobs`);
      assert.equal(url.searchParams.get('per_page'), '100');
      return reply({ total_count: jobs.length, jobs });
    }
  });
  assert.deepEqual((await read([job('Lint', 1)])).map(({ name }) => name), ['Lint']);
  await assert.rejects(read([{ ...job('Lint', 1), run_id: RUN_ID + 1 }]),
    (error) => error instanceof PromotionReadinessError && error.code === 'MALFORMED_JOB');
  await assert.rejects(readRunAttemptJobs({ repository: REPOSITORY, runId: Number.NaN, runAttempt: 1, token: 't' }),
    (error) => error.code === 'INVALID_RUN_IDENTITY');
  await assert.rejects(readRunAttemptJobs({ repository: REPOSITORY, runId: RUN_ID, runAttempt: 1, token: '' }),
    (error) => error.code === 'MISSING_TOKEN');
});

test('a gate without a workflow file makes no job-time request', async () => {
  let calls = 0;
  const exitCode = await runCiImpactCli({
    argv: ['gate'],
    cwd: REPOSITORY_ROOT,
    env: {
      CI_IMPACT_PLAN_JSON: JSON.stringify(gatePlan('dev')),
      CI_IMPACT_NEEDS_JSON: JSON.stringify(Object.fromEntries([['ci-impact', { result: 'success' }],
        ...knownJobsFor('dev').map((id) => [id, { result: 'success' }])])),
      CI_IMPACT_EXPECTED_PROFILE: 'dev',
      CI_IMPACT_EXPECTED_WORKFLOW_SHA: 'c'.repeat(40)
    },
    stdout: { write: () => {} },
    stderr: { write: () => {} },
    fetchImpl: async () => { calls += 1; }
  });
  assert.equal(exitCode, 0);
  assert.equal(calls, 0);
});

test('both Tests gates read the job times of their run from the run\'s own workflow file', () => {
  const workflow = readFileSync(resolve(REPOSITORY_ROOT, WORKFLOW_FILE), 'utf8');
  const jobOf = (id) => workflow.match(new RegExp(`\\n  ${id}:\\n[\\s\\S]*?(?=\\n  [a-z0-9-]+:\\n|$)`))[0];
  const pr = jobOf('pr-gate');
  assert.match(pr, /- name: Checkout this run's workflow file\n {8}uses: actions\/checkout@[0-9a-f]{40} # v\d+\.\d+\.\d+\n {8}with:\n {10}ref: \$\{\{ github\.sha \}\}\n {10}path: \.ci-run-workflow\n {10}sparse-checkout: \.github\/workflows\/test\.yml\n {10}sparse-checkout-cone-mode: false\n {10}persist-credentials: false\n/);
  assert.match(pr, /CI_IMPACT_WORKFLOW_FILE: \.ci-run-workflow\/\.github\/workflows\/test\.yml\n/);
  const dev = jobOf('dev-staging-gate');
  assert.match(dev, /CI_IMPACT_REPOSITORY: \$\{\{ github\.repository \}\}\n {10}CI_IMPACT_WORKFLOW_FILE: \.github\/workflows\/test\.yml\n {10}GITHUB_TOKEN: \$\{\{ github\.token \}\}\n/);
  // PR / gate also merges the pull request into the current dev and runs the fresh guards.
  assert.match(pr, /\n    timeout-minutes: 10\n/);
  assert.match(dev, /\n    timeout-minutes: 5\n/);
});

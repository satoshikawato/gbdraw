import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import test from 'node:test';
import { fileURLToPath } from 'node:url';
import {
  GALLERY_PARITY_SPEC,
  IMPACT_PLAN_SCHEMA_VERSION,
  VIBRIO_FULL_GENERATION_SPEC,
  classifyPath,
  createImpactPlan,
  knownJobsFor
} from '../../tools/ci-impact-policy.mjs';
import { PromotionReadinessError } from '../../tools/check-promotion-readiness.mjs';
import {
  PR_PLAN_RECORD_PREFIX,
  buildImpactPlan,
  formatPlanSummary,
  functionalShardFiles,
  parseNameStatusZ,
  readPlanConfiguration,
  runCiImpactCli
} from '../../tools/ci-impact.mjs';

const REPOSITORY_ROOT = resolve(dirname(fileURLToPath(import.meta.url)), '../..');
const SHA = Object.freeze({
  base: 'a'.repeat(40),
  head: 'b'.repeat(40),
  workflow: 'c'.repeat(40)
});

const environment = (overrides = {}) => ({
  CI_IMPACT_PROFILE: 'pr',
  CI_IMPACT_EVENT_NAME: 'pull_request',
  CI_IMPACT_REPOSITORY: 'satoshikawato/gbdraw',
  CI_IMPACT_REPOSITORY_ROOT: REPOSITORY_ROOT,
  CI_IMPACT_CHANGE_BASE_SHA: SHA.base,
  CI_IMPACT_CHANGE_HEAD_SHA: SHA.head,
  CI_IMPACT_WORKFLOW_SHA: SHA.workflow,
  CI_IMPACT_ARCHITECTURE_CHANGE: 'false',
  CI_IMPACT_ALL_PYTHON_VERSIONS: 'false',
  GITHUB_TOKEN: 'test-token',
  ...overrides
});

const configuration = (overrides = {}) => readPlanConfiguration(
  environment(overrides),
  REPOSITORY_ROOT
);

const gitResult = (...tokens) => ({
  status: 0,
  stdout: Buffer.from(`${tokens.join('\0')}\0`),
  stderr: Buffer.alloc(0)
});

const successfulEvidence = ({
  workflowPath = '.github/workflows/test.yml',
  aggregateName = 'Dev staging / gate'
} = {}) => ({
  workflow: { path: workflowPath },
  run: {
    id: 101,
    headSha: SHA.base,
    url: 'https://github.com/satoshikawato/gbdraw/actions/runs/101'
  },
  aggregateJob: {
    id: 202,
    name: aggregateName,
    url: 'https://github.com/satoshikawato/gbdraw/actions/runs/101/job/202'
  }
});

const textWriter = () => {
  let value = '';
  return {
    stream: { write: (chunk) => { value += chunk; } },
    value: () => value
  };
};

test('NUL name-status parsing preserves newlines and rename endpoints', () => {
  const changes = parseNameStatusZ(Buffer.from(
    'M\0docs/line\nbreak.md\0R100\0docs/old.md\0gbdraw/new.md\0'
  ));
  assert.deepEqual(changes, [
    { status: 'M', paths: ['docs/line\nbreak.md'] },
    { status: 'R100', paths: ['docs/old.md', 'gbdraw/new.md'] }
  ]);
  assert.throws(() => parseNameStatusZ(Buffer.from('M\0docs/no-terminator.md')), /NUL-terminated/);
});

test('PR planning uses a three-dot diff and direct base evidence', async () => {
  let gitArgs;
  let evidenceArguments;
  const outcome = await buildImpactPlan({
    configuration: configuration(),
    token: 'test-token',
    runGitImpl: (_root, args) => {
      gitArgs = args;
      return gitResult('M', '.gitignore');
    },
    verifyWorkflowEvidenceImpl: async (args) => {
      evidenceArguments = args;
      return successfulEvidence();
    }
  });
  assert.deepEqual(gitArgs, [
    'diff',
    '--name-status',
    '-z',
    '--find-renames',
    `${SHA.base}...${SHA.head}`,
    '--'
  ]);
  assert.equal(evidenceArguments.expectedHeadSha, SHA.base);
  assert.equal(evidenceArguments.workflowPath, '.github/workflows/test.yml');
  assert.equal(outcome.plan.impact, 'metadata');
  assert.equal(outcome.plan.decision, 'selective');
  assert.equal(outcome.plan.basis, 'LIGHT_CHANGE_WITH_DIRECT_BASE_EVIDENCE');
  assert.deepEqual(outcome.plan.requiredJobs, []);
});

test('Product Contract documentation PR selects only Web policy validation', async () => {
  const outcome = await buildImpactPlan({
    configuration: configuration(),
    token: 'test-token',
    runGitImpl: () => gitResult('M', 'docs/internal/OPTION_INTEGRITY_PRODUCT_CONTRACT.md'),
    verifyWorkflowEvidenceImpl: async () => assert.fail('Documentation PR must not query staging')
  });
  assert.equal(outcome.plan.impact, 'policy-documentation');
  assert.equal(outcome.plan.decision, 'selective');
  assert.equal(outcome.plan.basis, 'DOCUMENTATION_ONLY_PR');
  assert.equal(outcome.plan.inheritedEvidence, null);
  assert.deepEqual(outcome.plan.requiredJobs, ['web-change-budget']);
});

test('dev and Gallery planning use a two-commit diff and direct parent evidence', async () => {
  for (const [profile, workflowPath, aggregateName] of [
    ['dev', '.github/workflows/test.yml', 'Dev staging / gate'],
    ['gallery', '.github/workflows/gallery-publication.yml', 'Gallery readiness / gate']
  ]) {
    let gitArgs;
    const outcome = await buildImpactPlan({
      configuration: configuration({
        CI_IMPACT_PROFILE: profile,
        CI_IMPACT_EVENT_NAME: 'push'
      }),
      token: 'test-token',
      runGitImpl: (_root, args) => {
        gitArgs = args;
        return gitResult('M', '.gitignore');
      },
      verifyWorkflowEvidenceImpl: async (args) => {
        assert.equal(args.workflowPath, workflowPath);
        assert.equal(args.expectedAggregateName, aggregateName);
        return successfulEvidence({ workflowPath, aggregateName });
      }
    });
    assert.deepEqual(gitArgs.slice(-3), [SHA.base, SHA.head, '--']);
    assert.equal(outcome.plan.basis, 'LIGHT_CHANGE_WITH_DIRECT_PARENT_EVIDENCE');
    assert.deepEqual(outcome.plan.requiredJobs, []);
  }
});

test('dev metadata and documentation changes select only changed surfaces', async () => {
  for (const [path, impact, requiredJobs] of [
    ['.agents/skills/example/SKILL.md', 'metadata', []],
    ['docs/FAQ.md', 'documentation', ['recipes-standard']],
    ['docs/internal/OPTION_INTEGRITY_PRODUCT_CONTRACT.md', 'policy-documentation', ['web-change-budget']]
  ]) {
    let evidenceArguments;
    const outcome = await buildImpactPlan({
      configuration: configuration({
        CI_IMPACT_PROFILE: 'dev',
        CI_IMPACT_EVENT_NAME: 'push'
      }),
      token: 'test-token',
      runGitImpl: () => gitResult('M', path),
      verifyWorkflowEvidenceImpl: async (args) => {
        evidenceArguments = args;
        return successfulEvidence();
      }
    });
    assert.equal(evidenceArguments.expectedHeadSha, SHA.base);
    assert.equal(evidenceArguments.workflowPath, '.github/workflows/test.yml');
    assert.equal(evidenceArguments.expectedAggregateName, 'Dev staging / gate');
    assert.equal(outcome.plan.impact, impact);
    assert.equal(outcome.plan.decision, 'selective');
    assert.equal(outcome.plan.basis, 'LIGHT_CHANGE_WITH_DIRECT_PARENT_EVIDENCE');
    assert.deepEqual(outcome.plan.requiredJobs, requiredJobs);
  }
});

test('Gallery metadata and documentation changes skip browser and performance', async () => {
  for (const [path, impact] of [
    ['.agents/skills/example/SKILL.md', 'metadata'],
    ['docs/FAQ.md', 'documentation'],
    ['docs/internal/OPTION_INTEGRITY_PRODUCT_CONTRACT.md', 'policy-documentation']
  ]) {
    let evidenceArguments;
    const outcome = await buildImpactPlan({
      configuration: configuration({
        CI_IMPACT_PROFILE: 'gallery',
        CI_IMPACT_EVENT_NAME: 'push'
      }),
      token: 'test-token',
      runGitImpl: () => gitResult('M', path),
      verifyWorkflowEvidenceImpl: async (args) => {
        evidenceArguments = args;
        return successfulEvidence({
          workflowPath: '.github/workflows/gallery-publication.yml',
          aggregateName: 'Gallery readiness / gate'
        });
      }
    });
    assert.equal(evidenceArguments.expectedHeadSha, SHA.base);
    assert.equal(evidenceArguments.workflowPath, '.github/workflows/gallery-publication.yml');
    assert.equal(evidenceArguments.expectedAggregateName, 'Gallery readiness / gate');
    assert.equal(outcome.plan.impact, impact);
    assert.equal(outcome.plan.decision, 'selective');
    assert.equal(outcome.plan.basis, 'LIGHT_CHANGE_WITH_DIRECT_PARENT_EVIDENCE');
    assert.deepEqual(outcome.plan.requiredJobs, []);
  }
});

test('Gallery-impacting surfaces select the full Gallery profile without evidence lookup', async () => {
  for (const path of [
    '.github/workflows/gallery-publication.yml',
    'gbdraw/web/gallery/sessions/example.gbdraw-session.json',
    'gbdraw/web/js/app.js',
    'pyproject.toml',
    'tools/ci-impact.mjs',
    'tests/ci/ci-impact-cli.test.mjs'
  ]) {
    let evidenceCalls = 0;
    const outcome = await buildImpactPlan({
      configuration: configuration({
        CI_IMPACT_PROFILE: 'gallery',
        CI_IMPACT_EVENT_NAME: 'push'
      }),
      token: 'test-token',
      runGitImpl: () => gitResult('M', path),
      verifyWorkflowEvidenceImpl: async () => { evidenceCalls += 1; }
    });
    assert.equal(evidenceCalls, 0, path);
    assert.equal(outcome.plan.impact, classifyPath(path).impact, path);
    assert.equal(outcome.plan.decision, 'full', path);
    assert.equal(outcome.plan.basis, 'FULL_CHANGE', path);
    assert.deepEqual(outcome.plan.requiredJobs, ['browser', 'performance'], path);
  }
});

test('dev control-plane changes run the full profile without inherited evidence', async () => {
  for (const path of ['tools/ci-impact.mjs', '.github/workflows/test.yml']) {
    let evidenceCalls = 0;
    const outcome = await buildImpactPlan({
      configuration: configuration({
        CI_IMPACT_PROFILE: 'dev',
        CI_IMPACT_EVENT_NAME: 'push'
      }),
      token: 'test-token',
      runGitImpl: () => gitResult('M', path),
      verifyWorkflowEvidenceImpl: async () => { evidenceCalls += 1; }
    });
    assert.equal(evidenceCalls, 0, path);
    assert.equal(outcome.plan.impact, classifyPath(path).impact, path);
    assert.equal(outcome.plan.decision, 'full', path);
    assert.equal(outcome.plan.basis, 'FULL_CHANGE', path);
  }
});

test('documentation-only PRs stay selective without querying any base staging state', async () => {
  for (const code of [
    'NO_MATCHING_RUN', 'RUN_NOT_SUCCESSFUL', 'AGGREGATE_JOB_NOT_SUCCESSFUL', 'API_REQUEST_FAILED'
  ]) {
    for (const [tokens, jobs] of [
      [['M', 'docs/TUTORIALS/1_Intro.md'], ['recipes-standard']],
      [['M', 'docs/internal/OPTION_INTEGRITY_PRODUCT_CONTRACT.md'], ['web-change-budget']],
      [['M', '.gitignore', 'M', 'docs/FAQ.md', 'M', 'docs/internal/SELECTIVE_CI.md'],
        ['web-change-budget', 'recipes-standard']],
      [['R100', 'docs/old.md', 'docs/new.md'], ['recipes-standard']],
      [['D', 'docs/FAQ.md'], ['recipes-standard']]
    ]) {
      let calls = 0;
      const outcome = await buildImpactPlan({
        configuration: configuration(),
        token: '',
        runGitImpl: () => gitResult(...tokens),
        verifyWorkflowEvidenceImpl: async () => {
          calls += 1;
          throw new PromotionReadinessError(code, `Base staging unavailable: ${code}`);
        }
      });
      assert.equal(calls, 0);
      assert.equal(outcome.plan.decision, 'selective');
      assert.equal(outcome.plan.basis, 'DOCUMENTATION_ONLY_PR');
      assert.equal(outcome.plan.inheritedEvidence, null);
      assert.equal(outcome.evidenceFailure, undefined);
      assert.deepEqual(outcome.plan.requiredJobs, jobs);
    }
  }
});

// Dev and Gallery take one rule: a light push whose direct parent has no successful run of
// the same workflow runs that workflow's complete profile and leaves exact-SHA evidence.
test('light dev and Gallery pushes without a successful direct parent run the complete profile', async () => {
  for (const profile of ['dev', 'gallery']) {
    for (const code of [
      'NO_MATCHING_RUN', 'RUN_NOT_SUCCESSFUL', 'AGGREGATE_JOB_NOT_SUCCESSFUL', 'API_REQUEST_FAILED'
    ]) {
      for (const [path, impact] of [
        ['.gitignore', 'metadata'],
        ['docs/FAQ.md', 'documentation'],
        ['docs/internal/SELECTIVE_CI.md', 'policy-documentation'],
        ['docs/internal/OPTION_INTEGRITY_PRODUCT_CONTRACT.md', 'policy-documentation']
      ]) {
        const label = `${profile} ${code} ${path}`;
        const outcome = await buildImpactPlan({
          configuration: configuration({
            CI_IMPACT_PROFILE: profile,
            CI_IMPACT_EVENT_NAME: 'push'
          }),
          token: 'test-token',
          runGitImpl: () => gitResult('M', path),
          verifyWorkflowEvidenceImpl: async () => {
            throw new PromotionReadinessError(code, `Direct parent evidence unavailable: ${code}`);
          }
        });
        assert.equal(outcome.plan.impact, impact, label);
        assert.equal(outcome.plan.decision, 'full', label);
        assert.equal(outcome.plan.basis, 'INHERITED_EVIDENCE_UNAVAILABLE', label);
        assert.equal(outcome.plan.inheritedEvidence, null, label);
        assert.deepEqual(outcome.plan.requiredJobs, knownJobsFor(profile), label);
        assert.equal(outcome.evidenceFailure.code, code, label);
      }
    }
  }
});

test('a successful exact parent aggregate can extend a selective Gallery evidence chain', async () => {
  const outcome = await buildImpactPlan({
    configuration: configuration({
      CI_IMPACT_PROFILE: 'gallery',
      CI_IMPACT_EVENT_NAME: 'push'
    }),
    token: 'test-token',
    runGitImpl: () => gitResult('M', '.gitignore'),
    verifyWorkflowEvidenceImpl: async ({ expectedHeadSha }) => ({
      ...successfulEvidence({
        workflowPath: '.github/workflows/gallery-publication.yml',
        aggregateName: 'Gallery readiness / gate'
      }),
      run: {
        ...successfulEvidence().run,
        headSha: expectedHeadSha,
        composedFromSelectiveEvidence: true
      }
    })
  });
  assert.equal(outcome.plan.decision, 'selective');
  assert.equal(outcome.plan.inheritedEvidence.headSha, SHA.base);
  assert.deepEqual(outcome.plan.requiredJobs, []);
});

test('a zero push before SHA fails closed without querying inherited evidence', async () => {
  for (const profile of ['dev', 'gallery']) {
    let evidenceCalls = 0;
    const outcome = await buildImpactPlan({
      configuration: configuration({
        CI_IMPACT_PROFILE: profile,
        CI_IMPACT_EVENT_NAME: 'push',
        CI_IMPACT_CHANGE_BASE_SHA: '0'.repeat(40)
      }),
      token: 'test-token',
      runGitImpl: () => ({
        status: 128,
        stdout: Buffer.alloc(0),
        stderr: Buffer.from('bad object 0000000000000000000000000000000000000000')
      }),
      verifyWorkflowEvidenceImpl: async () => { evidenceCalls += 1; }
    });
    assert.equal(evidenceCalls, 0, profile);
    assert.equal(outcome.plan.impact, 'full', profile);
    assert.equal(outcome.plan.decision, 'full', profile);
    assert.equal(outcome.plan.basis, 'UNKNOWN_OR_INVALID_CHANGE', profile);
  }
});

test('evidence verifier failures fall back to the full profile', async () => {
  const unavailableToken = 'unavailable-token';
  const outcome = await buildImpactPlan({
    configuration: configuration(),
    token: unavailableToken,
    runGitImpl: () => gitResult('M', '.gitignore'),
    verifyWorkflowEvidenceImpl: async () => {
      throw new PromotionReadinessError(
        'API_REQUEST_FAILED',
        `GitHub Actions API request failed for ${unavailableToken}.`
      );
    }
  });
  assert.equal(outcome.plan.impact, 'metadata');
  assert.equal(outcome.plan.decision, 'full');
  assert.equal(outcome.plan.basis, 'INHERITED_EVIDENCE_UNAVAILABLE');
  assert.deepEqual(outcome.plan.requiredJobs, [
    'web-change-budget',
    'core-pr',
    'recipes-standard',
    'gallery',
    'examples',
    'lint',
    'web-contracts-pr',
    'web-pr-smoke'
  ]);
  assert.deepEqual(outcome.evidenceFailure, {
    code: 'API_REQUEST_FAILED',
    reason: 'GitHub Actions API request failed for [REDACTED].'
  });
});

test('full changes never query inherited evidence', async () => {
  let evidenceCalls = 0;
  const outcome = await buildImpactPlan({
    configuration: configuration(),
    token: 'test-token',
    runGitImpl: () => gitResult('M', 'tools/ci-impact.mjs'),
    verifyWorkflowEvidenceImpl: async () => {
      evidenceCalls += 1;
      return successfulEvidence();
    }
  });
  assert.equal(evidenceCalls, 0);
  assert.equal(outcome.plan.impact, 'ci-only');
  assert.equal(outcome.plan.basis, 'FULL_CHANGE');
});

test('invalid and empty diffs fail closed without querying evidence', async () => {
  for (const result of [
    { status: 128, stdout: Buffer.alloc(0), stderr: Buffer.from('missing object') },
    { status: 0, stdout: Buffer.alloc(0), stderr: Buffer.alloc(0) }
  ]) {
    let evidenceCalls = 0;
    const outcome = await buildImpactPlan({
      configuration: configuration(),
      token: 'test-token',
      runGitImpl: () => result,
      verifyWorkflowEvidenceImpl: async () => { evidenceCalls += 1; }
    });
    assert.equal(evidenceCalls, 0);
    assert.equal(outcome.plan.impact, 'full');
    assert.equal(outcome.plan.basis, 'UNKNOWN_OR_INVALID_CHANGE');
  }
});

test('manual runs and architecture-change labels force full execution', async () => {
  let calls = 0;
  for (const [profile, requiredJobs] of [
    ['dev', [
      'web-change-budget',
      'core',
      'recipes-standard',
      'gallery',
      'browser',
      'playwright-functional',
      'playwright-performance',
      'lint',
      'losat-cache-browser-acceptance'
    ]],
    ['gallery', ['browser', 'performance']]
  ]) {
    const manual = await buildImpactPlan({
      configuration: configuration({
        CI_IMPACT_PROFILE: profile,
        CI_IMPACT_EVENT_NAME: 'workflow_dispatch'
      }),
      token: 'test-token',
      runGitImpl: () => { calls += 1; },
      verifyWorkflowEvidenceImpl: async () => { calls += 1; }
    });
    assert.equal(manual.plan.basis, 'MANUAL_FULL_RUN', profile);
    assert.deepEqual(manual.plan.requiredJobs, requiredJobs, profile);
  }
  assert.equal(calls, 0);

  const architecture = await buildImpactPlan({
    configuration: configuration({ CI_IMPACT_ARCHITECTURE_CHANGE: 'true' }),
    token: 'test-token',
    runGitImpl: () => gitResult('M', 'docs/FAQ.md'),
    verifyWorkflowEvidenceImpl: async () => { calls += 1; }
  });
  assert.equal(calls, 0);
  assert.equal(architecture.plan.impact, 'documentation');
  assert.equal(architecture.plan.decision, 'full');
  assert.equal(architecture.plan.basis, 'ARCHITECTURE_CHANGE');
});

test('the all-python-versions label adds the dev-tier Core matrix to a pull request plan only', async () => {
  const plan = async (overrides) => (await buildImpactPlan({
    configuration: configuration(overrides),
    token: 'test-token',
    runGitImpl: () => gitResult('M', 'docs/FAQ.md'),
    verifyWorkflowEvidenceImpl: async () => successfulEvidence()
  })).plan;
  const labelled = await plan({ CI_IMPACT_ALL_PYTHON_VERSIONS: 'true' });
  assert.deepEqual(labelled.capabilities, ['documentation', 'python-versions']);
  assert.equal(labelled.basis, 'LIGHT_CHANGE_WITH_DIRECT_BASE_EVIDENCE');
  assert.deepEqual(labelled.requiredJobs, ['core', 'recipes-standard']);
  assert.deepEqual((await plan({ CI_IMPACT_ALL_PYTHON_VERSIONS: 'false' })).requiredJobs, ['recipes-standard']);
  const labelledArchitecture = await plan({ CI_IMPACT_ALL_PYTHON_VERSIONS: 'true', CI_IMPACT_ARCHITECTURE_CHANGE: 'true' });
  assert.ok(labelledArchitecture.requiredJobs.includes('core'));
  assert.ok(labelledArchitecture.requiredJobs.includes('core-pr'));
  // A pull request plan needs the input; dev and Gallery plans neither read nor need it.
  assert.throws(() => configuration({ CI_IMPACT_ALL_PYTHON_VERSIONS: undefined }), /CI_IMPACT_ALL_PYTHON_VERSIONS/);
  const dev = configuration({ CI_IMPACT_PROFILE: 'dev', CI_IMPACT_EVENT_NAME: 'push', CI_IMPACT_ALL_PYTHON_VERSIONS: 'true' });
  assert.equal(dev.allPythonVersions, false);
  assert.match(workflowJobOf(readTestsWorkflow(), 'ci-impact'),
    /CI_IMPACT_ALL_PYTHON_VERSIONS: \$\{\{ contains\(github\.event\.pull_request\.labels\.\*\.name, 'all-python-versions'\) && 'true' \|\| 'false' \}\}\n {10}GITHUB_TOKEN: \$\{\{ github\.token \}\}\n {8}run: node \.ci-trusted-base\/tools\/ci-impact\.mjs plan/);
});

test('plan command writes one compact output line and escapes summary paths', async () => {
  const stdout = textWriter();
  const stderr = textWriter();
  const writes = new Map();
  const status = await runCiImpactCli({
    argv: ['plan'],
    env: environment({
      GITHUB_OUTPUT: '/tmp/ci-impact-output',
      GITHUB_STEP_SUMMARY: '/tmp/ci-impact-summary'
    }),
    stdout: stdout.stream,
    stderr: stderr.stream,
    appendFileImpl: (path, content) => writes.set(path, (writes.get(path) || '') + content),
    runGitImpl: () => gitResult('M', 'docs/<unsafe>\nname.md'),
    verifyWorkflowEvidenceImpl: async () => successfulEvidence()
  });
  assert.equal(status, 0, stderr.value());
  const output = writes.get('/tmp/ci-impact-output');
  assert.equal(output.split('\n').filter(Boolean).length, 1);
  assert.match(output, new RegExp(`^plan=\\{"schemaVersion":${IMPACT_PLAN_SCHEMA_VERSION},`));
  const summary = writes.get('/tmp/ci-impact-summary');
  assert.match(summary, /docs\/&lt;unsafe&gt;\\nname\.md/);
  assert.doesNotMatch(summary, /docs\/<unsafe>/);
  assert.match(summary, /Routing: active; pull-request jobs use the trusted-base plan/);
  assert.doesNotMatch(summary, /shadow mode/);
  assert.doesNotMatch(stdout.value(), /test-token/);
});

test('dev plan summary reports active protected-branch routing', async () => {
  const writes = new Map();
  const status = await runCiImpactCli({
    argv: ['plan'],
    env: environment({
      CI_IMPACT_PROFILE: 'dev',
      CI_IMPACT_EVENT_NAME: 'push',
      GITHUB_STEP_SUMMARY: '/tmp/ci-impact-dev-summary'
    }),
    stdout: textWriter().stream,
    stderr: textWriter().stream,
    appendFileImpl: (path, content) => writes.set(path, (writes.get(path) || '') + content),
    runGitImpl: () => gitResult('M', '.gitignore'),
    verifyWorkflowEvidenceImpl: async () => successfulEvidence()
  });
  assert.equal(status, 0);
  const summary = writes.get('/tmp/ci-impact-dev-summary');
  assert.match(summary, /Routing: active; dev staging jobs use the protected-branch plan/);
  assert.doesNotMatch(summary, /shadow mode/);
});

test('Gallery plan summary reports active protected-branch routing', async () => {
  const writes = new Map();
  const status = await runCiImpactCli({
    argv: ['plan'],
    env: environment({
      CI_IMPACT_PROFILE: 'gallery',
      CI_IMPACT_EVENT_NAME: 'push',
      GITHUB_STEP_SUMMARY: '/tmp/ci-impact-gallery-summary'
    }),
    stdout: textWriter().stream,
    stderr: textWriter().stream,
    appendFileImpl: (path, content) => writes.set(path, (writes.get(path) || '') + content),
    runGitImpl: () => gitResult('M', '.gitignore'),
    verifyWorkflowEvidenceImpl: async () => successfulEvidence({
      workflowPath: '.github/workflows/gallery-publication.yml',
      aggregateName: 'Gallery readiness / gate'
    })
  });
  assert.equal(status, 0);
  const summary = writes.get('/tmp/ci-impact-gallery-summary');
  assert.match(
    summary,
    /Routing: active; Gallery readiness jobs use the protected-branch plan/
  );
  assert.doesNotMatch(summary, /shadow mode|observation only/);
});

test('unexpected failures are not converted to full plans and redact tokens', async () => {
  const secret = 'token-with-secret-value';
  const stdout = textWriter();
  const stderr = textWriter();
  const status = await runCiImpactCli({
    argv: ['plan'],
    env: environment({ GITHUB_TOKEN: secret }),
    stdout: stdout.stream,
    stderr: stderr.stream,
    runGitImpl: () => gitResult('M', '.gitignore'),
    verifyWorkflowEvidenceImpl: async () => {
      throw Object.assign(new Error('programming error'), {
        code: 'INJECTED_ERROR',
        details: { diagnostic: secret }
      });
    }
  });
  assert.equal(status, 1);
  assert.equal(stdout.value(), '');
  assert.match(stderr.value(), /INJECTED_ERROR/);
  assert.match(stderr.value(), /\[REDACTED\]/);
  assert.doesNotMatch(stderr.value(), new RegExp(secret));
});

test('CLI rejects unknown arguments and invalid profile/event contracts', async () => {
  const stderr = textWriter();
  const status = await runCiImpactCli({
    argv: ['plan', '--unknown'],
    env: environment(),
    stdout: textWriter().stream,
    stderr: stderr.stream
  });
  assert.equal(status, 1);
  assert.match(stderr.value(), /INVALID_ARGUMENTS/);
  assert.throws(
    () => readPlanConfiguration(environment({ CI_IMPACT_PROFILE: 'gallery' })),
    /PR profile must match/
  );
});

const readTestsWorkflow = () => readFileSync(
  resolve(REPOSITORY_ROOT, '.github/workflows/test.yml'), 'utf8'
);
// One job of a workflow's text, from its `  <id>:` line to the next job; '' when absent.
const workflowJobOf = (workflow, jobId) => workflow.match(
  new RegExp(`\\n  ${jobId}:\\n[\\s\\S]*?(?=\\n  [a-z0-9-]+:\\n|$)`)
)?.[0] || '';

test('workflow keeps trusted PR routing and activates protected dev routing', () => {
  const workflow = readTestsWorkflow();
  const workflowJob = (jobId) => workflowJobOf(workflow, jobId);

  assert.match(workflow, /actions: read/);
  assert.doesNotMatch(workflow, /\n    paths(?:-ignore)?:/);

  const planner = workflowJob('ci-impact');
  assert.ok(planner);
  assert.match(planner, /name: CI impact plan/);
  assert.match(planner, /Checkout complete history[\s\S]*fetch-depth: 0/);
  assert.match(planner, /node --test tests\/ci\/\*\.test\.mjs/);
  assert.match(
    planner,
    /ref: \$\{\{ github\.event\.pull_request\.base\.sha \}\}[\s\S]*path: \.ci-trusted-base[\s\S]*persist-credentials: false/
  );
  assert.match(planner, /CI_IMPACT_REPOSITORY_ROOT: \$\{\{ github\.workspace \}\}/);
  assert.match(planner, /run: node \.ci-trusted-base\/tools\/ci-impact\.mjs plan/);
  assert.match(planner, /Build dev CI impact plan[\s\S]*run: node tools\/ci-impact\.mjs plan/);

  for (const jobId of [
    'web-change-budget',
    'core-pr',
    'recipes-standard',
    'gallery',
    'lint',
    'web-contracts-pr',
    'web-pr-smoke'
  ]) {
    const job = workflowJob(jobId);
    assert.ok(job, jobId);
    assert.match(job, /needs: ci-impact/);
    assert.match(job, /needs\.ci-impact\.result == 'success'/);
    assert.match(
      job,
      new RegExp(`contains\\(fromJSON\\(needs\\.ci-impact\\.outputs\\.plan\\)\\.requiredJobs, '${jobId}'\\)`)
    );
    if (['web-change-budget', 'recipes-standard', 'gallery', 'lint'].includes(jobId)) {
      assert.match(job, /!cancelled\(\)/);
      assert.match(job, /github\.event_name == 'push' && github\.ref == 'refs\/heads\/dev'/);
      assert.match(
        job,
        /github\.event_name == 'workflow_dispatch' && github\.ref == 'refs\/heads\/dev'/
      );
    }
  }

  const devJobs = [
    'web-change-budget',
    'core',
    'recipes-standard',
    'gallery',
    'browser',
    'playwright-functional',
    'playwright-performance',
    'lint',
    'losat-cache-browser-acceptance'
  ];
  for (const jobId of devJobs) {
    const job = workflowJob(jobId);
    assert.match(job, /needs: ci-impact/, jobId);
    assert.match(job, /needs\.ci-impact\.result == 'success'/, jobId);
    assert.match(
      job,
      new RegExp(`contains\\(fromJSON\\(needs\\.ci-impact\\.outputs\\.plan\\)\\.requiredJobs, '${jobId}'\\)`),
      jobId
    );
    assert.match(job, /github\.event_name == 'push' && github\.ref == 'refs\/heads\/dev'/, jobId);
    assert.match(
      job,
      /github\.event_name == 'workflow_dispatch' && github\.ref == 'refs\/heads\/dev'/,
      jobId
    );
  }

  const gate = workflowJob('pr-gate');
  assert.match(gate, /name: PR \/ gate/);
  assert.match(gate, /path: \.ci-trusted-base/);
  assert.match(gate, /CI_IMPACT_PLAN_JSON: \$\{\{ needs\.ci-impact\.outputs\.plan \}\}/);
  assert.match(gate, /CI_IMPACT_NEEDS_JSON: \$\{\{ toJSON\(needs\) \}\}/);
  assert.match(gate, /run: node \.ci-trusted-base\/tools\/ci-impact\.mjs gate/);
  assert.doesNotMatch(gate, /test "\$\{\{ needs\./);

  const devGate = workflowJob('dev-staging-gate');
  assert.match(devGate, /name: Dev staging \/ gate/);
  assert.match(devGate, /ref: \$\{\{ github\.sha \}\}/);
  assert.match(devGate, /CI_IMPACT_PLAN_JSON: \$\{\{ needs\.ci-impact\.outputs\.plan \}\}/);
  assert.match(devGate, /CI_IMPACT_NEEDS_JSON: \$\{\{ toJSON\(needs\) \}\}/);
  assert.match(devGate, /CI_IMPACT_EXPECTED_PROFILE: dev/);
  assert.match(devGate, /CI_IMPACT_EXPECTED_WORKFLOW_SHA: \$\{\{ github\.sha \}\}/);
  assert.match(devGate, /run: node tools\/ci-impact\.mjs gate/);
  assert.doesNotMatch(devGate, /test "\$\{\{ needs\./);
});

test('a failed fast job cancels the rest of its pull request run, never a dev run', () => {
  const workflow = readTestsWorkflow();
  const jobIds = [...workflow.split('\njobs:\n')[1].matchAll(/^  ([a-z0-9-]+):\n/gm)]
    .map((match) => match[1]);
  const gateNeeds = () => workflowJobOf(workflow, 'pr-gate')
    .match(/\n    needs:\n((?:      - [a-z0-9-]+\n)+)/)[1].match(/(?<=- )[a-z0-9-]+/g);
  const failFastFor = ['core-pr', 'web-contracts-pr', 'recipes-standard'];
  for (const watched of failFastFor) {
    const job = workflowJobOf(workflow, `fail-fast-${watched}`);
    assert.ok(job, `fail-fast-${watched}`);
    assert.match(job, new RegExp(`\\n    needs: ${watched}\\n`));
    assert.match(job, /\n    if: failure\(\) && github\.event_name == 'pull_request'\n/);
    assert.match(job, /\n    permissions:\n      contents: read\n      actions: write\n/);
    assert.match(job, /\n {8}run: gh run cancel "\$GITHUB_RUN_ID"\n/);
    // A cancel job is not gate evidence: the gate fails on the failed job it watches.
    assert.ok(!gateNeeds().includes(`fail-fast-${watched}`));
  }
  // The test jobs, which run third-party packages, keep the read-only workflow token.
  const writers = jobIds.filter((id) => /actions: write/.test(workflowJobOf(workflow, id)));
  assert.deepEqual(writers, jobIds.filter((id) => id.startsWith('fail-fast-')));
  assert.deepEqual(writers.sort(), failFastFor.map((id) => `fail-fast-${id}`).sort());
  assert.equal(workflow.match(/actions: write/g).length, failFastFor.length);
  assert.equal(workflow.match(/gh run cancel/g).length, failFastFor.length);
  assert.match(workflow.split('\njobs:\n')[0], /\npermissions:\n  contents: read\n  actions: read\n/);
  assert.deepEqual(gateNeeds(), [
    'ci-impact', 'web-change-budget', 'core-pr', 'core', 'recipes-standard', 'gallery', 'examples',
    'lint', 'web-contracts-pr', 'web-pr-smoke', 'playwright-functional', 'playwright-performance'
  ]);
});

test('every planned job is a gate dependency that can run for its profile', () => {
  const workflow = readTestsWorkflow();
  const job = (id) => workflowJobOf(workflow, id);
  const needs = (id) => job(id).match(/\n    needs:\n((?:      - [a-z0-9-]+\n)+)/)?.[1]
    .trim().split('\n').map((line) => line.replace('- ', '').trim()) || [];
  for (const [profile, gate, event] of [
    ['pr', 'pr-gate', /github\.event_name == 'pull_request' && github\.base_ref == 'dev'/],
    ['dev', 'dev-staging-gate', /github\.event_name == 'push' && github\.ref == 'refs\/heads\/dev'/]
  ]) {
    for (const jobId of knownJobsFor(profile)) {
      assert.ok(needs(gate).includes(jobId), `${gate} must need ${jobId}`);
      assert.match(job(jobId), new RegExp(`requiredJobs, '${jobId}'`), jobId);
      assert.match(job(jobId), event, `${jobId} must run for the ${profile} profile`);
    }
  }
});

test('web PR route inherits only exact base evidence and falls back to full on API failure', async () => {
  for (const available of [true, false]) {
    const outcome = await buildImpactPlan({
      configuration: configuration(), token: 'test-token',
      runGitImpl: () => gitResult('M', 'gbdraw/web/js/app/label-editor.js'),
      verifyWorkflowEvidenceImpl: async ({ expectedHeadSha }) => {
        assert.equal(expectedHeadSha, SHA.base);
        if (!available) throw new PromotionReadinessError('API_REQUEST_FAILED', 'unavailable');
        return successfulEvidence();
      }
    });
    assert.equal(outcome.plan.decision, available ? 'selective' : 'full');
    assert.equal(outcome.plan.requiredJobs.includes('core-pr'), !available);
    assert.ok(outcome.plan.requiredJobs.includes('web-contracts-pr'));
    assert.ok(outcome.plan.requiredJobs.includes('web-pr-smoke'));
    assert.ok(outcome.plan.requiredJobs.includes('gallery'));
    assert.ok(outcome.plan.requiredJobs.includes('playwright-functional'));
  }
});

test('release dispatch is exhaustive and cannot be inferred from a routine push', async () => {
  const outcome = await buildImpactPlan({
    configuration: configuration({ CI_IMPACT_PROFILE: 'release', CI_IMPACT_EVENT_NAME: 'workflow_dispatch' }),
    runGitImpl: () => { throw new Error('manual release must not classify a diff'); },
    verifyWorkflowEvidenceImpl: () => { throw new Error('manual release cannot inherit evidence'); }
  });
  assert.equal(outcome.plan.profile, 'release');
  assert.equal(outcome.plan.basis, 'MANUAL_FULL_RUN');
  assert.ok(outcome.plan.requiredJobs.includes('acceptance-supported-main'));
  assert.ok(outcome.plan.requiredJobs.includes('slow-main'));
  assert.ok(outcome.plan.requiredJobs.includes('vibrio-generate-release'));
  assert.ok(outcome.plan.requiredJobs.includes('render-stage-universe-release'));
  assert.throws(() => configuration({ CI_IMPACT_PROFILE: 'release', CI_IMPACT_EVENT_NAME: 'push' }), /explicit dispatch/);
});

test('release workflow binds exhaustive matrices and package/browser contracts to its gate', () => {
  const workflow = readTestsWorkflow();
  const job = (id) => workflowJobOf(workflow, id);
  const release = job('release-gate');
  assert.match(release, /CI_IMPACT_EXPECTED_PROFILE: release/);
  assert.match(release, /inputs\.tier == 'release'/);
  // Missing or stale Web UI translations fail only the release tier.
  assert.match(release, /run: node tools\/i18n\/sync\.mjs status --require-complete\n/);
  assert.equal((workflow.match(/sync\.mjs status --require-complete/g) || []).length, 1);
  for (const id of ['core', 'recipes-standard', 'gallery', 'browser', 'playwright-functional', 'playwright-performance', 'losat-cache-browser-acceptance', 'acceptance-supported-main', 'slow-main', 'vibrio-generate-release', 'render-stage-universe-release']) {
    assert.ok(release.includes(`      - ${id}\n`), `release gate missing ${id}`);
  }
  assert.match(job('core'), /python-version: \["3.10", "3.11", "3.12", "3.13", "3.14"\]/);
  assert.match(job('acceptance-supported-main'), /python-version: \["3.10", "3.12"\]/);
  assert.match(job('acceptance-supported-main'), /surface: \["recipe", "gallery", "browser"\]/);
  assert.match(job('slow-main'), /python-version: \["3.10", "3.11", "3.12"\]/);
  assert.match(job('slow-main'), /-m "slow and not browser"/);
  assert.match(job('vibrio-generate-release'), /run: npm run test:web:vibrio-generate\n/);
  assert.match(job('vibrio-generate-release'), /requiredJobs, 'vibrio-generate-release'/);
  assert.match(job('render-stage-universe-release'), /requiredJobs, 'render-stage-universe-release'/);
  assert.match(
    job('render-stage-universe-release'),
    /--render-stage-universe\n {10}-m render_stage_universe\n {10}-n 3 --dist loadscope\n/
  );
  assert.match(job('render-stage-universe-release'), /python-version: "3\.11"/);
  assert.match(job('browser'), /Run package build integration[\s\S]*-m "slow and not browser"/);
  assert.match(job('browser'), /Run offline GUI browser contracts[\s\S]*-m "slow and browser"/);
  assert.match(job('pr-gate'), /sparse-checkout: tools[\s\S]*node \.ci-trusted-base\/tools\/ci-impact.mjs gate/);
});

test('Gallery alone owns PR parity without expanding dev or release execution', () => {
  const workflow = readTestsWorkflow();
  const job = (id) => workflowJobOf(workflow, id);
  const gallery = job('gallery');
  const smoke = job('web-pr-smoke');
  assert.equal((workflow.match(/run: npm run test:web:gallery-publication/g) || []).length, 1);
  assert.match(gallery, /\n    timeout-minutes: 25\n/);
  assert.match(gallery, /GBDRAW_GALLERY_PR_PARITY: \$\{\{ github\.event_name == 'pull_request' && github\.base_ref == 'dev' && contains\(fromJSON\(needs\.ci-impact\.outputs\.plan\)\.requiredJobs, 'web-pr-smoke'\) \}\}/);
  assert.match(gallery, /python -m pytest tests\/[\s\S]*-m "gallery and not slow"/);
  for (const name of ['Install Gallery parity dependencies', 'Prepare Gallery browser wheel', 'Verify Gallery first-Generate parity']) {
    assert.match(gallery, new RegExp(`name: ${name}\\n        if: env\\.GBDRAW_GALLERY_PR_PARITY == 'true'`));
  }
  assert.match(gallery, /node-version-file: \.node-version/);
  assert.match(gallery, /npm ci/);
  assert.match(gallery, /uses: \.\/\.github\/actions\/playwright-install\n {8}with:\n {10}runner: npx\n/);
  assert.equal((gallery.match(/run: python tools\/prepare_browser_wheel\.py/g) || []).length, 1);
  assert.match(gallery, /if: failure\(\) && env\.GBDRAW_GALLERY_PR_PARITY == 'true'/);
  assert.match(gallery, /path: test-results\//);
  assert.match(smoke, /\n    timeout-minutes: 20\n/);
  assert.match(smoke, /run: npm run test:web:pr-smoke/);
  assert.doesNotMatch(smoke, /test:web:gallery-publication/);
  assert.equal((smoke.match(/run: python tools\/prepare_browser_wheel\.py/g) || []).length, 1);
  assert.match(smoke, /Upload Playwright PR smoke traces/);
});

test('every job that installs gbdraw from the checkout fetches the files kept in Releases through one action', () => {
  // tests/test_data.json and the Gallery manifest keep large test inputs and Gallery outputs in
  // GitHub Releases. Any step after the gbdraw install may read them (pytest, node tests,
  // Playwright, the Gallery tools), so the action restores both caches and places every file
  // right after the managed LOSAT runtime, under the same condition. Only a push to dev or main
  // saves a Gallery cache it missed, so PR runs do not fill the cache quota with one entry each;
  // main is the default branch, whose caches every branch can restore. Right before that save,
  // under the same condition, it deletes the entries the manifest does not name: a restored entry
  // looks freshly used, so fetch's 14-day rule never deletes one in CI and each key would carry
  // every older output.
  const action = readFileSync(resolve(REPOSITORY_ROOT, '.github/actions/test-data-cache/action.yml'), 'utf8');
  const testData = action.search(/uses: actions\/cache@[0-9a-f]{40} # v\d+\.\d+\.\d+\n {6}with:\n {8}path: ~\/\.cache\/gbdraw\/test-data\n {8}key: test-data-v1-\$\{\{ hashFiles\('tests\/test_data\.json'\) \}\}\n/);
  const gallery = action.match(/\n {6}id: ([a-z-]+)\n {6}uses: actions\/cache\/restore@[0-9a-f]{40} # v\d+\.\d+\.\d+\n {6}with:\n {8}path: ~\/\.cache\/gbdraw\/gallery\n {8}key: gallery-v1-\$\{\{ hashFiles\('gbdraw\/web\/gallery\/artifact-manifest\.json'\) \}\}\n {8}restore-keys: gallery-v1-\n/);
  assert.ok(testData > 0, 'the action restores and saves the test inputs keyed by their manifest');
  assert.ok(gallery, 'the action restores the Gallery cache keyed by the Gallery manifest, with a prefix fallback');
  const id = gallery[1];
  const fetch = action.search(/\n {6}shell: bash\n {6}env:\n {8}GITHUB_TOKEN: \$\{\{ github\.token \}\}\n {6}run: python tools\/test_data\.py fetch --require\n/);
  const saveCondition = `\n      if: github.event_name == 'push' && (github.ref == 'refs/heads/dev' || github.ref == 'refs/heads/main') && steps.${id}.outputs.cache-hit != 'true'\n`;
  const save = action.indexOf(`${saveCondition}      uses: actions/cache/save@`);
  const trim = action.indexOf(`${saveCondition}      shell: bash\n      run: python tools/test_data.py trim-gallery-cache\n`);
  assert.ok(fetch > 0, 'the action fetches every file with the workflow token and fails when one is missing');
  assert.ok(save > 0, 'only a push to dev or main that missed the Gallery cache saves it');
  assert.ok(trim > fetch, 'the run that saves the Gallery cache first deletes the entries the manifest does not name');
  assert.equal(action.slice(trim, save).split('\n    - name: ').length, 2, 'the trim step comes right before the save');
  assert.match(action.slice(save), new RegExp(`with:\\n {8}path: ~/\\.cache/gbdraw/gallery\\n {8}key: \\$\\{\\{ steps\\.${id}\\.outputs\\.cache-primary-key \\}\\}\\n`));
  assert.ok(testData < gallery.index && gallery.index < fetch && fetch < save, 'restore both caches, fetch, then save');
  assert.equal((action.match(/uses: /g) || []).length, 3);
  // The action sets up every gbdraw job, so a change to it runs the full plan.
  assert.equal(classifyPath('.github/actions/test-data-cache/action.yml').impact, 'full');

  const workflowsDir = resolve(REPOSITORY_ROOT, '.github/workflows');
  const managedThenFetch = /\n      - name: Install the managed LOSAT runtime\n((?:        (?:id|if): [^\n]+\n)*)        uses: \.\/\.github\/actions\/managed-losat\n(?:        with:\n(?:          [^\n]*\n)+)?\n?      - name: Fetch the files kept in Releases\n((?:        if: [^\n]+\n)?)        uses: \.\/\.github\/actions\/test-data-cache\n/;
  const condition = (lines) => lines.match(/        if: ([^\n]+)\n/)?.[1] || '';
  const users = [];
  for (const name of readdirSync(workflowsDir).filter((file) => file.endsWith('.yml')).sort()) {
    const workflow = readFileSync(resolve(workflowsDir, name), 'utf8');
    assert.ok(!workflow.includes('.cache/gbdraw/gallery') && !workflow.includes('test_data.py fetch'),
      `${name} fetches the files kept in Releases only through the action`);
    const jobIds = [...workflow.slice(workflow.indexOf('\njobs:\n')).matchAll(/\n  ([a-z0-9-]+):\n/g)].map(([, id]) => id);
    for (const id of jobIds) {
      const source = workflowJobOf(workflow, id);
      const uses = source.split('uses: ./.github/actions/test-data-cache\n').length - 1;
      const pytestSteps = source.split('\n      - name: ').slice(1).filter((step) => /python -m pytest /.test(step));
      if (!source.includes('uses: ./.github/actions/managed-losat\n')) {
        assert.equal(uses, 0, `${name}:${id} installs gbdraw before the action`);
        assert.equal(pytestSteps.length, 0, `${name}:${id} runs pytest only after the action`);
        continue;
      }
      users.push(`${name}:${id}`);
      assert.equal(uses, 1, `${name}:${id} fetches the files kept in Releases once`);
      const step = source.match(managedThenFetch);
      assert.ok(step, `${name}:${id} fetches the files kept in Releases right after the managed LOSAT runtime`);
      assert.equal(condition(step[2]), condition(step[1]),
        `${name}:${id} fetches under the condition of its managed LOSAT runtime`);
      // conftest.py fetches again at the start of every pytest run; the token authenticates the
      // API fallback when a download fails there.
      for (const pytestStep of pytestSteps) {
        assert.ok(source.indexOf(pytestStep) > step.index, `${name}:${id} fetches before pytest`);
        assert.ok(pytestStep.includes('\n          GITHUB_TOKEN: ${{ github.token }}\n'),
          `${name}:${id} gives pytest the token: ${pytestStep.split('\n')[0]}`);
      }
    }
  }
  assert.deepEqual(users, [
    'ci-inventory.yml:gff3-biopython-head',
    'deploy_web.yml:gallery-publication-browser',
    'gallery-publication.yml:browser',
    'gallery-publication.yml:performance',
    'test.yml:core',
    'test.yml:core-pr',
    'test.yml:recipes-standard',
    'test.yml:gallery',
    'test.yml:examples',
    'test.yml:browser',
    'test.yml:web-contracts-pr',
    'test.yml:web-pr-smoke',
    'test.yml:playwright-functional',
    'test.yml:playwright-performance',
    'test.yml:acceptance-supported-main',
    'test.yml:slow-main',
    'test.yml:vibrio-generate-release',
    'test.yml:render-stage-universe-release',
    'test.yml:losat-cache-browser-acceptance',
    'test.yml:promotion-audit-recipes',
    'test.yml:promotion-audit-sweeps',
    'test.yml:promotion-audit-journeys',
    'test.yml:promotion-audit-random-walk'
  ]);
});

test('every job that installs gbdraw from the checkout installs the managed LOSAT release through one action', () => {
  // gbdraw/bin holds no LOSAT build. A test or tool reaches native LOSAT through the CLI or the
  // Python API, also from a Node or Playwright test that spawns the CLI, so every job that
  // installs gbdraw from the checkout runs the one composite action right after the install.
  const action = readFileSync(resolve(REPOSITORY_ROOT, '.github/actions/managed-losat/action.yml'), 'utf8');
  const restore = action.search(/uses: actions\/cache@[0-9a-f]{40} # v\d+\.\d+\.\d+\n {6}with:\n {8}path: ~\/\.cache\/gbdraw\/losat\n {8}key: gbdraw-losat-\$\{\{ runner\.os \}\}-\$\{\{ runner\.arch \}\}-\$\{\{ hashFiles\('gbdraw\/data\/losat-release\.json'\) \}\}\n/);
  assert.ok(restore > 0, 'the action restores the cache keyed by the release lock');
  const setup = action.indexOf('if python -m gbdraw.cli setup-losat; then\n');
  assert.ok(restore < setup, 'setup-losat runs after the cache');
  // Only an explicit optional: "true" turns a failed install into installed=false.
  assert.ok(action.slice(setup).includes('elif [[ "$OPTIONAL" == true ]]; then\n'), 'a failed install fails the job by default');
  assert.match(action, /optional:\n[\s\S]*?default: "false"\n/);
  // The action sets up every gbdraw job, so a change to it runs the full plan.
  assert.equal(classifyPath('.github/actions/managed-losat/action.yml').impact, 'full');

  const workflowsDir = resolve(REPOSITORY_ROOT, '.github/workflows');
  const install = /\n      - name: [^\n]+\n(?:        (?!uses:)[^\n]*\n|\n(?=        ))*?[^\n]*pip install -e[^\n]*\n(?:        [^\n]*\n)*/;
  const managed = /^\n(?:      #[^\n]*\n)*      - name: Install the managed LOSAT runtime\n(?:        (?:id|if): [^\n]+\n)*        uses: \.\/\.github\/actions\/managed-losat\n/;
  // The step's own `if:`, '' when it has none.
  const condition = (step) => step.match(/\n        if: ([^\n]+)\n/)?.[1] || '';
  const users = [];
  for (const name of readdirSync(workflowsDir).filter((file) => file.endsWith('.yml')).sort()) {
    const workflow = readFileSync(resolve(workflowsDir, name), 'utf8');
    assert.ok(!workflow.includes('gbdraw.cli setup-losat') && !workflow.includes('.cache/gbdraw/losat'),
      `${name} installs LOSAT only through the action`);
    const jobIds = [...workflow.slice(workflow.indexOf('\njobs:\n')).matchAll(/\n  ([a-z0-9-]+):\n/g)].map(([, id]) => id);
    for (const id of jobIds) {
      const source = workflowJobOf(workflow, id);
      const uses = source.split('uses: ./.github/actions/managed-losat\n').length - 1;
      const step = source.match(install);
      if (!step) {
        assert.equal(uses, 0, `${name}:${id} installs gbdraw before the action`);
        continue;
      }
      users.push(`${name}:${id}`);
      assert.equal(uses, 1, `${name}:${id} runs the action once`);
      const after = source.slice(step.index + step[0].length).replace(/^(?=      )/, '\n');
      assert.match(after, managed, `${name}:${id} runs the action right after installing gbdraw`);
      // A job that skips its install (an empty Playwright shard) skips the action too.
      assert.equal(condition(after.match(managed)[0]), condition(step[0]),
        `${name}:${id} runs the action under the condition of its gbdraw install`);
    }
  }
  assert.deepEqual(users, [
    'ci-inventory.yml:gff3-biopython-head',
    'deploy_web.yml:gallery-publication-browser',
    'gallery-publication.yml:browser',
    'gallery-publication.yml:performance',
    'test.yml:core',
    'test.yml:core-pr',
    'test.yml:recipes-standard',
    'test.yml:gallery',
    'test.yml:examples',
    'test.yml:browser',
    'test.yml:web-contracts-pr',
    'test.yml:web-pr-smoke',
    'test.yml:playwright-functional',
    'test.yml:playwright-performance',
    'test.yml:acceptance-supported-main',
    'test.yml:slow-main',
    'test.yml:vibrio-generate-release',
    'test.yml:render-stage-universe-release',
    'test.yml:losat-cache-browser-acceptance',
    'test.yml:promotion-audit-recipes',
    'test.yml:promotion-audit-sweeps',
    'test.yml:promotion-audit-journeys',
    'test.yml:promotion-audit-random-walk'
  ]);
});

test('browser jobs seed apt from one verified cache and bound their test steps', () => {
  const workflow = readTestsWorkflow();
  const job = (id) => workflowJobOf(workflow, id);
  const step = (source, name) => source.match(
    new RegExp(`\\n      - name: ${name}\\n[\\s\\S]*?(?=\\n      - |$)`)
  )?.[0] || '';
  const jobIds = [...workflow.slice(workflow.indexOf('\njobs:\n')).matchAll(/\n  ([a-z0-9-]+):\n/g)]
    .map(([, id]) => id);
  const browserJobs = jobIds.filter((id) => job(id).includes('uses: ./.github/actions/playwright-install'));
  assert.deepEqual(browserJobs, [
    'gallery',
    'browser',
    'web-contracts-pr',
    'web-pr-smoke',
    'playwright-functional',
    'playwright-performance',
    'acceptance-supported-main',
    'vibrio-generate-release',
    'losat-cache-browser-acceptance',
    'promotion-audit-sweeps',
    'promotion-audit-journeys',
    'promotion-audit-random-walk'
  ]);

  const cacheSteps = [
    'Restore Playwright system packages',
    'Install Playwright Chromium and system packages',
    'Save Playwright system packages'
  ];
  const prefix = 'playwright-apt-v1-${{ runner.os }}-${{ runner.arch }}-';
  const copies = new Set();
  for (const id of browserJobs) {
    const source = job(id);
    const [restore, install, save] = cacheSteps.map((name) => step(source, name));
    assert.ok(restore && install && save, `${id} must restore, install, and save`);
    assert.ok(source.indexOf(restore) < source.indexOf(install), id);
    assert.ok(source.indexOf(install) < source.indexOf(save), id);
    assert.doesNotMatch(source, /playwright install --with-deps chromium/, `${id}: the install lives in the composite action`);
    assert.match(restore, /id: playwright-apt\n[\s\S]*uses: actions\/cache\/restore@[0-9a-f]{40} # v\d+\.\d+\.\d+/);
    assert.ok(restore.includes(`key: ${prefix}\n`), id);
    assert.ok(restore.includes(`restore-keys: ${prefix}`), id);
    // The install step is one composite action; its limit is the step's own.
    assert.match(install, /id: playwright-install\n(?: {8}timeout-minutes: \d+\n)? {8}uses: \.\/\.github\/actions\/playwright-install\n {8}with:\n {10}runner: (?:npx|python)\n/);
    assert.match(install, /\n {8}timeout-minutes: \d+\n/, `${id}: the install step needs its own limit`);
    assert.doesNotMatch(source, /continue-on-error/);
    assert.equal((source.match(/uses: \.\/\.github\/actions\/playwright-install/g) || []).length, 1, id);
    assert.match(save, /uses: actions\/cache\/save@[0-9a-f]{40} # v\d+\.\d+\.\d+/);
    assert.match(save, /steps\.playwright-install\.outputs\.apt-cache-key != ''/);
    assert.match(
      save,
      /steps\.playwright-install\.outputs\.apt-cache-key != steps\.playwright-apt\.outputs\.cache-matched-key/
    );
    assert.match(save, /key: \$\{\{ steps\.playwright-install\.outputs\.apt-cache-key \}\}/);
    copies.add([restore, install, save].join('')
      .replace(/\n {8}if: (?:env\.GBDRAW_GALLERY_PR_PARITY == 'true'|matrix\.surface == 'browser'|steps\.shard\.outputs\.files != '')(?=\n)/g, '')
      .replace(/\n {8}timeout-minutes: \d+(?=\n)/g, '')
      .replace('runner: python', 'runner: npx'));
  }
  assert.equal(copies.size, 1, 'every browser job must use the same cache steps');
  const installAction = readFileSync(resolve(REPOSITORY_ROOT, '.github/actions/playwright-install/action.yml'), 'utf8');
  // apt only receives cached files; the install command and its exit status are unchanged.
  assert.match(
    installAction,
    /sudo cp -t \/var\/cache\/apt\/archives\/ ~\/\.cache\/playwright-apt\/\*\.deb [^\n]*\n[\s\S]*npx playwright install --with-deps chromium[^\n]*\n[\s\S]*python -m playwright install --with-deps chromium[^\n]*\n/
  );
  // Before the install, only the Ubuntu archive stays in apt's sources: another source failing `apt-get update` fails the install.
  assert.match(
    installAction,
    /sudo find \/etc\/apt\/sources\.list\.d [^\n]*! -name ubuntu\.sources [^\n]*\|\| true\n[\s\S]*case "\$PLAYWRIGHT_RUNNER" in/
  );
  // A missing or misspelled runner fails the step; the accepted values are the ones the workflows pass.
  assert.match(installAction, /\*\) echo "unknown runner: \$PLAYWRIGHT_RUNNER" >&2; exit 2 ;;/);
  const accepted = [...installAction.matchAll(/^ {10}(\w+)\) /gm)].map((m) => m[1]);
  assert.deepEqual(accepted, ['npx', 'python']);
  assert.match(installAction, /\n {6}id: install\n/);
  assert.match(installAction, /echo "apt-cache-key=[^\n]*" >> "\$GITHUB_OUTPUT"/);
  assert.doesNotMatch(installAction, /playwright install[^\n]*(?:\|\||continue-on-error)/);
  assert.match(installAction, /sudo apt-get autoclean/);
  assert.match(installAction, /sha256sum -- \*\.deb \| LC_ALL=C sort \| sha256sum/);
  assert.match(
    installAction,
    /echo "apt-cache-key=playwright-apt-v1-\$\{RUNNER_OS\}-\$\{RUNNER_ARCH\}-\$\{sum\}" >> "\$GITHUB_OUTPUT"/
  );
  assert.match(installAction, /value: \$\{\{ steps\.install\.outputs\.apt-cache-key \}\}/);

  const jobTimeouts = Object.fromEntries(browserJobs.map((id) => [
    id,
    Number(job(id).match(/\n    timeout-minutes: (\d+)\n/)?.[1])
  ]));
  assert.deepEqual(jobTimeouts, {
    gallery: 25,
    browser: 25,
    'web-contracts-pr': 30,
    'web-pr-smoke': 20,
    'playwright-functional': 45,
    'playwright-performance': 25,
    'acceptance-supported-main': 20,
    'vibrio-generate-release': 35,
    'losat-cache-browser-acceptance': 20,
    'promotion-audit-sweeps': 120,
    'promotion-audit-journeys': 45,
    'promotion-audit-random-walk': 120
  });
  const stepTimeouts = {
    gallery: { 'Run Gallery tests': 10, 'Verify Gallery first-Generate parity': 10 },
    browser: {
      'Run Web JavaScript tests': 15,
      'Run Python browser tests': 10,
      'Run package build integration': 5,
      'Run offline GUI browser contracts': 5
    },
    'web-contracts-pr': { 'Run fast Web JavaScript contracts': 15, 'Run non-slow Python browser tests': 15 },
    'web-pr-smoke': { 'Run Playwright PR smoke': 10 },
    'promotion-audit-journeys': { 'Run the user journey': 35 },
    'promotion-audit-random-walk': { 'Run the live-vs-Generate random walk': 100 },
    'playwright-performance': { 'Run Playwright performance tests': 10 },
    'vibrio-generate-release': { 'Run Vibrio full generation': 25 }
  };
  // The step is identical at every site, so one limit covers all of them: 1.5 times the longest
  // green install over 230 runs (2348 samples, median 23 s, longest 487 s), rounded up to whole minutes.
  const installLimit = 13;
  for (const id of browserJobs) {
    assert.match(step(job(id), 'Install Playwright Chromium and system packages'), new RegExp(`\\n {8}timeout-minutes: ${installLimit}\\n`), id);
  }
  // The same install runs in the publication and deploy workflows.
  for (const [path, count] of [['gallery-publication.yml', 1], ['deploy_web.yml', 2]]) {
    const workflow = readFileSync(resolve(REPOSITORY_ROOT, '.github/workflows', path), 'utf8');
    assert.doesNotMatch(workflow, /playwright install/, path);
    const steps = workflow.match(/- name: Install Playwright Chromium and system packages\n {8}timeout-minutes: 13\n {8}uses: \.\/\.github\/actions\/playwright-install\n {8}with:\n {10}runner: npx\n/g) || [];
    assert.equal(steps.length, count, path);
  }
  for (const [id, limits] of Object.entries(stepTimeouts)) {
    for (const [name, minutes] of Object.entries(limits)) {
      assert.match(step(job(id), name), new RegExp(`\\n {8}timeout-minutes: ${minutes}\\n`), `${id}: ${name}`);
    }
  }

  for (const id of ['ci-impact', 'web-change-budget']) {
    assert.match(
      job(id),
      /uses: actions\/checkout@[0-9a-f]{40} # v\d+\.\d+\.\d+\n {8}with:\n {10}fetch-depth: 0\n(?: {10}#[^\n]*\n)? {10}filter: blob:none\n/,
      id
    );
  }
  assert.match(job('ci-impact'), /node-version-file: \.node-version\n {10}cache: npm\n[\s\S]*run: npm ci/);
});

test('aggregate gates and the Gallery planner tolerate a slow checkout', () => {
  const read = (path) => readFileSync(resolve(REPOSITORY_ROOT, path), 'utf8');
  const jobIn = workflowJobOf;
  const tests = read('.github/workflows/test.yml');
  const gallery = read('.github/workflows/gallery-publication.yml');
  // A checkout alone has taken 63 s, so a 1-minute gate can cancel a run whose jobs all passed.
  for (const [workflow, id] of [
    [tests, 'dev-staging-gate'],
    [tests, 'release-gate'],
    [gallery, 'readiness-gate']
  ]) {
    assert.match(jobIn(workflow, id), /\n    timeout-minutes: 5\n/, id);
  }
  // PR / gate also checks out dev, merges the pull request, and runs the fresh guards.
  assert.match(jobIn(tests, 'pr-gate'), /\n    timeout-minutes: 10\n/);
  // A full-history checkout with blobs has taken 4 min 53 s of this 5-minute job.
  const planner = jobIn(gallery, 'ci-impact');
  assert.match(planner, /\n    timeout-minutes: 5\n/);
  assert.match(
    planner,
    /uses: actions\/checkout@[0-9a-f]{40} # v\d+\.\d+\.\d+\n {8}with:\n {10}ref: \$\{\{ github\.sha \}\}\n {10}fetch-depth: 0\n(?: {10}#[^\n]*\n)? {10}filter: blob:none\n/
  );
});


const TREE = Object.freeze({ same: 'd'.repeat(40), other: 'e'.repeat(40) });
const TEST_SHARDS = Object.freeze([
  ['tests/web/a.playwright.spec.js', 'tests/web/right-drawer.playwright.spec.js'],
  ['tests/web/contracts/session-regenerate-intent.playwright.spec.js'],
  [], [], [], [], [], []
]);

// The head's measurements name every spec of TEST_SHARDS.
const TEST_MEASUREMENTS = JSON.stringify({
  shardCount: TEST_SHARDS.length,
  secondsPerCase: Object.fromEntries(TEST_SHARDS.flat().map((path) => [path, 10]))
});

const emptyResult = (status = 0) => ({ status, stdout: Buffer.alloc(0), stderr: Buffer.alloc(0) });

const gitRouter = ({
  diff = null,
  trees = [TREE.same, TREE.other],
  grep = [],
  grepStatus,
  blobs = {},
  ancestor = true,
  calls = []
} = {}) => (_root, args) => {
  calls.push(args);
  if (args[0] === 'diff') return diff === null ? emptyResult() : gitResult(...diff);
  if (args[0] === 'rev-parse' && args[1] === '--verify') {
    return { status: 0, stdout: Buffer.from(`${args.at(-1).replace('^{commit}', '')}\n`), stderr: Buffer.alloc(0) };
  }
  if (args[0] === 'rev-parse') {
    return trees === null ? emptyResult(128) : { status: 0, stdout: Buffer.from(`${trees.join('\n')}\n`), stderr: Buffer.alloc(0) };
  }
  if (args[0] === 'merge-base') return emptyResult(ancestor ? 0 : 1);
  if (args[0] === 'grep') {
    const head = args[args.indexOf('--') - 1];
    const output = grep.map(([path, line]) => `${head}:${path}\0${line}\n`).join('');
    return { status: grepStatus ?? (output ? 0 : 1), stdout: Buffer.from(output), stderr: Buffer.alloc(0) };
  }
  if (args[0] === 'cat-file') {
    const spec = args.at(-1);
    const path = spec.slice(spec.indexOf(':') + 1);
    const source = { 'tests/ci/functional-shards.json': TEST_MEASUREMENTS, ...blobs }[path];
    return source === undefined
      ? { status: 128, stdout: Buffer.alloc(0), stderr: Buffer.from(`missing ${path}`) }
      : { status: 0, stdout: Buffer.from(source), stderr: Buffer.alloc(0) };
  }
  throw new Error(`unexpected git ${args.join(' ')}`);
};

const pushConfiguration = (profile) => configuration({ CI_IMPACT_PROFILE: profile, CI_IMPACT_EVENT_NAME: 'push' });
const parentEvidence = (profile) => successfulEvidence(profile === 'gallery' ? {
  workflowPath: '.github/workflows/gallery-publication.yml',
  aggregateName: 'Gallery readiness / gate'
} : {});

test('identical trees inherit every job on dev and Gallery pushes with direct-parent evidence', async () => {
  for (const profile of ['dev', 'gallery']) {
    const calls = [];
    let evidenceArguments;
    const outcome = await buildImpactPlan({
      configuration: pushConfiguration(profile),
      token: 'test-token',
      runGitImpl: gitRouter({ diff: null, trees: [TREE.same, TREE.same], calls }),
      verifyWorkflowEvidenceImpl: async (args) => {
        evidenceArguments = args;
        return parentEvidence(profile);
      }
    });
    assert.deepEqual(calls.find((args) => args[0] === 'rev-parse'),
      ['rev-parse', `${SHA.base}^{tree}`, `${SHA.head}^{tree}`], profile);
    assert.equal(evidenceArguments.expectedHeadSha, SHA.base, profile);
    assert.equal(outcome.plan.decision, 'selective', profile);
    assert.equal(outcome.plan.basis, 'IDENTICAL_TREE_WITH_DIRECT_PARENT_EVIDENCE', profile);
    assert.deepEqual(outcome.plan.capabilities, ['none'], profile);
    assert.equal(outcome.plan.changedPathCount, 0, profile);
    assert.deepEqual(outcome.plan.requiredJobs, [], profile);
    assert.equal(outcome.plan.inheritedEvidence.headSha, SHA.base, profile);
  }
});

test('identical trees without parent evidence run the complete profile', async () => {
  for (const profile of ['dev', 'gallery']) {
    const outcome = await buildImpactPlan({
      configuration: pushConfiguration(profile),
      token: 'test-token',
      runGitImpl: gitRouter({ diff: null, trees: [TREE.same, TREE.same] }),
      verifyWorkflowEvidenceImpl: async () => {
        throw new PromotionReadinessError('RUN_NOT_SUCCESSFUL', 'parent failed');
      }
    });
    assert.equal(outcome.plan.decision, 'full', profile);
    assert.equal(outcome.plan.basis, 'INHERITED_EVIDENCE_UNAVAILABLE', profile);
    assert.deepEqual(outcome.plan.requiredJobs, knownJobsFor(profile), profile);
  }
});

test('an empty diff without a proven identical tree stays invalid', async () => {
  for (const trees of [[TREE.same, TREE.other], null]) {
    let evidenceCalls = 0;
    const outcome = await buildImpactPlan({
      configuration: pushConfiguration('dev'),
      token: 'test-token',
      runGitImpl: gitRouter({ diff: null, trees }),
      verifyWorkflowEvidenceImpl: async () => { evidenceCalls += 1; }
    });
    assert.equal(evidenceCalls, 0);
    assert.equal(outcome.plan.impact, 'full');
    assert.equal(outcome.plan.basis, 'UNKNOWN_OR_INVALID_CHANGE');
  }
});

const leafOutcome = (profile, gitOptions, evidence = async () => parentEvidence(profile)) => buildImpactPlan({
  configuration: pushConfiguration(profile),
  token: 'test-token',
  runGitImpl: gitRouter(gitOptions),
  verifyWorkflowEvidenceImpl: evidence
});

test('dev leaf-test pushes run only the jobs that execute the changed tests', async () => {
  const allPytest = ['core', 'recipes-standard', 'gallery', 'browser'];
  for (const [diff, blobs, requiredJobs, leafTests] of [
    [['M', 'tests/web/label-editor.test.mjs'], {}, ['browser'],
      [{ path: 'tests/web/label-editor.test.mjs', kind: 'node', jobs: ['browser'] }]],
    [['M', 'tests/web/right-drawer.playwright.spec.js'], {}, ['playwright-functional'],
      [{ path: 'tests/web/right-drawer.playwright.spec.js', kind: 'functional', jobs: ['playwright-functional'] }]],
    [['M', 'tests/web/webapp-performance.playwright.spec.js'], {}, ['playwright-performance'],
      [{ path: 'tests/web/webapp-performance.playwright.spec.js', kind: 'performance', jobs: ['playwright-performance'] }]],
    [['M', GALLERY_PARITY_SPEC], {}, [], [{ path: GALLERY_PARITY_SPEC, kind: 'gallery-parity', jobs: [] }]],
    [['M', VIBRIO_FULL_GENERATION_SPEC], {}, [], [{ path: VIBRIO_FULL_GENERATION_SPEC, kind: 'release-only', jobs: [] }]],
    [['M', 'tests/test_regression.py'], { 'tests/test_regression.py': 'def test_a():\n    assert True\n' }, ['core'],
      [{ path: 'tests/test_regression.py', kind: 'python', jobs: ['core'] }]],
    [['A', 'tests/test_new_browser.py'], { 'tests/test_new_browser.py': 'import pytest\npytestmark = pytest.mark.browser\n' },
      ['core', 'browser'], [{ path: 'tests/test_new_browser.py', kind: 'python', jobs: ['core', 'browser'] }]],
    [['M', 'tests/test_dynamic.py'], { 'tests/test_dynamic.py': 'import pytest\nmarker = getattr(pytest.mark, "browser")\n' },
      allPytest, [{ path: 'tests/test_dynamic.py', kind: 'python', jobs: allPytest }]],
    [['D', 'tests/test_retired.py'], {}, allPytest, [{ path: 'tests/test_retired.py', kind: 'python', jobs: allPytest }]],
    [['M', 'docs/FAQ.md', 'M', 'tests/web/label-editor.test.mjs'], {}, ['recipes-standard', 'browser'],
      [{ path: 'tests/web/label-editor.test.mjs', kind: 'node', jobs: ['browser'] }]],
    [['M', 'docs/internal/SELECTIVE_CI.md', 'M', '.gitignore', 'D', 'tests/web/retired.test.mjs'], {}, ['web-change-budget', 'browser'],
      [{ path: 'tests/web/retired.test.mjs', kind: 'node', jobs: ['browser'] }]]
  ]) {
    const outcome = await leafOutcome('dev', { diff, blobs });
    assert.equal(outcome.plan.decision, 'selective', diff.join(' '));
    assert.equal(outcome.plan.basis, 'LEAF_TEST_CHANGE_WITH_DIRECT_PARENT_EVIDENCE', diff.join(' '));
    assert.deepEqual(outcome.plan.requiredJobs, requiredJobs, diff.join(' '));
    assert.deepEqual(outcome.plan.leafTests, leafTests, diff.join(' '));
  }
});

test('the reference check names the head tree and skips documentation and runner lists', async () => {
  const calls = [];
  const outcome = await leafOutcome('dev', {
    diff: ['M', 'tests/web/request.test.mjs', 'M', 'tests/test_regression.py'],
    blobs: { 'tests/test_regression.py': 'def test_a():\n    pass\n' },
    calls,
    grep: [
      ['tests/web/request.test.mjs', "import './request.test.mjs';"],
      ['tests/test_api_session.py', 'NODE_TEST = "tests/web/session-request.test.mjs"'],
      ['tests/test_other.py', 'def test_regression_handles_inputs():'],
      ['README.md', 'Run tests/web/request.test.mjs and tests/test_regression.py'],
      ['docs/FAQ.md', 'tests/test_regression.py'],
      ['.github/pull_request_template.md', 'tests/web/request.test.mjs'],
      ['.github/workflows/test.yml', 'node tests/web/request.test.mjs'],
      ['tests/ci/functional-shards.json', '"tests/web/request.test.mjs"'],
      ['playwright.config.js', 'request.test.mjs'],
      ['package.json', '"x": "node tests/web/request.test.mjs"']
    ]
  });
  const grep = calls.find((args) => args[0] === 'grep');
  assert.deepEqual(grep.slice(0, 4), ['grep', '-I', '-z', '-F']);
  assert.ok(grep.includes('request.test.mjs'));
  assert.ok(grep.includes('test_regression'));
  assert.equal(grep[grep.indexOf('--') - 1], SHA.head);
  for (const exclusion of [':(exclude)docs/', ':(exclude)tests/ci/', ':(exclude).github/workflows/']) {
    assert.ok(grep.includes(exclusion), exclusion);
  }
  assert.equal(outcome.plan.basis, 'LEAF_TEST_CHANGE_WITH_DIRECT_PARENT_EVIDENCE');
  assert.deepEqual(outcome.plan.requiredJobs, ['core', 'browser']);
});

test('test files that another file uses, shared test code, and unrouted specs keep the complete dev tier', async () => {
  for (const [label, options] of [
    ['run by another test', {
      diff: ['M', 'tests/web/session-request.test.mjs'],
      grep: [['tests/test_api_session.py', 'NODE_TEST = REPOSITORY / "tests/web/session-request.test.mjs"']]
    }],
    ['imported Python module', {
      diff: ['M', 'tests/test_collinearity_units.py'],
      blobs: { 'tests/test_collinearity_units.py': 'def _observe():\n    pass\n' },
      grep: [['tests/test_protein_s078.py', 'from tests.test_collinearity_units import _boundaries']]
    }],
    ['named by a tool', {
      diff: ['M', 'tests/web/feature-catalog.test.mjs'],
      grep: [['tools/web-product-impact-map.json', '"tests/web/feature-catalog.test.mjs"']]
    }],
    ['shared helper', { diff: ['M', 'tests/web/helpers/app-lifecycle.cjs'] }],
    ['shared input', { diff: ['M', 'tests/test_inputs/example.gbk'] }],
    ['spec without measurements', { diff: ['A', 'tests/web/new-feature.playwright.spec.js'] }],
    ['renamed spec without new measurements', {
      diff: ['R100', 'tests/web/right-drawer.playwright.spec.js', 'tests/web/right-drawer-renamed.playwright.spec.js']
    }],
    ['deleted spec that keeps its measurements', { diff: ['D', 'tests/web/right-drawer.playwright.spec.js'] }],
    ['unrouted contract spec', { diff: ['M', 'tests/web/contracts/unknown.serial.spec.js'] }],
    ['reference scan failure', { diff: ['M', 'tests/web/label-editor.test.mjs'], grepStatus: 2 }],
    ['leaf test with runtime source', {
      diff: ['M', 'tests/web/label-editor.test.mjs', 'M', 'gbdraw/web/js/app/label-editor.js']
    }]
  ]) {
    let evidenceCalls = 0;
    const outcome = await leafOutcome('dev', options, async () => {
      evidenceCalls += 1;
      return parentEvidence('dev');
    });
    assert.equal(evidenceCalls, 0, label);
    assert.equal(outcome.plan.decision, 'full', label);
    assert.equal(outcome.plan.basis, 'FULL_CHANGE', label);
    assert.equal(outcome.plan.leafTests, null, label);
    assert.deepEqual(outcome.plan.requiredJobs, knownJobsFor('dev'), label);
  }
});

test('leaf-test pushes without parent evidence run the complete profile', async () => {
  for (const profile of ['dev', 'gallery']) {
    const outcome = await leafOutcome(profile, { diff: ['M', 'tests/web/label-editor.test.mjs'] }, async () => {
      throw new PromotionReadinessError('NO_MATCHING_RUN', 'parent run replaced');
    });
    assert.equal(outcome.plan.decision, 'full', profile);
    assert.equal(outcome.plan.basis, 'INHERITED_EVIDENCE_UNAVAILABLE', profile);
    assert.equal(outcome.plan.leafTests, null, profile);
    assert.deepEqual(outcome.plan.requiredJobs, knownJobsFor(profile), profile);
  }
});

test('Gallery publication inherits leaf-test changes unless its browser job runs the changed spec', async () => {
  const other = await leafOutcome('gallery', { diff: ['M', 'tests/web/gallery-session-publication.test.mjs'] });
  assert.equal(other.plan.basis, 'LEAF_TEST_CHANGE_WITH_DIRECT_PARENT_EVIDENCE');
  assert.deepEqual(other.plan.requiredJobs, []);
  const parity = await leafOutcome('gallery', { diff: ['M', 'docs/FAQ.md', 'M', GALLERY_PARITY_SPEC] });
  assert.equal(parity.plan.basis, 'LEAF_TEST_CHANGE_WITH_DIRECT_PARENT_EVIDENCE');
  assert.deepEqual(parity.plan.requiredJobs, ['browser']);
  assert.deepEqual(parity.plan.leafTests, [{ path: GALLERY_PARITY_SPEC, kind: 'gallery-parity', jobs: ['browser'] }]);
});

test('pull request planning ignores the leaf-test route', async () => {
  const calls = [];
  const outcome = await buildImpactPlan({
    configuration: configuration(),
    token: 'test-token',
    runGitImpl: gitRouter({ diff: ['M', 'tests/web/label-editor.test.mjs'], calls }),
    verifyWorkflowEvidenceImpl: async () => successfulEvidence()
  });
  assert.equal(calls.some((args) => args[0] === 'grep'), false);
  assert.equal(outcome.plan.basis, 'LIGHT_CHANGE_WITH_DIRECT_BASE_EVIDENCE');
  assert.equal(outcome.plan.leafTests, null);
  assert.ok(outcome.plan.requiredJobs.includes('playwright-functional'));
});

const devLeafPlan = (leafTests) => createImpactPlan({
  profile: 'dev',
  impact: 'web-runtime',
  capabilities: ['web-runtime'],
  decision: 'selective',
  basis: 'LEAF_TEST_CHANGE_WITH_DIRECT_PARENT_EVIDENCE',
  changeBaseSha: SHA.base,
  changeHeadSha: SHA.head,
  workflowSha: SHA.workflow,
  changedPathCount: leafTests.length,
  inheritedEvidence: {
    workflowPath: '.github/workflows/test.yml',
    aggregateName: 'Dev staging / gate',
    headSha: SHA.base,
    runId: 101,
    aggregateJobId: 202,
    runUrl: 'https://github.com/satoshikawato/gbdraw/actions/runs/101',
    aggregateJobUrl: 'https://github.com/satoshikawato/gbdraw/actions/runs/101/job/202'
  },
  leafTests
});

const fullDevPlan = () => createImpactPlan({
  profile: 'dev',
  impact: 'web-runtime',
  decision: 'full',
  basis: 'FULL_CHANGE',
  changeBaseSha: SHA.base,
  changeHeadSha: SHA.head,
  workflowSha: SHA.workflow,
  changedPathCount: 1,
  inheritedEvidence: null
});

test('functional shards intersect their assigned specs with the changed leaf specs', () => {
  const plan = devLeafPlan([
    { path: 'tests/web/right-drawer.playwright.spec.js', kind: 'functional', jobs: ['playwright-functional'] }
  ]);
  assert.deepEqual(functionalShardFiles({ plan, shards: TEST_SHARDS, shard: 1 }), ['tests/web/right-drawer.playwright.spec.js']);
  assert.deepEqual(functionalShardFiles({ plan, shards: TEST_SHARDS, shard: 2 }), []);
  assert.deepEqual(functionalShardFiles({ plan: fullDevPlan(), shards: TEST_SHARDS, shard: 1 }), TEST_SHARDS[0]);
  assert.deepEqual(functionalShardFiles({ plan: fullDevPlan(), shards: TEST_SHARDS, shard: 2 }), TEST_SHARDS[1]);
  // A changed spec in no planned shard would run nowhere, so the shard fails instead of passing empty.
  const unplanned = TEST_SHARDS.map((files) => files.filter((path) => path !== 'tests/web/right-drawer.playwright.spec.js'));
  assert.throws(() => functionalShardFiles({ plan, shards: unplanned, shard: 2 }), { code: 'UNPLANNED_LEAF_SPEC' });
  for (const shard of [0, 9, 1.5]) {
    assert.throws(() => functionalShardFiles({ plan, shards: TEST_SHARDS, shard }), { code: 'INVALID_SHARD' });
  }
  // The helper that reads a plan is the helper whose policy made it (the trusted base's on a pull
  // request), so a plan of another schema or job list fails like any malformed plan.
  const olderSchema = { ...JSON.parse(JSON.stringify(plan)), schemaVersion: IMPACT_PLAN_SCHEMA_VERSION - 1 };
  delete olderSchema.leafTests;
  assert.throws(() => functionalShardFiles({ plan: olderSchema, shards: TEST_SHARDS, shard: 1 }),
    { code: 'INVALID_PLAN_SCHEMA' });
  const otherJobs = { ...fullDevPlan(), requiredJobs: fullDevPlan().requiredJobs.slice(1) };
  assert.throws(() => functionalShardFiles({ plan: otherJobs, shards: TEST_SHARDS, shard: 1 }),
    { code: 'REQUIRED_JOBS_MISMATCH' });
  assert.throws(() => functionalShardFiles({ plan: { ...plan, leafTests: [] }, shards: TEST_SHARDS, shard: 1 }),
    { code: 'INVALID_LEAF_TESTS' });
  const browserOnly = devLeafPlan([{ path: 'tests/web/label-editor.test.mjs', kind: 'node', jobs: ['browser'] }]);
  assert.throws(() => functionalShardFiles({ plan: browserOnly, shards: TEST_SHARDS, shard: 1 }),
    { code: 'FUNCTIONAL_NOT_REQUIRED' });
});

test('shard-files writes the changed specs of one shard from the planned lists', async () => {
  const spec = 'tests/web/right-drawer.playwright.spec.js';
  const plan = devLeafPlan([{ path: spec, kind: 'functional', jobs: ['playwright-functional'] }]);
  const run = async (shard, env) => {
    const writes = new Map();
    const stderr = textWriter();
    const status = await runCiImpactCli({
      argv: ['shard-files', String(shard)],
      env: { CI_IMPACT_PLAN_JSON: JSON.stringify(plan), GITHUB_OUTPUT: '/tmp/shard-output', ...env },
      cwd: REPOSITORY_ROOT,
      stdout: textWriter().stream,
      stderr: stderr.stream,
      appendFileImpl: (path, content) => writes.set(path, (writes.get(path) || '') + content)
    });
    return { status, output: writes.get('/tmp/shard-output'), stderr: stderr.value() };
  };
  for (const shard of [1, 2]) {
    const result = await run(shard, { CI_IMPACT_FUNCTIONAL_SHARDS_JSON: JSON.stringify(TEST_SHARDS) });
    assert.equal(result.status, 0, result.stderr);
    assert.equal(result.output, `files=${shard === 1 ? spec : ''}\n`);
  }
  // The lists come only from the run's plan job; the checked-in file is never a fallback.
  const missing = await run(1, {});
  assert.equal(missing.status, 1);
  assert.match(missing.stderr, /MISSING_ENVIRONMENT/);
  assert.equal(missing.output, undefined);
});

const classifyOutcome = async (gitOptions, argv = ['classify', '--base', SHA.base, '--head', SHA.head]) => {
  const stdout = textWriter();
  const stderr = textWriter();
  const status = await runCiImpactCli({
    argv,
    env: {},
    cwd: REPOSITORY_ROOT,
    stdout: stdout.stream,
    stderr: stderr.stream,
    runGitImpl: gitRouter(gitOptions),
    verifyWorkflowEvidenceImpl: async () => assert.fail('classify must not query workflow evidence')
  });
  return { status, stderr: stderr.value(), result: status === 0 ? JSON.parse(stdout.value()) : null };
};

test('classify reports carry-forward verdicts from local Git data only', async () => {
  const all = { releaseEvidenceCarries: true, generatedArtifactChecksCarry: true, localTestEvidenceCarries: true };
  const sessionLog = await classifyOutcome({ diff: ['M', 'docs/internal/web-gui-audit-20260930/SESSION_LOG.md'] });
  assert.equal(sessionLog.status, 0, sessionLog.stderr);
  assert.equal(sessionLog.result.base, SHA.base);
  assert.equal(sessionLog.result.head, SHA.head);
  assert.equal(sessionLog.result.ancestor, true);
  assert.deepEqual(sessionLog.result.capabilities, ['documentation']);
  assert.deepEqual(sessionLog.result.paths, [{
    path: 'docs/internal/web-gui-audit-20260930/SESSION_LOG.md', status: 'M', impact: 'documentation',
    reason: 'DOCUMENTATION_TREE', leaf: null
  }]);
  assert.deepEqual(sessionLog.result.verdicts, all);

  const t13 = await classifyOutcome({ diff: ['M', VIBRIO_FULL_GENERATION_SPEC] });
  assert.deepEqual(t13.result.paths[0].leaf, { kind: 'release-only', markers: null, jobs: [] });
  assert.deepEqual(t13.result.verdicts, { ...all, releaseEvidenceCarries: false });

  const t11 = await classifyOutcome({ diff: [
    'M', 'gbdraw/web/gallery/sessions/example.gbdraw-session.json',
    'M', 'docs/images/tutorials/example.png',
    'M', 'docs/internal/web-gui-audit-20260930/SESSION_LOG.md'
  ] });
  assert.equal(t11.result.verdicts.generatedArtifactChecksCarry, false);

  const python = await classifyOutcome({
    diff: ['M', 'tests/test_recipe_example.py'],
    blobs: { 'tests/test_recipe_example.py': 'import pytest\npytestmark = pytest.mark.recipe\n' }
  });
  assert.deepEqual(python.result.paths[0].leaf, { kind: 'python', markers: ['recipe'], jobs: ['core', 'recipes-standard'] });
  assert.deepEqual(python.result.verdicts, { ...all, releaseEvidenceCarries: false });

  const unrelated = await classifyOutcome({ diff: ['M', 'docs/FAQ.md'], ancestor: false });
  assert.equal(unrelated.result.ancestor, false);
  assert.deepEqual(unrelated.result.verdicts, {
    releaseEvidenceCarries: false, generatedArtifactChecksCarry: false, localTestEvidenceCarries: false
  });

  const identical = await classifyOutcome({ diff: null, trees: [TREE.same, TREE.same] });
  assert.equal(identical.result.identicalTree, true);
  assert.deepEqual(identical.result.verdicts, all);

  for (const argv of [['classify'], ['classify', '--base', SHA.base], ['classify', '--head', SHA.head, '--base'],
    ['classify', '--base', SHA.base, '--head', SHA.head, '--extra', 'x']]) {
    const invalid = await classifyOutcome({}, argv);
    assert.equal(invalid.status, 1, argv.join(' '));
    assert.match(invalid.stderr, /INVALID_ARGUMENTS/);
  }
});

test('functional shards skip setup when no changed spec is assigned to them', () => {
  const job = workflowJobOf(readTestsWorkflow(), 'playwright-functional');
  const step = (name) => job.match(new RegExp(`\\n      - name: ${name}\\n[\\s\\S]*?(?=\\n      - |$)`))?.[0] || '';
  const select = step('Select the changed specs of this shard');
  assert.match(select, /id: shard/);
  assert.match(select, /CI_IMPACT_PLAN_JSON: \$\{\{ needs\.ci-impact\.outputs\.plan \}\}/);
  assert.match(select, /CI_IMPACT_FUNCTIONAL_SHARDS_JSON: \$\{\{ needs\.ci-impact\.outputs\.functional-shards \}\}/);
  // A pull request plan comes from the trusted base, so the trusted base's helper reads it, as in
  // PR / gate: the plan's job list then matches the policy that reads it even when the pull
  // request adds a job. Other events read their own plan with their own helper.
  assert.match(select, new RegExp(String.raw`run: node \$\{\{ github\.event_name == 'pull_request' && '\.ci-trusted-base/' \|\| '' \}\}tools/ci-impact\.mjs shard-files \$\{\{ matrix\.shard \}\}\n`));
  const trusted = step('Checkout trusted CI policy');
  const planner = workflowJobOf(readTestsWorkflow(), 'ci-impact');
  const plannerTrusted = planner.match(/\n      - name: Checkout trusted CI policy\n[\s\S]*?(?=\n      - |$)/)?.[0] || '';
  assert.ok(plannerTrusted, 'the planner checks out the trusted base');
  // A step ends at its blank line; the comment after it belongs to the next step.
  const stepBody = (text) => text.split('\n\n')[0].trimEnd();
  assert.equal(stepBody(trusted), stepBody(plannerTrusted), 'the shard reads the plan with the helper that made it');
  assert.ok(job.indexOf(trusted) < job.indexOf(select));
  assert.ok(job.indexOf(step('Set up Node.js')) < job.indexOf(select));
  for (const name of [
    'Set up Python 3.11',
    'Install Playwright functional dependencies',
    'Restore Playwright system packages',
    'Install Playwright Chromium and system packages',
    'Prepare browser wheel',
    'Build the Pyodide snapshot',
    'Run Playwright functional tests'
  ]) {
    assert.ok(job.indexOf(select) < job.indexOf(step(name)), name);
    assert.match(step(name), /\n        if: steps\.shard\.outputs\.files != ''\n/, name);
  }
  // SELECTIVE_CI.md "Pyodide snapshot": built after the browser wheel, served to every functional spec.
  const snapshot = step('Build the Pyodide snapshot');
  assert.ok(job.indexOf(step('Prepare browser wheel')) < job.indexOf(snapshot));
  assert.match(snapshot, /run: node tools\/build_pyodide_snapshot\.mjs "\$RUNNER_TEMP\/pyodide-snapshot"\n/);
  const run = step('Run Playwright functional tests');
  assert.match(run, /GBDRAW_TEST_PYODIDE_SNAPSHOT_DIR: \$\{\{ runner\.temp \}\}\/pyodide-snapshot\n/);
  assert.match(run, /FUNCTIONAL_SPECS: \$\{\{ steps\.shard\.outputs\.files \}\}/);
  assert.match(run, /files="\$FUNCTIONAL_SPECS"/);
  assert.doesNotMatch(run, /require\('\.\/tests\/ci\/functional-shards\.json'\)/);
});

// SELECTIVE_CI.md "Merged pull request inheritance".
const PR_HEAD = 'f'.repeat(40);
const RUNTIME_PR_JOBS = 'web-change-budget.gallery.web-contracts-pr.web-pr-smoke.playwright-functional';
const mergeGit = ({
  diff = ['M', 'gbdraw/web/js/app.js'],
  parents = [SHA.head, SHA.base, PR_HEAD],
  tree = TREE.same,
  calls = []
} = {}) => (_root, args) => {
  calls.push(args);
  if (args[0] === 'diff') return gitResult(...diff);
  if (args[0] === 'rev-list') return { status: 0, stdout: Buffer.from(`${parents.join(' ')}\n`), stderr: Buffer.alloc(0) };
  if (args[0] === 'rev-parse') return { status: 0, stdout: Buffer.from(`${tree}\n`), stderr: Buffer.alloc(0) };
  throw new Error(`unexpected git ${args.join(' ')}`);
};
const pullRequestRunEvidence = (records = [`${PR_PLAN_RECORD_PREFIX}${TREE.same}.${RUNTIME_PR_JOBS}`]) => ({
  workflow: { path: '.github/workflows/test.yml' },
  run: { id: 303, headSha: PR_HEAD, url: 'https://github.com/satoshikawato/gbdraw/actions/runs/303' },
  aggregateJob: { id: 404, name: 'PR / gate', url: 'https://github.com/satoshikawato/gbdraw/actions/runs/303/job/404' },
  records
});
const mergeOutcome = ({ git = {}, evidence = async () => pullRequestRunEvidence() } = {}) => buildImpactPlan({
  configuration: pushConfiguration('dev'),
  token: 'test-token',
  runGitImpl: mergeGit(git),
  verifyWorkflowEvidenceImpl: evidence
});

test('a dev merge whose tree its pull request run tested inherits the jobs that run planned', async () => {
  const calls = [];
  let evidenceArguments;
  const outcome = await mergeOutcome({
    git: { calls },
    evidence: async (args) => {
      evidenceArguments = args;
      return pullRequestRunEvidence();
    }
  });
  assert.deepEqual(calls.slice(1), [
    ['rev-list', '--parents', '-n', '1', SHA.head],
    ['rev-parse', `${SHA.head}^{tree}`]
  ]);
  assert.deepEqual(evidenceArguments, {
    repository: 'satoshikawato/gbdraw',
    workflowPath: '.github/workflows/test.yml',
    expectedEvent: 'pull_request',
    expectedBranch: null,
    expectedHeadSha: PR_HEAD,
    expectedAggregateName: 'PR / gate',
    recordPrefix: `${PR_PLAN_RECORD_PREFIX}${TREE.same}.`,
    token: 'test-token'
  });
  assert.equal(outcome.plan.decision, 'selective');
  assert.equal(outcome.plan.basis, 'IDENTICAL_TREE_WITH_PR_EVIDENCE');
  assert.deepEqual(outcome.plan.requiredJobs, knownJobsFor('dev')
    .filter((job) => !['gallery', 'playwright-functional'].includes(job)));
  assert.equal(outcome.plan.inheritedEvidence.headSha, PR_HEAD);
  assert.equal(outcome.plan.inheritedEvidence.runId, 303);
  assert.equal(outcome.plan.inheritedEvidence.aggregateName, 'PR / gate');
  assert.match(formatPlanSummary(outcome), /Basis: `IDENTICAL_TREE_WITH_PR_EVIDENCE`[\s\S]*Inherited aggregate: \[PR \/ gate\]/);
  assert.throws(() => functionalShardFiles({ plan: outcome.plan, shards: TEST_SHARDS, shard: 1 }),
    { code: 'FUNCTIONAL_NOT_REQUIRED' });
});

test('dev merges without exact-tree pull request evidence run the complete dev tier', async () => {
  const evidenceError = (code) => async () => { throw new PromotionReadinessError(code, `PR evidence: ${code}`); };
  for (const [name, options, code] of [
    ['single-parent push', { git: { parents: [SHA.head, SHA.base] } }, 'NOT_A_PULL_REQUEST_MERGE'],
    ['dev moved before the merge', { git: { parents: [SHA.head, TREE.other, PR_HEAD] } }, 'NOT_A_PULL_REQUEST_MERGE'],
    ['octopus merge', { git: { parents: [SHA.head, SHA.base, PR_HEAD, TREE.other] } }, 'NOT_A_PULL_REQUEST_MERGE'],
    ['unreadable tree', { git: { tree: '' } }, 'NOT_A_PULL_REQUEST_MERGE'],
    ['fork, untested head, or no run', { evidence: evidenceError('NO_MATCHING_RUN') }, 'NO_MATCHING_RUN'],
    ['newest run not green', { evidence: evidenceError('RUN_NOT_SUCCESSFUL') }, 'RUN_NOT_SUCCESSFUL'],
    ['PR / gate not green', { evidence: evidenceError('AGGREGATE_JOB_NOT_SUCCESSFUL') }, 'AGGREGATE_JOB_NOT_SUCCESSFUL'],
    ['rerun started during the check', { evidence: evidenceError('RUN_ATTEMPT_CHANGED') }, 'RUN_ATTEMPT_CHANGED'],
    ['unreadable evidence', { evidence: evidenceError('API_REQUEST_FAILED') }, 'API_REQUEST_FAILED'],
    ['different tested tree', { evidence: async () => pullRequestRunEvidence([]) }, 'TESTED_TREE_NOT_RECORDED'],
    ['records from reruns disagree', { evidence: async () => pullRequestRunEvidence([
      `${PR_PLAN_RECORD_PREFIX}${TREE.same}.gallery`,
      `${PR_PLAN_RECORD_PREFIX}${TREE.same}.${RUNTIME_PR_JOBS}`
    ]) }, 'TESTED_TREE_NOT_RECORDED'],
    ['functional not planned', { evidence: async () => pullRequestRunEvidence([
      `${PR_PLAN_RECORD_PREFIX}${TREE.same}.web-change-budget.gallery.playwright-functional-extra`
    ]) }, 'PULL_REQUEST_JOBS_NOT_PLANNED']
  ]) {
    const outcome = await mergeOutcome(options);
    assert.equal(outcome.plan.decision, 'full', name);
    assert.equal(outcome.plan.basis, 'FULL_CHANGE', name);
    assert.equal(outcome.plan.inheritedEvidence, null, name);
    assert.deepEqual(outcome.plan.requiredJobs, knownJobsFor('dev'), name);
    assert.equal(outcome.evidenceFailure.code, code, name);
    assert.match(formatPlanSummary(outcome), new RegExp(`Full fallback: \`${code}\``), name);
  }
  await assert.rejects(mergeOutcome({ evidence: async () => { throw new TypeError('bug'); } }), TypeError);
});

test('control-plane merges, Gallery pushes, and pull requests never read pull request evidence', async () => {
  for (const [profile, diff] of [
    ['dev', ['M', 'gbdraw/web/js/app.js', 'M', '.github/workflows/test.yml']],
    ['dev', ['M', 'tools/ci-impact.mjs']],
    ['gallery', ['M', 'gbdraw/web/js/app.js']],
    ['pr', ['M', 'gbdraw/web/js/app.js']]
  ]) {
    const calls = [];
    let evidenceCalls = 0;
    const outcome = await buildImpactPlan({
      configuration: profile === 'pr' ? configuration() : pushConfiguration(profile),
      token: 'test-token',
      runGitImpl: mergeGit({ diff, calls }),
      verifyWorkflowEvidenceImpl: async () => { evidenceCalls += 1; return successfulEvidence(); }
    });
    assert.equal(calls.some((args) => args[0] === 'rev-list'), false, `${profile} ${diff}`);
    assert.equal(outcome.plan.basis === 'IDENTICAL_TREE_WITH_PR_EVIDENCE', false, `${profile} ${diff}`);
    if (profile !== 'pr') assert.equal(evidenceCalls, 0, `${profile} ${diff}`);
  }
});

test('pull request runs record the tested tree and planned jobs under the planner prefix', () => {
  const workflow = readTestsWorkflow();
  const planner = workflow.slice(workflow.indexOf('  ci-impact:\n'), workflow.indexOf('  web-change-budget:\n'));
  assert.match(planner, /tree="\$\(git rev-parse "\$\{GITHUB_SHA\}\^\{tree\}"\)"/);
  assert.ok(planner.includes(`echo "name=${PR_PLAN_RECORD_PREFIX}\${tree}\${jobs}" >> "$GITHUB_OUTPUT"`));
  assert.ok(planner.includes('process.stdout.write(`.${job}`)'));
  assert.ok(planner.includes('name: ${{ steps.pr_record.outputs.name }}\n'));
  assert.match(planner, /overwrite: true/);
  assert.equal((planner.match(/if: github\.event_name == 'pull_request'\n/g) || []).length, 5);
});

test('the Gallery Session projection runs in one job that Gallery-input pull requests and dev both require', async () => {
  // #2385 changed the Gallery Sessions and merged without their projection, which only a
  // dev-only job ran; dev turned red. The job that projects them must be one that a pull
  // request changing the Sessions (their manifest, or the Gallery files) runs too.
  const workflow = readTestsWorkflow();
  const jobIds = [...workflow.slice(workflow.indexOf('\njobs:\n')).matchAll(/\n  ([a-z0-9-]+):\n/g)]
    .map(([, id]) => id);
  const holders = jobIds.filter((id) => {
    const source = workflowJobOf(workflow, id);
    return source.includes('tests/web/session-request.test.mjs --project-session')
      && source.includes('gbdraw/web/gallery/sessions/');
  });
  assert.equal(holders.length, 1, `one job projects the Gallery Sessions: ${holders.join(', ')}`);
  const [holder] = holders;
  for (const path of ['gbdraw/web/gallery/artifact-manifest.json', 'gbdraw/web/gallery/files/example.gb']) {
    const outcome = await buildImpactPlan({
      configuration: configuration(),
      token: 'test-token',
      runGitImpl: () => gitResult('M', path),
      verifyWorkflowEvidenceImpl: async () => successfulEvidence()
    });
    assert.equal(outcome.plan.impact, 'gallery', path);
    assert.ok(outcome.plan.requiredJobs.includes(holder), `the PR plan for ${path} must require ${holder}`);
  }
  const devPush = await leafOutcome('dev', { diff: ['M', 'gbdraw/web/gallery/artifact-manifest.json'] });
  assert.ok(devPush.plan.requiredJobs.includes(holder), `a dev push of the manifest must require ${holder}`);
  const fullPullRequest = await buildImpactPlan({
    configuration: configuration(),
    token: 'test-token',
    runGitImpl: () => gitResult('M', '.github/workflows/test.yml'),
    verifyWorkflowEvidenceImpl: async () => successfulEvidence()
  });
  assert.ok(fullPullRequest.plan.requiredJobs.includes(holder), `the full PR tier must require ${holder}`);
  const fullDev = await leafOutcome('dev', { diff: ['M', 'gbdraw/web/js/app.js'] });
  assert.ok(fullDev.plan.requiredJobs.includes(holder), `the full dev tier must require ${holder}`);

  const source = workflowJobOf(workflow, holder);
  const step = (name) => source.match(
    new RegExp(`\\n      - name: ${name}\\n[\\s\\S]*?(?=\\n      - |\\n\\s*$|$)`)
  )?.[0] || '';
  const projection = step('Project the Gallery Sessions');
  const node = step('Set up Node.js');
  // Every Session, on every event the job runs, and a glob that matches nothing fails.
  assert.ok(projection, `${holder}: a step named "Project the Gallery Sessions"`);
  assert.match(projection, /gbdraw\/web\/gallery\/sessions\/\*\.gbdraw\b/);
  assert.match(projection, /shopt -s nullglob/);
  assert.match(projection, /exit 1/);
  assert.match(projection, /\n {8}timeout-minutes: \d+\n/);
  assert.ok(node, `${holder}: a step named "Set up Node.js"`);
  for (const [name, text] of [['projection', projection], ['Node.js', node]]) {
    assert.doesNotMatch(text, /\n {8}if:/, `${holder}: the ${name} step runs on every event`);
  }
  assert.ok(source.indexOf('uses: ./.github/actions/test-data-cache') < source.indexOf(projection), holder);
  assert.ok(source.indexOf(node) < source.indexOf(projection), holder);
});

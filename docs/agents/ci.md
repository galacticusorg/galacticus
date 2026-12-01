# Continuous integration and pull requests

*Read this before diagnosing a CI failure, judging a PR's checks, or editing a workflow.* It covers how the GitHub
Actions pipeline behaves and the ways it misleads. These entries record traps found in practice; each names when it was
last verified, so check that a named file, flag or command still exists before relying on it.

## CI "unrecognized parameter" warnings: where they show, and how to find them all
*Added 2026-11-11; verified 2026-11-11*

`testModel.yml` writes these warnings only to the job **summary**, which no GitHub API returns. A job log
(`gh api --allow-escape-sequences repos/.../actions/jobs/<id>/logs`; without the flag `gh` refuses the output) holds the
tee'd `test.log`, but not the `galacticus.log` files of models a test script launches itself, so scanning every log of a
run misses those. Before PR #1773 (2026-11-10), `parameterValidate.py` also skipped files with a `<parameterGrid>` root; it
now validates them, including `parameterLevel`.

**Why:** a log scan of all 503 jobs found none of the 50 warnings visible in one job summary.

**How to apply:** combine a log scan with the validator, run over every `<parameters>` block (regressions, grids, and XML
embedded in test scripts), and confirm with a run on a current binary.

## A stacked PR's MERGED label does not mean it reached master
*Added 2026-09-17; verified 2026-11-05*

A PR stacked on another targets its *base branch*, not master. If the base merges upward first, merging the stacked PR
puts its commits on a branch that master has already taken, so GitHub shows MERGED while master has nothing. On 2026-09-17
this stranded four of the seven dust PRs (#1489, #1491, #1493, #1497): #1487 merged at 15:04:30 and #1489 merged into
#1487's branch at 15:04:32, two seconds too late. Merging the stacked PR *first* does not protect it either: master uses a
merge queue, which merges the head the base PR had when it was queued. On 2026-10-22 #1643 merged into #1641's branch at
15:35:49, #1641 reached master at 15:36:09 with its older head (`cd6236e794`), and #1643's three commits were stranded.
**Prefer unstacked PRs.**

A stacked PR also gets no PR-Checks (spell check, test markers, formatting, ...): `prChecks.yml` fires only for PRs whose
base is `master`, and its event types omit `edited`, so retargeting to master doesn't start it either. Only CI/CD runs. So
#1742 reached master, and #1745 sat green, without it (2026-11-05). After retargeting, close and reopen the PR to run it.

**Why:** the whole stack was reported as merged and the work looked done; master had none of it. Recovery needed a further
PR (#1515) from the one branch that still held every commit.

**How to apply:** after a stack merges, verify on master, not on labels: `git merge-base --is-ancestor <commit> origin/master`
for one commit per PR, and check that a file each PR added exists. To find a branch holding the remainder, test candidate
heads the same way, and tell the maintainer. A recovery PR must be merged with a merge commit when any commit in it carries a
parameter-migration hash.

## A Milky Way benchmark "Performance Alert" on a PR is usually noise
*Added 2026-10-30; verified 2026-10-30*

`github-action-benchmark` posts a review comment when a PR's milkyWay wall time exceeds the previous *single* recorded
result by 1.40. That series is bimodal and flips between a ~40 s and a ~61 s state from one master commit to the next, so
the alert fires on unrelated PRs. Measured over the 128 recorded runs: median 63.3 s, min 22.8, max 94.5, between-commit
stdev 17.2 s, while each commit's own `range` is at most 1.6 s (median 0.111) - a given binary is reproducible, different
binaries land in different states. **19 of 127 commit-to-commit steps (15%) would trip the 1.40 threshold**, 9 slower and
10 faster.

The cause was diagnosed during the investigation of an apparent slowdown blamed on `cf4a1d0cf0` (PR #1625): the cost is
dominated by chance bursts of tiny ODE steps limited by `disk:standard:massGas`, and which build gets them turns on tiny
floating-point perturbations - that commit added an *always-zero* meta-property and moved the benchmark as much. The
root-cause fix `146103d19c` (`fractionMassImplausibleNegligible`) reached master 2026-10-22 and reduced the severity but
not the bimodality.

**Why:** it reads as a 1.5x regression caused by the PR, and invites hunting for a cost that is not there; on PR #1708 the
flagged 60.5 s was at the 45th percentile of the history, below the median, while the 40.0 s baseline was at the 12th.

**How to apply:** before investigating, get the history and place both numbers in it -
`gh api repos/galacticusorg/galacticus/contents/dev/bench/milkyWayModel/data.js?ref=gh-pages --jq .download_url`, then
parse `window.BENCHMARK_DATA`. Also check `git diff --name-status <base>..HEAD -- source/`: a PR which only *adds* files
changes no executed code path, and can move this benchmark only by perturbing the trajectory.

## A lost CI runner looks exactly like a test failure
*Added 2026-09-18; verified 2026-09-18*

A GitHub hosted runner which dies mid-job marks the job `failure`, with the annotation "The hosted runner lost
communication with the server". There is no test output to read, and the log blob is unfetchable while the run is still in
progress, so it presents as an unexplained failure in one test.

**Three signatures distinguish it from a real failure**, and all are visible without the log:
- **Duration.** Compare against the same job on an earlier run (`gh api .../actions/jobs/<id>` gives
  `startedAt`/`completedAt`). A numerical failure takes as long as a pass. On 2026-09-18 a job which normally ran 7 minutes
  took 47 and then "failed".
- **Step states.** `gh api repos/galacticusorg/galacticus/actions/jobs/<id> -q '.steps[]|...'`. If the job concluded
  `failure` but its steps are still `running`, it was killed mid-step. A test which really failed leaves `Run test` as
  `success`, because these tests exit 0 and report in their output.
- **Local reproduction.** The model simply runs and passes.

**Why:** a cross-PR comparison (passes on other PRs, fails on this one) and a before/after comparison on the same branch
both look like strong evidence that the change caused it. Neither can separate "our change" from "a bad runner that day";
on 2026-09-18 that reasoning wrongly blamed the change.

**How to apply:** check duration and step states *before* attributing a single-job CI failure to the change under test,
and prefer a re-run to a day of investigation. Re-running needs the run to be complete first - `gh run rerun <id> --failed`
refuses while it is still in progress.

## CI/CD runs in tiers: a green PR has not run the full suite, and only fully tested content reaches master
*Added 2026-11-27; verified 2026-11-29 (the `pr` tier ran for PR #1876 in run 46069455568; rollup #1905, of 26 PRs chosen by their `ci:rollup` labels and built by `buildRollup.py`, ran the `full` tier in run 46232590496, passed the merge queue, and was deployed by run 46285839399; the effect of `ci:rollup` on the tier of a PR had not yet been checked on GitHub)*

Since PR #1870 the first job of every `cicd.yml` run, `Plan`, gives the run a *tier* from the files changed, using the
tables in `scripts/build/ciPlan.py`, and every other job runs only if the plan lists it. A PR that changes `source/**` gets
the `pr` tier: the two default Linux builds, the quick unit tests, and the model tests that take a few minutes. It does
**not** run the other build configurations, macOS, MPI, validations, benchmarks, profiles, or about 30 slow tests. A PR
that changes the build system, a workflow, `constraints/**` or `tutorials/**` gets the `full` tier, as does one labeled
`ci:full`. The exception is a change to `cicd.yml` that only adds tests to its jobs (or removes them): the PR stays in the
`pr` tier and also runs the tests it adds, in whichever job they were added to. Of the last 60 merges that touched
`cicd.yml` before this was written, 47 were of that kind. A PR that changes nothing which can affect the build or the tests
(documentation, mostly) gets `skip`. The job summary of `Plan` says which tier was chosen and why. `CI-Gate` is the one
required check, and reports for every run.

The merge queue runs nothing (it allows a check at most 360 minutes; the full suite took 6.7 h and 15 h in runs
45859684041 and 45696160577, and costs about 95 runner-hours). A full run that passes records the *content* it tested, as
an artifact `ci-full-passed-<key>`, where the key is a digest of every file that the path rules in `ciPlan.py` do not ignore
(`scripts/build/ciPlan.py key` prints it). A merge group is admitted only if its key has a record; otherwise its `Plan`
job fails and the PR is removed from the queue. So a PR that affects the build or tests lands in one of two ways: it
carries `ci:full` itself, or it is merged into a *rollup* branch (cut from master, with each PR's branch merged in by a
merge commit) whose PR carries `ci:full`. The label is read when a run starts, so it must be on the PR before the push
that should use it. If anything that affects the build or tests reaches master after the full run began, the key no longer
matches: merge master in and run again. A docs-only PR needs no full run, and does not invalidate anyone's record.

**Why:** "CI is green" used to mean the whole suite had passed. On a `pr`-tier run it now means a subset passed, and a
change that breaks only an MPI test, a validation or a slow test is found later, on the rollup, where it is harder to
attribute. A test added to the source but to no job is never run at all. And a full run is expensive enough that starting
one by accident (a label, a rollup, or a push to a PR that has one) matters.

**How to apply:**

- *Before opening a PR, find its tier:* from the branch, with master fetched,
  ```bash
  git diff --name-only --no-renames -z origin/master...HEAD > /tmp/changedFiles
  git show origin/master:.github/workflows/cicd.yml > /tmp/baseWorkflow.yml
  python3 scripts/build/ciPlan.py plan --event pull_request --changed-files /tmp/changedFiles --base-workflow /tmp/baseWorkflow.yml | head -1
  ```
  If it prints `tier=full` (the code generator, the build system, a workflow, `constraints/**` or `tutorials/**` was
  changed), every push to the PR runs the full suite, unless the PR carries the `ci:rollup` label: it then runs the whole
  `pr` tier instead, and its full suite is left to the rollup. Labels are read when a run starts, and adding one starts no
  run, so open such a PR as a **draft** (which runs nothing), add `ci:rollup`, and then mark it ready for review; tell the
  user that it is waiting for a rollup. Do not open it ready for review without the label: PR #1875 started a full run
  that way, which was canceled. A `pr`-tier PR can be opened as usual: one for a change to `source/**` took 14
  runner-hours and 1 h 42 min (run 46069455568).
- *`ci:rollup` means "ready to land: include this PR in the next rollup".* Add it to your own PR when its checks are green
  and the user has said it is ready, not before. It never goes on the rollup's own PR (which carries `ci:full`, and which
  the label would stop from running the full suite if `ci:full` were missing), and a PR carrying it cannot be queued by
  itself: no run of it makes a record.
- *Reading a PR's checks:* look at the tier in the `Plan` summary before saying what a green PR proves. If the change
  plausibly affects something the `pr` tier skips (MPI, macOS, a validation, a deferred test), say so, and run that test
  locally where you can.
- *Adding a unit test program:* add its executable to the `Codes-Quick` list in `cicd.yml`. If it takes several minutes,
  add it to the `Codes` matrix instead, with a step in `Build-Executable-Linux-Non-Static` uploading it as
  `test-exec-<executable>`.
- *Adding a test script or regression:* add it to the matrix of the job that fits (`Miscellaneous`, `Regressions`,
  `Methods`, ...). It then runs on PRs. If it takes more than about five minutes, also list it in `PR_DEFERRED_ENTRIES` in
  `ciPlan.py`, which leaves it to the full suite. That list does not keep a test off the PR which adds it: a test which a
  PR adds to the workflow always runs on that PR (see `plan()` in `ciPlan.py`), on a 4-core `ubuntu-latest` runner, in a
  job stopped after 360 minutes (`Miscellaneous`; 180 by default in `testModel.yml`), and with no dynamic data cache unless
  its job sets `cacheData` (`Miscellaneous` does not). So time a new slow test on 4 threads with a cold cache before
  pushing it. PR #1910's CAMB/AxionCAMB/CLASS comparison took 2 h on 64 cores but was stopped at 6 h in CI (run
  46469102656); its transfer functions were sampled at 100 points per decade out to k ~ 10⁴/Mpc, and at 20 it takes about
  65 min on 4 threads.
- *Adding a job:* make it need `Plan`, give it the same `if:` as its neighbors with its own name, and add it to the
  `needs` of `CI-Gate`. It runs only in the full tier unless you add it to a group in `PR_GROUPS`.
- *Adding a file at a new kind of path:* give it a rule in `PATH_RULES`. A file matching no rule selects the full suite
  (safe, but about 95 runner-hours a push), and `test_every_file_in_the_repository_has_a_rule` fails until it has one. Use
  `IGNORE` only for what cannot affect the build or the tests: an ignored file is left out of the key, so a change to it is
  never tested.
- *Keep a test's addition to `cicd.yml` free of other edits to that file.* Adding entries to the test lists keeps the PR
  in the `pr` tier; any other difference from master's `cicd.yml` in the same PR (a changed step, a new job, a renamed
  parameter) sends every push of it to the full suite. Put such changes in a PR of their own.
- After any of these, run `python -m pytest scripts/build/tests/test_ciPlan.py`: it checks the wiring, that every built
  test program is run by exactly one job, and that every test a job names matches a path rule.
- *Rollups and `ci:full`:* do not add the label, build a rollup, or push to a PR whose full run is in progress or has
  passed and is waiting to be queued, unless the user asked: each starts (or restarts) a run of about 95 runner-hours. (A
  push that changes only ignored files, after the full run has passed, runs nothing: the content already has a record.) When
  asked for a rollup, branch from current master, merge the branch of each PR labeled `ci:rollup` (or of those the user
  names) with `git merge --no-ff` (never squash or rebase: migrations are keyed to commit hashes), and open its PR so
  that its first run is the full suite: as a draft, then add `ci:full`, then mark it ready (a rollup which itself changes a
  full-tier file, as #1877 did, runs the full suite without the label). Run the whole-repository `python -m pytest` on the
  merged tree first, and compile it where you can: PRs which merge without conflict can still fail to build together.
  Merging the rollup marks the PRs it contains as merged; verify on master as for a stack (see "A stacked PR's MERGED
  label does not mean it reached master"). `maintenance/buildRollup.py` in `galacticusDevTools` does all of this, if that
  repository is at hand: `list` and `build` push nothing, `open` starts the run (and asks first), and `verify` makes the
  check after the merge. Where `gh pr ready` is not allowed (a cloud session, say), `open` leaves the rollup's PR a draft
  labeled `ci:full`: mark it ready by other means, as that is what starts the run.
- *A conflict between two PRs of a rollup:* resolve a textual one in the rollup, not in the PRs. But where the resolution
  needs a compile to be trusted (one PR removed something which the other still uses, as #1896 and #1900 did in
  `Chandrasekhar1943.F90`), leave the later PR out (`buildRollup.py --exclude <PR>`), and have its own branch merge master
  once the rollup has landed, so that its own `pr`-tier run builds the resolution. A wrong resolution fails the full run
  for every PR in the rollup.
- *A job which fails in a rollup's full run:* do not push while the run is in progress: a push cancels it, and with it
  the results of every other job. Let it finish, so that one run shows every failure. If the cause is then shown not to
  be the content (a timeout, a lost runner, noise in a statistical test), re-run the failed jobs, once: `CI-Gate` runs
  again with them and, if they pass, makes the record without a second full run (run 46232590496, second attempt). If
  the content is at fault, fix the PR responsible on its own branch, or leave it out, and build the rollup again: that is
  a second full run, as is any change to what the rollup contains.
- *PRs from forks:* a fork's run cannot make a record (it runs the fork's copy of the workflow), so `ci:full` on a fork PR
  spends a full run that the queue will not accept. To land one, merge its branch into a rollup branch in this repository.
- *A merge group that is refused:* read the `Plan` job's message. "No run of the full suite has passed" is not a flake:
  do not re-queue it; compare the key it names with `ciPlan.py key` on the PR merged into current master. "Could not be
  looked for" is a GitHub API error: re-queue the PR.
- *Skipped tests in a PR's checks* are the slow tests left to the full suite, not tests that ran. GitHub reports a matrix
  of tests of which some were skipped as having succeeded (30 were in run 46069455568, whose gate passed).
- A full run triggered by Dependabot has no secrets, so the tests that need them (IRATE validation) are skipped, yet its
  record is accepted.

## `Model-Integration` is a statistical test: a failure may be a real shift, and a pass on re-run does not show there is none
*Added 2026-11-30; verified 2026-11-29*

`testSuite/test-model-integration.py` (the `Model-Integration` job, one instance for each of the `default` and `beta`
models) runs a model with a random seed, and counts how many of 40 binned statistics (the halo, stellar and ISM gas mass
functions, and median disk sizes) fall outside the 1st to 99th percentile band of a reference made from 1000 realizations
(`testSuite/data/model-integration/`, with the settings and the command to repeat it in `calibrationSettings_*.json`). It
warns at four and fails at five: five or more should happen in about 0.1% of runs of an unchanged model. In the full run of
rollup #1905 (run 46232590496) the `default` model failed with exactly five, three of them in the ISM gas mass function.
The rollup contained fixes to the physics which that model uses: #1890 (`krumholz2009` star formation), #1885 (the
`standard` black hole accretion rate) and #1903 (`parkinsonColeHelly` branching). The job passed when re-run, with another
seed. Which of the two it was, a shift or noise, was not established.

**Why:** the test fails when the model's results move, which is what a fix to its physics is meant to do, so the failure
is as likely to be news as noise. Re-running it until it passes lands a reference which no longer describes the model, and
the test then fails at random in later full runs, each of about 95 runner-hours, for PRs which have nothing to do with it.

**How to apply:** when it fails, look for PRs in the run which change a class named in `test-model-integration-<model>.xml`.
If there are any, recalibrate from the same tree on a cluster (the `repeatWith` command of the settings file, run from
`testSuite/`), and compare the new bands with the old ones. If they moved, commit the new references with the change which
moved them (in a rollup, to the rollup: it is a change of content, and so a second full run). Only if they did not move is
the failure noise, and a single re-run of the job in order. Say which it was when you report the failure.

## Two jobs of the full suite run close to the six-hour limit
*Added 2026-11-30; verified 2026-11-29*

A job is canceled at 360 minutes (`timeoutMinutes: 360` for the jobs concerned in `cicd.yml`, which is also the most that
GitHub allows a hosted runner). Two tests have come close, with nothing wrong with the code. The COZMIC WDM 6 keV
validation at resolution X8 (`Validate-Dark-Matter-Only-Subhalos-COZMICWDM (WDM6keV, X8)`) took between 182 and 347 minutes
in the sixteen full runs up to 2026-11-28 which were looked at, and 300 or more in nine of them; the 10 keV one took
between 151 and about 300.
`test-constraint-deterministic-spins.py` (in `Miscellaneous`) usually takes 180 to 210 minutes, but took 305 in run
46060286046, at a steady rate of progress throughout: a slow runner, as far as could be told.

**Why:** a job canceled at the limit fails `CI-Gate`, so the full run, of about 95 runner-hours, makes no record. It
looks like a hang, or like a slowdown caused by the change under test.

**How to apply:** compare the job's duration with its history before blaming the change: its log shows whether it was
still progressing (trees finishing at a steady rate) when it was canceled. If it was, it is a timeout: once the run has
finished, re-run the failed job, once, and the gate with it (see "A job which fails in a rollup's full run" above). A
change which makes either test slower will push it over the limit, so say so in the PR. The lasting fix is to make these
tests shorter, or to split them, rather than this entry.

## Master's CI/CD runs are almost always cancelled, by design
*Added 2026-09-17; verified 2026-11-27*

`cicd.yml` sets `concurrency: {group: cicd-${{ github.ref }}, cancel-in-progress: true}`, on master as well as on PR
branches. On master this means each merge cancels the run validating the previous one, and merges arrive faster than the
suite completes (five landed inside one minute on 2026-09-17). Of 30 consecutive master CI/CD runs checked then, **27 were
cancelled and 2 succeeded**. This is deliberate, maintainer-confirmed behavior (2026-11-23): changes are validated before
they reach master (since PR #1870, by a full-suite run of the same content; see the entry above), and a master run only
rebuilds and publishes, so a cancelled one loses nothing but the deployment of a commit that has already been superseded.

**Why:** it looks as though master is verified after each merge, or as though cancelled runs signal a problem. Neither is
so, and waiting for a post-merge run can burn hours for nothing: a 12-hour watch on 2026-09-17 never saw one finish.

**How to apply:** judge a change by its *PR* checks; do not wait on a master run. If asked to confirm master is green after
a merge, explain this rather than watching. Do not propose changing the concurrency setting.

## galacticusorg Actions jobs can queue for hours
*Added 2026-09-15; verified 2026-09-15*

GitHub Actions runners are shared across the galacticusorg organization. When many Galacticus PRs have CI running, jobs in
other repos (e.g. the dendros release's "Publish to PyPI") can sit in `queued` for over an hour, even after environment
approval and with githubstatus.com green.

**Why:** on 2026-09-15 a queued dendros publish job looked stuck, and a cancel and re-run was nearly proposed; it was just
waiting its turn.

**How to apply:** don't treat a long `queued` state as stuck, and don't propose cancelling or re-running it. Poll with a
long, lightweight background watcher (curl every 60 s, hours of timeout).

## GitHub Actions caches: exclusions, scope and eviction
*Added 2026-10-13; verified 2026-10-13*

- **`!` exclusions in `actions/cache` paths only filter what the include patterns resolve to.** It resolves with
  `implicitDescendants: false` (`cacheUtils.resolvePaths` in actions/toolkit) and archives each resolved path whole, so
  `path: dir` plus `!dir/big*` caches everything. Use `dir/*` plus `!dir/big*`. A 3.2 GB "slim" cache proved it.
- **Scope:** an entry is readable only from the branch (or PR merge ref) that saved it, and from the default branch's.
  Galacticus master's CI is nearly always cancelled (see above), so there are almost no master-scoped caches to share;
  every `testModel.yml` cache is PR-scoped.
- **Eviction:** the galacticusorg/galacticus 10 GB budget is usually full of 2-3 GB PR caches, and least-recently-used
  eviction removed new entries within hours (2026-10-12/13).

**Why:** a cache designed to carry tables between weekly PGO runs saved 3 GB entries that were evicted before any later run
could use them.

**How to apply:** list a directory's entries when excluding; check entry sizes with `gh cache list` and usage with
`gh api repos/<repo>/actions/cache/usage`; don't count on a cache surviving across a weekly schedule. Use an artifact if
data must persist.

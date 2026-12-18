# Committing, migrating parameters, and pushing

*Read this before committing, updating a branch from master, changing a parameter, or pushing.* The short
rules are in the root `AGENTS.md`; this file has the detail and the evidence behind them. These entries
record traps found in practice; each names when it was last verified, so check that a named file, flag or
command still exists before relying on it.

## Merge master in; never rebase a branch carrying a migrations entry
*Added 2026-09-16; verified 2026-10-30*

`scripts/aux/migrations.xml` registers each migration against a **commit hash**, and `parametersMigrate.py`
matches it by exact hash against the ancestry of the parameter file's last-modified revision. Rebasing
rewrites that hash, so the entry becomes unreachable and the migration silently never fires: no error, no
warning.

The same applies to the `lastModified` stamps a migration writes: they record HEAD at run time, so amending
or rebasing that commit afterwards orphans every stamp (712 files in one checkout, 2026-10-14). Finish all
history edits *before* migrating, then check with `scripts/aux/auditRevisions.py --check` (it scans tracked
files only).

When master and the branch have both bulk-migrated, every bundled file conflicts on its stamp (716 files,
2026-10-19). Resolve by keeping *both* sides' content and either stamp. Do not re-run the migration instead:
`git rev-list --ancestry-path` never reaches a migration on the other side of the merge, so its element
would silently be lost.

A **new** parameter file added on a branch has the same blind spot (2026-10-27, PR #1690): its stamp is not
a descendant of migrations that master gains from other branches, so after updating from master
`parametersMigrate.py` applies nothing. The model then runs with an "unrecognized parameter" warning, and
the CI Test-Preprocessor validation fails. Re-migrate each new file with
`--lastModifiedRevision <earliest new migration>^ --validate no` (the structural check rejects most test
files for unrelated reasons), and grep run logs for `unrecognized parameter`, not just for failure markers.

**Why:** "update the branch against master" ordinarily means rebase, and here that would quietly disable a
migration.

**How to apply:** merge `origin/master` *into* the branch. This matches how the project takes PRs anyway
(merge commits), so branch hashes survive into master. Git's default merge message fails the `commit-msg`
hook, which enforces Conventional Commits, so give the merge a message such as
`chore(merge): bring master into <branch>`. Do not use `--no-verify`. Afterwards, check the hash is still
reachable with `git merge-base --is-ancestor <hash> HEAD`, and re-run a migration to confirm it fires.

## A parameter change needs a two-commit migration
*Added 2026-09-21; verified 2026-12-11*

`scripts/aux/migrations.xml` keys each entry to the hash of the commit that changed the parameters, so that
entry can only go in a *follow-up* commit. If you use the optional Claude review hook, it blocks the first
commit for the unregistered migration: override that one commit with `SKIP_CLAUDE=1` (master's
`d8a194faa0`/`8cd8171137` follow the same pattern), and make the second with hooks active.

Parameters *renamed or removed* by a migration must also be excepted in the test fixtures. CI's
Test-Preprocessor job runs `scripts/build/parameterValidate.py` with
`--exceptions testSuite/parameterValidationExceptions.json`, which otherwise rejects the old name wherever a
deliberately outdated fixture carries it: `testSuite/parameters/parameterMigration.xml`, `strictOutdated.xml`
or `unstrictOutdated.xml` (the bulk migration skips all three). Add one entry per old name and fixture (file,
kind `unknown`, name, reason). PR #2092 (2026-12-10) went red because a rename was excepted in neither
outdated fixture. Run the validator before pushing, as `AGENTS.md`'s "Before you push" shows.

**Why:** the hook rejection looks like a fault in the commit, and the CI failure appears in a job that does
not name the migration.

**How to apply:** plan two commits whenever a commit renames or removes a parameter.

## Never write a full commit hash by hand
*Added 2026-10-21; verified 2026-10-23*

Expanding a known 10-character prefix to 40 characters invents the rest of the hash. This applies wherever
a full hash is written: `<lastModified revision="...">` stamps, `<migration commit="...">` entries in
`scripts/aux/migrations.xml`, and test parameter files. The CI *Validate-Revisions* job
(`scripts/aux/auditRevisions.py --check`) fails on a stamp that is not a real ancestor commit, but no local
hook catches it. A bad `migrations.xml` hash raises no error at all: the migration just never fires.

**Why:** PR #1658 went red for exactly this (2026-10-21). On 2026-10-23 a hand-expanded `56b5f82d59…` in a
test file made `parametersMigrate.py` fail with "Invalid revision range".

**How to apply:** substitute the hash directly, e.g. `revision="$(git rev-parse <base>)"` or
`H=$(git rev-parse HEAD)`, and never retype one. Run `python3 scripts/aux/auditRevisions.py --check` before
pushing a new parameter file. After adding a migration, run it on an old-style file to confirm it fires.

## Bulk migration with `migrateAllParameterFiles.py`
*Added 2026-10-14; verified 2026-10-21*

The tool (in `galacticusDevTools/maintenance/`; see `AGENTS.md`) migrates each file on its own. So a
parameter added to two `parameters/reference/` files that models include together ends up duplicated, with
the warning "multiple copies of parameter ... only the first will be utilized" (fixed for
`subhaloOrbits.xml`/`evolutionGalaxyFormation.xml` in PR #1662, 2026-10-21).

**How to apply:** after a bulk run, start a model that includes both files and grep its log for
`multiple copies`. Validate with `parameterValidate.py` (catalog and exceptions, as in `cicd.yml`) against a
`git stash` baseline, since the regression and constraint files carry pre-existing findings.

## The git hooks are slow
*Added 2026-07-02; verified 2026-12-04*

- `git commit` runs `pre-commit.d/00-galacticus` (static analysis, formatting, spelling, schema checks and
  more) and, if enabled, the optional Claude review hook. A commit can take several minutes.
- The optional Claude review hook sometimes hits its turn limit and prints a JSON error, but still allows
  the commit. That is not a finding.
- `00-galacticus` runs the repository's own `scripts/aux/embeddedAnalyzer.py`, `docBlockAudit.py --check`
  and `convertDocstringsToRST.py --check`, as CI does (since [gitHooks PR #5](https://github.com/galacticusorg/gitHooks/pull/5), 2026-12), so a change to those
  tools takes effect in the hook too. A gitHooks clone older than that has its own copy of the embedded-XML
  check and lacks the other two: update it with `git pull`.

**Why:** a foreground commit can hit an agent's tool timeout and leave changes staged but uncommitted, which
looks like a hook rejection.

**How to apply:** run `git commit` and `git push` in the background, logging to a file, and check
`git log` before retrying.

## Checks CI enforces that the hooks miss
*Added 2026-09-17 to 2026-11-10; verified 2026-12-04*

Each of these passed every local hook and then failed a PR in CI. Since gitHooks PR #5 (2026-12) the hook
catches the first two, but a commit made with an older gitHooks clone, by `git cherry-pick`, or with
`--no-verify` still does not (see the next entry):

- **A new `:cite:` key must be in `docs/Galacticus.bib`.** A key with no entry fails the
  *Validate-Docstrings-RST* job with `unknown citation key: <key>` (2026-09-16). Run `python3 scripts/aux/docBlockAudit.py --check` (it is not executable, so
  `./` fails with "Permission denied"); it audits every source file and the manuals in seconds. Add missing
  entries in alphabetical order by key. Entries are written `@Article{<tab>  key,`, so a hand check with
  `grep "{key,"` gives a false "missing".
- **Every `<methods>` (and similar) directive in a new file needs `docformat="rst"`.**
  *Validate-Docstrings-RST* also runs `scripts/doc/convertDocstringsToRST.py --check source`, which fails
  ("contain old-style (LaTeX) docstrings") on any directive with descriptions but no `docformat="rst"`, e.g.
  a bare `<methods>` block inside a type. `docBlockAudit.py --check` and the "Residual LaTeX" check both
  pass such a file (PR #1776). Copy the new file into an empty `source/`
  directory somewhere temporary and run `python3 scripts/doc/convertDocstringsToRST.py --check` on that
  directory. Without `--check` it rewrites files, so never point it at the checkout.
- **Non-ASCII characters in XML files are rejected, even in comments.** `00-galacticus` fails a commit with
  "XML file has non-ascii character" for any `Å`, `≤` or similar character in a staged `.xml` file, although
  `xmllint` accepts it. Write "Angstroms" and "at most" in parameter-file comments, or check first with
  `grep -nP '[^\x00-\x7F]' file.xml`.
- **Warnings fail CI.** CI fails on unsuppressed compiler warnings that a local build only prints. Grep build
  logs for `Warning:` as well as errors (gfortran quotes names with curly quotes: `‘name’`).

**How to apply:** run the "Before you push" checklist in `AGENTS.md`.

## `git cherry-pick` runs no pre-commit hook
*Added 2026-10-22; verified 2026-10-22*

`git cherry-pick` (like `git am` and a rebase) creates commits without running `pre-commit`, so a cherry-picked commit
has had none of the static-analysis, schema or spelling checks, even in a checkout whose hooks are installed. The same
is true of any checkout whose `.git/hooks` symlink points at a directory that does not exist on that machine: every
commit and push then succeeds silently with no checks at all.

**Why:** a commit that "passed the hooks" was never checked.

**How to apply:** after cherry-picking, or in a checkout where `ls -l .git/hooks/pre-commit` shows a dangling or missing
hook, run the PR checks by hand on the changed files before pushing: `scripts/aux/staticAnalyzer.py`,
`scripts/aux/embeddedAnalyzer.py <file> warnings.md` (with `PYTHONPATH=$(pwd)/python`), `docBlockAudit.py --check`,
`scripts/doc/extractContributors.py --check`, `auditTestMarkers.py --check`, `xmllint --noout` and `py_compile`.

## Never run `pre-commit install` when `.git/hooks` is a symlink to gitHooks
*Added 2026-09-15; verified 2026-09-15*

`CONTRIBUTING.md` installs the hooks by symlinking `.git/hooks` to a clone of
[`gitHooks`](https://github.com/galacticusorg/gitHooks). `pre-commit install` (from the Python `pre-commit` framework)
writes its own `pre-commit` script into `.git/hooks`, which here means *into the gitHooks clone*, replacing the shared
dispatcher for every repository linked to it. The same applies to any repository whose hooks come from a git
`init.templateDir` that links to the gitHooks clone.

**How to apply:** in such a repository, run `pre-commit run --all-files` (or run it in CI) instead of installing it.

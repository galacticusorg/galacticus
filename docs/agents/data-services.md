# Astronomy data services

*Read this before fetching from an astronomy archive, catalog or literature service (MAST, Gaia, VizieR, SDSS, ADS, arXiv
and so on), or writing a script that does.* It collects traps found in practice; each names when it was last verified, so
check that a named link, file or command still exists before relying on it.

## Check astro-health before querying an astronomy archive
*Added 2026-12-30; verified 2026-12-30*

[astro-health](https://guillochon.github.io/astro-health/) is a third-party site that tests 136 astronomy services
every 6 hours (MAST, IRSA, Gaia, VizieR, SDSS, DESI, SciX/ADS, arXiv, IllustrisTNG and more). For each it gives the
current status, working mirrors, published rate limits, any notice the service has for AI agents, and how to use it
without overloading it. It also lists which service holds each survey's data.

- **For agents:** <https://guillochon.github.io/astro-health/llms.txt> (plain text: what is down now, the rules for
  every service, then one entry per service).
- **For scripts:** <https://guillochon.github.io/astro-health/health.json>.
- **If `github.io` is blocked** (it was from a Claude Code cloud session on 2026-12-30), read the source files in
  `https://raw.githubusercontent.com/guillochon/astro-health/HEAD/`: `data/sources.toml` (advice, limits, mirrors),
  `data/status.json` (last check), `data/surveys.tsv` (where each survey's data is), and `RULES` in `scripts/build.py`.

**Why:** an agent looping over single-object queries, or retrying a service that is down, can overload a shared
archive and get your address blocked for everyone who shares it. Limits also differ in ways that are easy to miss: on
2026-12-30 the site listed arXiv at one API request every 3 seconds *across all your machines*, and VizieR's main site
as down with mirrors working.

**How to apply:** before the first request to a service, read its entry and the rules for every service. In short:

- One request at a time, at least 1 s apart unless its entry says otherwise. Never use parallel agents, threads or
  array-job tasks against one service: limits apply to all your processes together.
- Ask for many objects in one query (table upload, TAP join), test it small first, and use the cloud (S3) copy or full
  download for bulk data.
- Save every reply to disk and reuse it.
- On HTTP 429 or 503, stop and wait for `Retry-After`, or at least 60 s, doubling each time; give up after 3 tries. If
  a service is down, use a listed mirror or tell the user.
- Use the official API or client (`astroquery`, `pyvo`), not web pages, and do not work around a block.

Status more than a day old is out of date (see the "Last check" time). The checks run from GitHub's servers, so a
service can be reachable for you and not for them, or the reverse. The advice is the site's own summary: where a
service's published terms are stricter, follow those.

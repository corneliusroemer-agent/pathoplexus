# check-organisms

Checks that every organism in `loculus_values/values.yaml` is complete and registered everywhere it has to be.

```bash
uv run scripts/check-organisms/check_organisms.py                 # all organisms, offline, < 1 s
uv run scripts/check-organisms/check_organisms.py zika --online   # one organism, also fetch URLs
uv run scripts/check-organisms/check_organisms.py --checklist     # also print the steps it cannot check
uv run --with pyyaml --with pytest pytest scripts/check-organisms  # tests
```

Exit code 1 on errors (`--strict`: on warnings too).

| Check | Level | Catches |
|---|---|---|
| `organism-key` | error | key not `^[a-z0-9-]+$` |
| `placement` | error | an organism block nested outside `organisms:` |
| `genes` | error | preprocessing `genes:` and `referenceGenomes` genes disagree; a preprocessing reference with no `referenceGenomes` entry |
| `genes` | warning | gene name does not match its reference file name (`Pr` vs `pr.fasta`) |
| `ena` | error | `enaDeposition` reference not in `referenceGenomes`, or without `taxon_id` |
| `ingest` | error | no `taxon_id`; own `configFile` that drops keys of the shared ingest config |
| `host` | error | `hostTaxonId` required but the `host` input is not |
| `lineage` | error | `lineageSystem` with no `lineageSystemDefinitions` entry |
| `nextclade` | warning | Nextclade link-out opens a different dataset than preprocessing uses |
| `image` | error/warning | image missing, hotlinked, or over 100 kB |
| `regression-tests` | error | organism missing from the regression-test Snakefile, or multi-segment but not in its `segments()` |
| `test-accounts` | error | `createTestAccounts: true` left in the base or staging/production values |
| `news` | error | news post without an entry in `newsItems.ts` |
| `consistency` | warning | a field or field key that at least 75% of organisms set, missing on this one |
| `reference-url` (`--online`) | error | a `[[URL:...]]` in `referenceGenomes` that does not return 200 |
| `ncbi-mirror` (`--online`) | error | ingest `taxon_id` not in loculus' `datasets-mirror*.yml` workflows |

Nextclade dataset names and tags, and pipeline-version bookkeeping, are not checked here.

#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = ["pyyaml>=6"]
# ///
"""Check that every organism in loculus_values/values.yaml is complete and consistent.

Each check targets a mistake that has reached review or production when an organism was
added: see README.md for the list. Offline by default; --online also fetches every
reference URL and the loculus NCBI mirror workflows.
"""

from __future__ import annotations

import argparse
import re
import sys
import urllib.error
import urllib.request
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
VALUES = Path("loculus_values/values.yaml")
ENV_VALUES = Path("loculus_values/environment_specific_values")
REGRESSION_SNAKEFILE = Path("data-integrity-tests/regression-testing/Snakefile")
WEBSITE_PUBLIC = Path("monorepo/website/public")
NEWS_DIR = Path("monorepo/website/src/pages/news")
NEWS_ITEMS = Path("monorepo/website/src/data/newsItems.ts")
MIRROR_WORKFLOWS = [
    f"https://raw.githubusercontent.com/loculus-project/loculus/main/.github/workflows/{name}"
    for name in ("datasets-mirror-priority-1.yml", "datasets-mirror-priority-2.yml", "datasets-mirror.yml")
]

ORGANISM_KEY = re.compile(r"^[a-z0-9-]+$")
URL_MACRO = re.compile(r"\[\[URL:([^\]]+)\]\]")
MAX_IMAGE_BYTES = 100_000
# A key that this share of organisms set on a shared field, but this organism omits, is reported.
CONSENSUS_SHARE = 0.75
CONSENSUS_MIN_ORGANISMS = 4

MANUAL_STEPS = """\
Not checked here (do these by hand):
  - Editorial board approval; news post with any EB resolutions; social posts
  - Image licence, and its credit on the FAQ page (monorepo/website/src/pages/about/faq.mdx)
  - Lineage definitions in pathoplexus/silo-lineage-hierarchy-definitions, if clades are hierarchical
  - Example submission files in pathoplexus/dev_example_data
  - Organism list in pathoplexus/notifications
  - Regenerate the deacon index after launch (loculus deacon-index workflow)
  - Log in to the preview as the INSDC ingest user and look at sequences with errors"""


@dataclass(frozen=True)
class Finding:
    level: str  # "error" | "warning"
    organism: str  # "" for repository-wide findings
    check: str
    message: str

    def __str__(self) -> str:
        where = f"{self.organism}: " if self.organism else ""
        return f"{self.level}: [{self.check}] {where}{self.message}"


def load_yaml(path: Path) -> Any:
    with path.open() as f:
        return yaml.safe_load(f)


def as_list(value: Any) -> list:
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


# --- per-organism checks -------------------------------------------------------------------


def check_key(name: str, organism: dict) -> list[Finding]:
    if ORGANISM_KEY.match(name):
        return []
    return [Finding("error", name, "organism-key", "key must match ^[a-z0-9-]+$ (lowercase, used in URLs)")]


def reference_genes(organism: dict) -> dict[tuple[str, str], list[str]]:
    """(segment, reference) -> gene names, from referenceGenomes."""
    result = {}
    for segment in as_list(organism.get("referenceGenomes")):
        for reference in as_list(segment.get("references")):
            result[(segment["name"], reference["name"])] = [g["name"] for g in as_list(reference.get("genes"))]
    return result


def preprocessing_references(organism: dict):
    """Yield (versions, segment, reference-config) for each nextclade reference of each pipeline."""
    for pipeline in as_list(organism.get("preprocessing")):
        config = pipeline.get("configFile") or {}
        for segment in as_list(config.get("segments")):
            for reference in as_list(segment.get("references")):
                yield as_list(pipeline.get("version")), segment.get("name"), reference


def check_genes(name: str, organism: dict) -> list[Finding]:
    findings = []
    declared = reference_genes(organism)
    for versions, segment, reference in preprocessing_references(organism):
        key = (segment, reference.get("name"))
        where = f"preprocessing version {versions} segment {segment} reference {reference.get('name')}"
        if key not in declared:
            findings.append(Finding("error", name, "genes", f"{where} has no matching entry in referenceGenomes"))
            continue
        genes = [str(g) for g in as_list(reference.get("genes"))]
        missing = [g for g in genes if g not in declared[key]]
        extra = [g for g in declared[key] if g not in genes]
        if missing:
            findings.append(
                Finding("error", name, "genes", f"{where} lists genes {missing} that referenceGenomes does not define")
            )
        if extra:
            findings.append(
                Finding("error", name, "genes", f"referenceGenomes defines genes {extra} that {where} does not list")
            )
    for segment in as_list(organism.get("referenceGenomes")):
        for reference in as_list(segment.get("references")):
            for gene in as_list(reference.get("genes")):
                url = URL_MACRO.search(str(gene.get("sequence", "")))
                if url and not Path(url.group(1)).stem.startswith(str(gene["name"])):
                    findings.append(
                        Finding(
                            "warning",
                            name,
                            "genes",
                            f"gene {gene['name']!r} points at {Path(url.group(1)).name}; "
                            "names that differ from the file name are usually a typo",
                        )
                    )
    return findings


def check_ena_references(name: str, organism: dict) -> list[Finding]:
    ena = organism.get("enaDeposition")
    if not ena:
        return [Finding("warning", name, "ena", "no enaDeposition block: sequences will not be deposited to ENA")]
    findings = []
    references = {ref for (_, ref) in reference_genes(organism)}
    for reference, block in ena.items():
        if reference not in references:
            findings.append(
                Finding("error", name, "ena", f"enaDeposition.{reference} is not a reference in referenceGenomes")
            )
        if not ((block or {}).get("configFile") or {}).get("taxon_id"):
            findings.append(Finding("error", name, "ena", f"enaDeposition.{reference} has no configFile.taxon_id"))
    return findings


def check_ingest(name: str, organism: dict, default_ingest: dict) -> list[Finding]:
    ingest = organism.get("ingest")
    if not ingest:
        return []
    config = ingest.get("configFile") or {}
    findings = []
    if not config.get("taxon_id"):
        findings.append(Finding("error", name, "ingest", "ingest.configFile has no taxon_id"))
    lost = sorted(k for k in default_ingest if k not in config)
    if lost:
        findings.append(
            Finding(
                "error",
                name,
                "ingest",
                f"ingest.configFile lacks {lost} from the shared ingest config; "
                "merge it with '<<: *defaultIngestConfigFile' (YAML merge keys do not recurse)",
            )
        )
    return findings


def field_names(organism: dict) -> dict[str, dict]:
    schema = organism.get("schema") or {}
    fields = {}
    for field in as_list(schema.get("metadataAdd")) + as_list(schema.get("extraInputFields")):
        if isinstance(field, dict) and "name" in field:
            fields.setdefault(field["name"], field)
    return fields


def check_host(name: str, organism: dict) -> list[Finding]:
    fields = field_names(organism)
    host_taxon = fields.get("hostTaxonId")
    if host_taxon and host_taxon.get("required") and not (fields.get("host") or {}).get("required"):
        return [
            Finding(
                "error",
                name,
                "host",
                "hostTaxonId is required but the submitter-facing 'host' input is not: "
                "a missing host becomes a processing error instead of a form error",
            )
        ]
    return []


def check_lineage(name: str, organism: dict, lineage_definitions: dict) -> list[Finding]:
    findings = []
    for field_name, field in field_names(organism).items():
        system = field.get("lineageSystem")
        if system and system not in lineage_definitions:
            findings.append(
                Finding("error", name, "lineage", f"{field_name} uses lineageSystem {system!r}, not in lineageSystemDefinitions")
            )
    return findings


def check_nextclade_linkout(name: str, organism: dict) -> list[Finding]:
    datasets = {ref.get("nextclade_dataset_name") for _, _, ref in preprocessing_references(organism)} - {None}
    findings = []
    for link in as_list((organism.get("schema") or {}).get("linkOuts")):
        match = re.search(r"dataset-name=([^&}]+)", str(link.get("url", "")))
        if match and datasets and match.group(1) not in datasets:
            findings.append(
                Finding(
                    "warning",
                    name,
                    "nextclade",
                    f"link-out {link.get('name')!r} opens dataset {match.group(1)!r}, "
                    f"but preprocessing uses {sorted(datasets)}",
                )
            )
    return findings


def check_image(name: str, organism: dict, root: Path) -> list[Finding]:
    image = (organism.get("schema") or {}).get("image")
    if not image:
        return [Finding("warning", name, "image", "schema.image is not set")]
    if image.startswith("http"):
        return [Finding("warning", name, "image", f"image is hotlinked ({image}); host it in {WEBSITE_PUBLIC}/images/organisms")]
    path = root / WEBSITE_PUBLIC / image.lstrip("/")
    if not path.exists():
        return [Finding("error", name, "image", f"{image} does not exist under {WEBSITE_PUBLIC}")]
    size = path.stat().st_size
    if size > MAX_IMAGE_BYTES:
        return [Finding("warning", name, "image", f"{image} is {size // 1000} kB; compress it below {MAX_IMAGE_BYTES // 1000} kB")]
    return []


def check_regression_tests(name: str, organism: dict, snakefile: str | None) -> list[Finding]:
    if snakefile is None:
        return []
    findings = []
    if not re.search(rf'["\']{re.escape(name)}["\']', snakefile):
        findings.append(Finding("error", name, "regression-tests", f"not in the organism list of {REGRESSION_SNAKEFILE}"))
    segments = [s["name"] for s in as_list(organism.get("referenceGenomes"))]
    if segments and segments != ["main"]:
        body = snakefile.split("def segments", 1)[1].split("\ndef ", 1)[0] if "def segments" in snakefile else ""
        if f'"{name}"' not in body and f"'{name}'" not in body:
            findings.append(
                Finding(
                    "error",
                    name,
                    "regression-tests",
                    f"has segments {segments} but segments() in {REGRESSION_SNAKEFILE} would treat it as single-segment",
                )
            )
    return findings


def check_consensus(organisms: dict[str, dict]) -> list[Finding]:
    """Report keys most organisms set on a shared field (or shared fields most organisms have) that one omits."""
    per_organism = {name: field_names(o) for name, o in organisms.items()}
    findings = []
    field_counts = Counter(f for fields in per_organism.values() for f in fields)
    n = len(organisms)
    for field, count in field_counts.items():
        if n >= CONSENSUS_MIN_ORGANISMS and count / n >= CONSENSUS_SHARE:
            for name, fields in per_organism.items():
                if field not in fields:
                    findings.append(
                        Finding("warning", name, "consistency", f"{count} of {n} organisms define field {field!r}; this one does not")
                    )
        holders = [fields[field] for fields in per_organism.values() if field in fields]
        if len(holders) < CONSENSUS_MIN_ORGANISMS:
            continue
        key_counts = Counter(k for h in holders for k in h)
        for key, kc in key_counts.items():
            if kc / len(holders) < CONSENSUS_SHARE or kc == len(holders):
                continue
            for name, fields in per_organism.items():
                if field in fields and key not in fields[field]:
                    findings.append(
                        Finding(
                            "warning",
                            name,
                            "consistency",
                            f"field {field!r} lacks {key!r}, which {kc} of {len(holders)} organisms set on it",
                        )
                    )
    return findings


# --- repository-wide checks ----------------------------------------------------------------


def find_misplaced_organisms(values: dict) -> list[Finding]:
    findings = []
    for key, value in values.items():
        if key in ("organisms", "defaultOrganismConfig", "defaultOrganisms"):
            continue
        stack = [(key, value)]
        while stack:
            path, node = stack.pop()
            if isinstance(node, dict):
                if "referenceGenomes" in node and "schema" in node:
                    findings.append(
                        Finding("error", "", "placement", f"{path} looks like an organism but is not under 'organisms:'")
                    )
                    continue
                stack.extend((f"{path}.{k}", v) for k, v in node.items())
    return findings


def check_test_accounts(root: Path) -> list[Finding]:
    findings = []
    for path in [root / VALUES, *sorted((root / ENV_VALUES).glob("*.yaml"))]:
        if path.name in ("demo.yaml", "main.yaml") or not path.exists():
            continue
        data = load_yaml(path) or {}
        if data.get("createTestAccounts"):
            findings.append(
                Finding("error", "", "test-accounts", f"createTestAccounts is true in {path.relative_to(root)}; revert before merge")
            )
    return findings


def check_news(root: Path) -> list[Finding]:
    news_dir, items = root / NEWS_DIR, root / NEWS_ITEMS
    if not news_dir.is_dir() or not items.exists():
        return []
    slugs = set(re.findall(r"slug:\s*['\"]([^'\"]+)['\"]", items.read_text()))
    return [
        Finding("error", "", "news", f"news post {post.name} has no entry in {NEWS_ITEMS}, so /news does not list it")
        for post in sorted(news_dir.glob("*.mdx"))
        if post.stem not in slugs
    ]


# --- online checks -------------------------------------------------------------------------


def fetch(url: str, method: str = "GET") -> tuple[int, str]:
    request = urllib.request.Request(url, method=method, headers={"User-Agent": "check-organisms"})
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            return response.status, response.read().decode(errors="replace") if method == "GET" else ""
    except urllib.error.HTTPError as e:
        return e.code, ""
    except (urllib.error.URLError, TimeoutError) as e:
        return 0, str(e)


def check_urls(name: str, organism: dict) -> list[Finding]:
    urls = sorted(set(URL_MACRO.findall(yaml.safe_dump(organism.get("referenceGenomes")))))
    findings = []
    for url in urls:
        code, _ = fetch(url, "HEAD")
        if code != 200:
            findings.append(Finding("error", name, "reference-url", f"{url} returned {code or 'no response'}"))
    return findings


def check_ncbi_mirror(organisms: dict[str, dict]) -> list[Finding]:
    text = ""
    for url in MIRROR_WORKFLOWS:
        code, body = fetch(url)
        if code == 200:
            text += body
    if not text:
        return [Finding("warning", "", "ncbi-mirror", "could not fetch the loculus datasets-mirror workflows")]
    mirrored = set(re.findall(r"^\s*-\s*(\d+)", text, re.MULTILINE))
    findings = []
    for name, organism in organisms.items():
        taxon = str(((organism.get("ingest") or {}).get("configFile") or {}).get("taxon_id", ""))
        if taxon and taxon not in mirrored:
            findings.append(
                Finding(
                    "error",
                    name,
                    "ncbi-mirror",
                    f"ingest taxon_id {taxon} is not in loculus .github/workflows/datasets-mirror*.yml, "
                    "so ingest has no NCBI data",
                )
            )
    return findings


# --- driver --------------------------------------------------------------------------------


def run_checks(root: Path, only: list[str] | None = None, online: bool = False) -> list[Finding]:
    values = load_yaml(root / VALUES)
    organisms: dict[str, dict] = values.get("organisms") or {}
    default_ingest = ((values.get("defaultOrganismConfig") or {}).get("ingest") or {}).get("configFile") or {}
    lineage_definitions = values.get("lineageSystemDefinitions") or {}
    snakefile_path = root / REGRESSION_SNAKEFILE
    snakefile = snakefile_path.read_text() if snakefile_path.exists() else None

    findings = find_misplaced_organisms(values) + check_test_accounts(root) + check_news(root)
    for name, organism in organisms.items():
        findings += check_key(name, organism)
        findings += check_genes(name, organism)
        findings += check_ena_references(name, organism)
        findings += check_ingest(name, organism, default_ingest)
        findings += check_host(name, organism)
        findings += check_lineage(name, organism, lineage_definitions)
        findings += check_nextclade_linkout(name, organism)
        findings += check_image(name, organism, root)
        findings += check_regression_tests(name, organism, snakefile)
        if online:
            findings += check_urls(name, organism)
    findings += check_consensus(organisms)
    if online:
        findings += check_ncbi_mirror(organisms)
    if only:
        findings = [f for f in findings if not f.organism or f.organism in only]
    return findings


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("organisms", nargs="*", help="only report on these organisms (default: all)")
    parser.add_argument("--root", type=Path, default=REPO_ROOT, help="repository root (default: this checkout)")
    parser.add_argument("--online", action="store_true", help="also fetch reference URLs and the NCBI mirror list")
    parser.add_argument("--strict", action="store_true", help="exit non-zero on warnings too")
    parser.add_argument("--checklist", action="store_true", help="print the steps this script cannot check")
    args = parser.parse_args(argv)

    findings = run_checks(args.root, args.organisms or None, args.online)
    for finding in sorted(findings, key=lambda f: (f.level != "error", f.organism, f.check)):
        print(finding)
    errors = sum(f.level == "error" for f in findings)
    warnings = len(findings) - errors
    print(f"{errors} error(s), {warnings} warning(s){'' if args.online else ' (offline; --online also checks URLs)'}")
    if args.checklist:
        print(MANUAL_STEPS)
    return 1 if errors or (args.strict and warnings) else 0


if __name__ == "__main__":
    sys.exit(main())

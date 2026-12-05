import copy
from pathlib import Path

import pytest
import yaml

import check_organisms as co

URL = "[[URL:https://example.org/ref/{}.fasta]]"


def organism(**overrides):
    base = {
        "schema": {
            "organismName": "Test Virus",
            "image": "/images/organisms/test.jpg",
            "linkOuts": [{"name": "Nextclade", "url": "https://clades.nextstrain.org/?dataset-name=ds/test"}],
            "extraInputFields": [{"name": "host", "required": True}],
            "metadataAdd": [{"name": "hostTaxonId", "required": True}, {"name": "clade", "order": 5}],
        },
        "preprocessing": [
            {
                "version": [1],
                "configFile": {
                    "segments": [
                        {"name": "main", "references": [{"name": "singleReference", "nextclade_dataset_name": "ds/test", "genes": ["E", "NS1"]}]}
                    ]
                },
            }
        ],
        "ingest": {"configFile": {"taxon_id": 1, "muted_hashes_url": "x"}},
        "enaDeposition": {"singleReference": {"configFile": {"taxon_id": 2}}},
        "referenceGenomes": [
            {
                "name": "main",
                "references": [
                    {
                        "name": "singleReference",
                        "sequence": URL.format("reference"),
                        "genes": [{"name": "E", "sequence": URL.format("E")}, {"name": "NS1", "sequence": URL.format("NS1")}],
                    }
                ],
            }
        ],
    }
    base.update(overrides)
    return base


def make_repo(tmp_path: Path, organisms: dict, top: dict | None = None, snakefile_organisms=None, news=()):
    values = {
        "defaultOrganismConfig": {"ingest": {"configFile": {"muted_hashes_url": "x"}}},
        "lineageSystemDefinitions": {},
        "organisms": organisms,
        **(top or {}),
    }
    (tmp_path / co.VALUES).parent.mkdir(parents=True)
    (tmp_path / co.VALUES).write_text(yaml.safe_dump(values))
    (tmp_path / co.ENV_VALUES).mkdir()
    listed = organisms if snakefile_organisms is None else snakefile_organisms
    (tmp_path / co.REGRESSION_SNAKEFILE).parent.mkdir(parents=True)
    (tmp_path / co.REGRESSION_SNAKEFILE).write_text(
        "organism=[\n" + "".join(f'    "{o}",\n' for o in listed) + "]\n\ndef segments(w):\n    return ['main']\n"
    )
    images = tmp_path / co.WEBSITE_PUBLIC / "images/organisms"
    images.mkdir(parents=True)
    (images / "test.jpg").write_bytes(b"x" * 1000)
    (tmp_path / co.NEWS_DIR).mkdir(parents=True)
    (tmp_path / co.NEWS_ITEMS).parent.mkdir(parents=True)
    (tmp_path / co.NEWS_ITEMS).write_text("".join(f"{{ slug: '{s}' }},\n" for s, listed in news if listed))
    for slug, _ in news:
        (tmp_path / co.NEWS_DIR / f"{slug}.mdx").write_text("post")
    return tmp_path


def checks(findings, level="error"):
    return sorted({f.check for f in findings if f.level == level})


def test_clean_organism_passes(tmp_path):
    root = make_repo(tmp_path, {"test": organism()}, news=[("2026-01-01-post", True)])
    assert co.run_checks(root) == []


def test_capitalised_key(tmp_path):
    root = make_repo(tmp_path, {"Test": organism()})
    assert "organism-key" in checks(co.run_checks(root))


def test_organism_outside_organisms_block(tmp_path):
    root = make_repo(tmp_path, {"test": organism()}, top={"resources": {"zika": organism()}})
    assert "placement" in checks(co.run_checks(root))


def test_gene_lists_disagree(tmp_path):
    o = organism()
    o["preprocessing"][0]["configFile"]["segments"][0]["references"][0]["genes"] = ["E", "NS1", "NS2"]
    root = make_repo(tmp_path, {"test": o})
    assert "genes" in checks(co.run_checks(root))


def test_gene_name_differs_from_file_name(tmp_path):
    o = organism()
    ref = o["referenceGenomes"][0]["references"][0]
    ref["genes"][0] = {"name": "E", "sequence": URL.format("e")}
    root = make_repo(tmp_path, {"test": o})
    assert "genes" in checks(co.run_checks(root), "warning")


def test_ena_reference_unknown_and_missing_taxon(tmp_path):
    root = make_repo(tmp_path, {"test": organism(enaDeposition={"DENV-1": {"configFile": {}}})})
    messages = [f.message for f in co.run_checks(root) if f.check == "ena"]
    assert len(messages) == 2


def test_ingest_without_shared_config(tmp_path):
    root = make_repo(tmp_path, {"test": organism(ingest={"configFile": {"taxon_id": 1}})})
    assert "ingest" in checks(co.run_checks(root))


def test_required_host_taxon_without_required_host(tmp_path):
    o = organism()
    o["schema"]["extraInputFields"] = [{"name": "host"}]
    root = make_repo(tmp_path, {"test": o})
    assert "host" in checks(co.run_checks(root))


def test_lineage_system_without_definition(tmp_path):
    o = organism()
    o["schema"]["metadataAdd"][1]["lineageSystem"] = "testLineages"
    root = make_repo(tmp_path, {"test": o})
    assert "lineage" in checks(co.run_checks(root))


def test_linkout_dataset_differs(tmp_path):
    o = organism()
    o["schema"]["linkOuts"][0]["url"] = "https://clades.nextstrain.org/?dataset-name=nextstrain/ds/test"
    root = make_repo(tmp_path, {"test": o})
    assert "nextclade" in checks(co.run_checks(root), "warning")


@pytest.mark.parametrize(
    "image,size,level",
    [("/images/organisms/missing.jpg", 0, "error"), ("/images/organisms/test.jpg", 200_000, "warning"), ("https://x.org/a.png", 0, "warning")],
)
def test_image(tmp_path, image, size, level):
    o = organism()
    o["schema"]["image"] = image
    root = make_repo(tmp_path, {"test": o})
    if size:
        (root / co.WEBSITE_PUBLIC / image.lstrip("/")).write_bytes(b"x" * size)
    assert "image" in checks(co.run_checks(root), level)


def test_missing_from_regression_tests(tmp_path):
    root = make_repo(tmp_path, {"test": organism()}, snakefile_organisms=[])
    assert "regression-tests" in checks(co.run_checks(root))


def test_multi_segment_missing_from_segments_function(tmp_path):
    o = organism()
    o["referenceGenomes"] = [
        {"name": s, "references": [{"name": "singleReference", "sequence": URL.format(s), "genes": []}]} for s in "LMS"
    ]
    o["preprocessing"][0]["configFile"]["segments"] = []
    root = make_repo(tmp_path, {"test": o})
    messages = [f.message for f in co.run_checks(root) if f.check == "regression-tests"]
    assert any("segments()" in m for m in messages)


def test_test_accounts_left_on(tmp_path):
    root = make_repo(tmp_path, {"test": organism()}, top={"createTestAccounts": True})
    assert "test-accounts" in checks(co.run_checks(root))


def test_news_post_not_in_news_items(tmp_path):
    root = make_repo(tmp_path, {"test": organism()}, news=[("2026-01-01-post", False)])
    assert "news" in checks(co.run_checks(root))


def test_consistency_flags_outlier(tmp_path):
    organisms = {f"org{i}": organism() for i in range(4)}
    outlier = copy.deepcopy(organism())
    del outlier["schema"]["metadataAdd"][1]["order"]
    organisms["outlier"] = outlier
    root = make_repo(tmp_path, organisms)
    flagged = {f.organism for f in co.run_checks(root) if f.check == "consistency"}
    assert flagged == {"outlier"}


def test_filter_by_organism_keeps_global_findings(tmp_path):
    root = make_repo(tmp_path, {"a": organism(), "b": organism()}, snakefile_organisms=[], top={"createTestAccounts": True})
    found = co.run_checks(root, only=["a"])
    assert {f.organism for f in found} == {"", "a"}


def test_current_values_have_no_errors():
    repo = Path(__file__).resolve().parents[2]
    if not (repo / co.VALUES).exists():
        pytest.skip("not in a pathoplexus checkout")
    assert [str(f) for f in co.run_checks(repo) if f.level == "error"] == []

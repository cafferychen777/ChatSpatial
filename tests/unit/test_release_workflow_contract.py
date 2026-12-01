"""Structural contracts for the CI and release workflow dependency graph."""

from pathlib import Path

import yaml

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS_DIR = REPOSITORY_ROOT / ".github" / "workflows"
CI_WORKFLOW = WORKFLOWS_DIR / "ci.yml"
RELEASE_WORKFLOW = WORKFLOWS_DIR / "release.yml"
REPRODUCE_WORKFLOW = WORKFLOWS_DIR / "reproduce.yml"
PAGES_WORKFLOW = WORKFLOWS_DIR / "pages.yml"


def test_workflow_directory_stays_minimal_and_valid_yaml() -> None:
    """Only the four orthogonal workflows belong in .github/workflows/."""
    workflow_files = {p.name for p in WORKFLOWS_DIR.glob("*.yml")}
    assert workflow_files == {
        "ci.yml",
        "release.yml",
        "reproduce.yml",
        "pages.yml",
    }
    for path in (CI_WORKFLOW, RELEASE_WORKFLOW, REPRODUCE_WORKFLOW, PAGES_WORKFLOW):
        parsed = yaml.safe_load(path.read_text(encoding="utf-8"))
        assert isinstance(parsed, dict) and "jobs" in parsed


def test_release_workflow_uses_one_explicit_quality_gate() -> None:
    """Release artifacts must be built inside the tagged release run."""
    ci = CI_WORKFLOW.read_text(encoding="utf-8")
    release = RELEASE_WORKFLOW.read_text(encoding="utf-8")

    assert "workflow_call:" in ci
    assert "build_release_distributions:" in ci
    assert "uses: ./.github/workflows/ci.yml" in release
    assert "build_release_distributions: true" in release
    assert "needs: provenance" in release
    assert "needs: quality" in release


def test_release_workflow_has_no_cross_run_discovery() -> None:
    """Release ordering must use job dependencies, never eventual API state."""
    release = RELEASE_WORKFLOW.read_text(encoding="utf-8")

    assert "workflow_dispatch:" not in release
    forbidden_fragments = (
        "gh run list",
        "ci_run_id",
        "run-id:",
        "github-token:",
        "actions: read",
        "workflow_run",
    )
    for fragment in forbidden_fragments:
        assert fragment not in release


def test_release_workflow_owns_docker_and_reproduction_publication() -> None:
    """Docker images and reproduction checks run only after public GitHub Release."""
    release = RELEASE_WORKFLOW.read_text(encoding="utf-8")
    parsed = yaml.safe_load(release)
    jobs = parsed["jobs"]

    assert jobs["build-docker"]["needs"] == "publish-github"
    assert jobs["publish-docker"]["needs"] == "build-docker"
    assert jobs["verify-reproduction"]["needs"] == "publish-docker"
    assert jobs["verify-reproduction"]["uses"] == "./.github/workflows/reproduce.yml"
    assert "github.ref_type == 'tag'" in release
    assert parsed["concurrency"]["cancel-in-progress"] is False

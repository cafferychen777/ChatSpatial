"""Every schema field must be read by the tool that owns it.

A field that no code reads is still advertised to the MCP client, so a user can
set it and get silently identical results. This guard fails when a new field is
added without wiring, or when a refactor drops the only line that read one.
It checks that the tool source references the field (``params.<name>``,
``getattr(params, "<name>")`` or a ``"<name>"`` key); the per-tool
``test_param_wiring_*`` files check that the values reach the backends.

Annotation, deconvolution and integration have their own wiring tests.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

import chatspatial
from chatspatial.models import data as models
from chatspatial.tools.embeddings import EmbeddingParameters

pytestmark = pytest.mark.unit

PACKAGE = Path(chatspatial.__file__).parent
TOOLS = PACKAGE / "tools"

MODEL_SOURCES = {
    models.PreprocessingParameters: ["tools/preprocessing.py"],
    EmbeddingParameters: ["tools/embeddings.py"],
    models.DifferentialExpressionParameters: ["tools/differential.py"],
    models.ConditionComparisonParameters: ["tools/condition_comparison.py"],
    models.TrajectoryParameters: ["tools/trajectory.py"],
    models.RNAVelocityParameters: ["tools/velocity.py"],
    models.SpatialDomainParameters: [
        "tools/spatial_domains.py",
        "tools/domain_selection.py",
    ],
    models.SpatialVariableGenesParameters: ["tools/spatial_genes.py"],
    models.SpatialStatisticsParameters: ["tools/spatial_statistics.py"],
    models.RegistrationParameters: ["tools/spatial_registration.py"],
    models.CellCommunicationParameters: ["tools/cell_communication.py"],
    models.EnrichmentParameters: ["tools/enrichment.py"],
    models.CNVParameters: ["tools/cnv_analysis.py"],
    models.VisualizationParameters: ["tools/visualization", "utils/image_utils.py"],
}

# Fields kept for schema stability that no code reads. Each needs a reason,
# and its description must tell the user it has no effect.
RESERVED = {
    ("RNAVelocityParameters", "basis"): "plots take basis from visualize_data",
    ("VisualizationParameters", "lr_database"): "pairs come from lr_pairs/results",
}


def _source(paths: list[str]) -> str:
    text = []
    for rel in paths:
        path = PACKAGE / rel
        files = sorted(path.glob("*.py")) if path.is_dir() else [path]
        text.extend(f.read_text() for f in files)
    return "\n".join(text)


CASES = [
    (model, name, paths)
    for model, paths in MODEL_SOURCES.items()
    for name in model.model_fields
]


@pytest.mark.parametrize(
    ("model", "name", "paths"),
    CASES,
    ids=[f"{m.__name__}.{n}" for m, n, _ in CASES],
)
def test_field_is_read_by_its_tool(model, name, paths):
    if (model.__name__, name) in RESERVED:
        description = model.model_fields[name].description or ""
        assert re.search(
            r"reserved|not read|no effect|ignored", description, re.I
        ), f"{model.__name__}.{name} is unused; its description must say so"
        pytest.skip(RESERVED[(model.__name__, name)])
    pattern = rf"\.{name}\b|[\"']{name}[\"']"
    assert re.search(
        pattern, _source(paths)
    ), f"{model.__name__}.{name} is never read in {paths}"

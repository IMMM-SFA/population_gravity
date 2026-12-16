"""Global Sensitivity Analysis (GSA) subpackage for ``population_gravity``.

Provides a 9-factor Saltelli/Sobol (S1, S2, ST, H3+), Morris elementary-effects,
Borgonovo delta, 1 km ensemble uncertainty, tile-level spatial Sobol, and
Spatial PCA (EOF) sensitivity analysis suite running in v2 scientific mode
(``legacy_compat=False``, ``pop_min_threshold=1e-2``).
"""

from __future__ import annotations

from typing import Any

from population_gravity.sa.problem import (
    DECADES,
    DEFAULT_STATES,
    FACTOR_SPECS,
    SPATIAL_SNAPSHOT_DECADES,
    STATE_ARCHETYPES,
    STATE_DISPLAY_ORDER,
    FactorSpec,
    build_sa_problem,
    generate_morris_samples,
    generate_sobol_samples,
)

__all__ = [
    "DECADES",
    "DEFAULT_STATES",
    "FACTOR_SPECS",
    "SPATIAL_SNAPSHOT_DECADES",
    "STATE_ARCHETYPES",
    "STATE_DISPLAY_ORDER",
    "FactorSpec",
    "build_sa_problem",
    "generate_morris_samples",
    "generate_sobol_samples",
    "load_state_results",
    "run_multi_state_gsa",
    "run_state_gsa",
]


def __getattr__(name: str) -> Any:
    if name in ("load_state_results", "run_multi_state_gsa", "run_state_gsa"):
        from population_gravity.sa import runner

        return getattr(runner, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

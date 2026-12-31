"""Factors, states, decades and sampling for the global sensitivity analysis."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np


@dataclass(frozen=True)
class FactorSpec:
    """Description of one input factor in the sensitivity analysis.

    Attributes
    ----------
    name : str
        Factor name, as used in result tables.
    symbol : str
        Mathematical symbol in LaTeX.
    short_label : str
        Short label for figures.
    label : str
        Full label for figures.
    bounds : tuple of float
        ``(lower, upper)`` limits of the uniform sampling distribution.
    units : str
        Units of the factor.
    color : str
        Hex color used for the factor in figures.
    group : str
        Group the factor belongs to.
    description : str
        What the factor does in the model.
    """

    name: str
    symbol: str
    short_label: str
    label: str
    bounds: Tuple[float, float]
    units: str
    color: str
    group: str
    description: str


# 9-factor comprehensive experimental design (colorblind-safe semantic palette)
FACTOR_SPECS: Tuple[FactorSpec, ...] = (
    FactorSpec(
        name="alpha_urban",
        symbol=r"$\alpha_u$",
        short_label="Urban α",
        label="Urban agglomeration (α_u)",
        bounds=(-2.0, 2.0),
        units="dimensionless",
        color="#1f77b4",
        group="Urban gravity",
        description="Returns-to-scale exponent on neighbor mass for urban suitability (P_j ** alpha_u).",
    ),
    FactorSpec(
        name="beta_urban",
        symbol=r"$\beta_u$",
        short_label="Urban β",
        label="Urban distance decay (β_u)",
        bounds=(-0.5, 2.0),
        units="km^-1",
        color="#56b4e9",
        group="Urban gravity",
        description="Exponential distance-decay rate for urban suitability (exp(-beta_u * d_ij)).",
    ),
    FactorSpec(
        name="alpha_rural",
        symbol=r"$\alpha_r$",
        short_label="Rural α",
        label="Rural agglomeration (α_r)",
        bounds=(-2.0, 2.0),
        units="dimensionless",
        color="#2ca02c",
        group="Rural gravity",
        description="Returns-to-scale exponent on neighbor mass for rural suitability (P_j ** alpha_r).",
    ),
    FactorSpec(
        name="beta_rural",
        symbol=r"$\beta_r$",
        short_label="Rural β",
        label="Rural distance decay (β_r)",
        bounds=(-0.5, 2.0),
        units="km^-1",
        color="#7fbc41",
        group="Rural gravity",
        description="Exponential distance-decay rate for rural suitability (exp(-beta_r * d_ij)).",
    ),
    FactorSpec(
        name="kernel_distance_km",
        symbol=r"$R_k$",
        short_label="Kernel R_k",
        label="Kernel cutoff radius (R_k)",
        bounds=(10.0, 100.0),
        units="km",
        color="#9467bd",
        group="Spatial scale",
        description="Euclidean neighborhood cutoff radius (strictly inside 100 km raster buffer).",
    ),
    FactorSpec(
        name="urban_decadal_rate",
        symbol=r"$g_u$",
        short_label="Urban rate g_u",
        label="Urban decadal growth rate (g_u)",
        bounds=(-0.08, 0.16),
        units="decade^-1",
        color="#d62728",
        group="Demographic forcing",
        description="Compound decadal urban population growth rate (straddles 0 growth/decline switch).",
    ),
    FactorSpec(
        name="rural_decadal_rate",
        symbol=r"$g_r$",
        short_label="Rural rate g_r",
        label="Rural decadal growth rate (g_r)",
        bounds=(-0.25, 0.08),
        units="decade^-1",
        color="#ff7f0e",
        group="Demographic forcing",
        description="Compound decadal rural population growth rate (straddles 0 growth/decline switch).",
    ),
    FactorSpec(
        name="mask_strength",
        symbol=r"$\gamma_m$",
        short_label="Mask γ_m",
        label="Land-use/topo mask strength (γ_m)",
        bounds=(0.0, 2.0),
        units="dimensionless",
        color="#8c564b",
        group="Biophysical constraint",
        description="Exponent applied to habitable suitability mask cells (M ** gamma_m for M > 0; 0 stays 0).",
    ),
    FactorSpec(
        name="buffer_pop_mult",
        symbol=r"$\lambda_b$",
        short_label="Buffer λ_b",
        label="Exterior 100 km buffer multiplier (λ_b)",
        bounds=(0.5, 1.5),
        units="multiplier",
        color="#c51b7d",
        group="Cross-border spillover",
        description="Multiplicative scaling of exterior 100 km neighbor-state population outside within_indices.",
    ),
)

FACTOR_NAMES: Tuple[str, ...] = tuple(f.name for f in FACTOR_SPECS)
FACTOR_BY_NAME: Dict[str, FactorSpec] = {f.name: f for f in FACTOR_SPECS}
FACTOR_COLORS: Dict[str, str] = {f.name: f.color for f in FACTOR_SPECS}
FACTOR_SHORT_LABELS: Dict[str, str] = {f.name: f.short_label for f in FACTOR_SPECS}
FACTOR_SYMBOLS: Dict[str, str] = {f.name: f.symbol for f in FACTOR_SPECS}

DECADES: Tuple[int, ...] = (2020, 2030, 2040, 2050, 2060, 2070, 2080, 2090, 2100)
SPATIAL_SNAPSHOT_DECADES: Tuple[int, ...] = (2020, 2050, 2100)

# Execution order (fast-to-slow for rapid early checkpointing)
DEFAULT_STATES: Tuple[str, ...] = (
    "delaware",
    "vermont",
    "hawaii",
    "west_virginia",
    "washington",
    "virginia",
    "florida",
    "california",
)

# Canonical presentation order matching user request
STATE_DISPLAY_ORDER: Tuple[str, ...] = (
    "vermont",
    "delaware",
    "west_virginia",
    "hawaii",
    "virginia",
    "florida",
    "california",
    "washington",
)

STATE_ARCHETYPES: Dict[str, Dict[str, Any]] = {
    "vermont": {
        "display_name": "Vermont",
        "abbr": "VT",
        "tile_km": 5,
        "region": "New England",
        "archetype": "Rural-majority valleys; strong cross-border NY/NH/MA spillover",
    },
    "delaware": {
        "display_name": "Delaware",
        "abbr": "DE",
        "tile_km": 5,
        "region": "Mid-Atlantic",
        "archetype": "Compact coastal corridor; extreme I-95 neighbor buffer (19x own pop)",
    },
    "west_virginia": {
        "display_name": "West Virginia",
        "abbr": "WV",
        "tile_km": 5,
        "region": "Appalachia",
        "archetype": "Steep Appalachian topography; sustained 9-decade decline & high buffer",
    },
    "hawaii": {
        "display_name": "Hawaii",
        "abbr": "HI",
        "tile_km": 5,
        "region": "Pacific Islands",
        "archetype": "Isolated oceanic archipelago (ESRI:102007); natural negative buffer control",
    },
    "virginia": {
        "display_name": "Virginia",
        "abbr": "VA",
        "tile_km": 10,
        "region": "Mid-Atlantic / South",
        "archetype": "DC/MD metro spillover in north vs. rural Piedmont & Blue Ridge southwest",
    },
    "florida": {
        "display_name": "Florida",
        "abbr": "FL",
        "tile_km": 10,
        "region": "Southeast Peninsula",
        "archetype": "High-urbanization peninsula; strong wetland/Everglades & coastal mask constraints",
    },
    "california": {
        "display_name": "California",
        "abbr": "CA",
        "tile_km": 10,
        "region": "Pacific Megastate",
        "archetype": "409k-cell continental megastate; extreme LA/Bay Area agglomeration & Sierra/Mojave barriers",
    },
    "washington": {
        "display_name": "Washington",
        "abbr": "WA",
        "tile_km": 10,
        "region": "Pacific Northwest",
        "archetype": "Bi-modal Puget Sound urban corridor vs. Cascades & eastern agricultural plains",
    },
}


def _require_salib() -> None:
    try:
        import SALib  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "SALib is required for population_gravity.sa. "
            "Install optional SA dependencies with: pip install -e '.[sa]'"
        ) from exc


def build_sa_problem(factors: Sequence[FactorSpec] = FACTOR_SPECS) -> Dict[str, Any]:
    """Build the SALib problem dictionary.

    Parameters
    ----------
    factors
        Factors to include, in sample-column order.

    Returns
    -------
    dict
        ``num_vars``, ``names`` and ``bounds``, as SALib expects.
    """
    return {
        "num_vars": len(factors),
        "names": [f.name for f in factors],
        "bounds": [list(f.bounds) for f in factors],
    }


def generate_sobol_samples(
    N: int,
    seed: int = 2026,
    calc_second_order: bool = True,
    scramble: bool = True,
    problem: Dict[str, Any] | None = None,
) -> np.ndarray:
    """Generate a Saltelli sample from a scrambled Sobol sequence.

    Parameters
    ----------
    N
        Base sample size. Use a power of two.
    seed
        Random seed for scrambling.
    calc_second_order
        Include the extra rows needed for second-order indices. This gives
        ``N * (2 * D + 2)`` rows for ``D`` factors instead of ``N * (D + 2)``.
    scramble
        Apply Owen scrambling.
    problem
        SALib problem dictionary. Defaults to the nine-factor problem.

    Returns
    -------
    numpy.ndarray
        Samples of shape ``(rows, D)``.

    Raises
    ------
    ImportError
        If SALib is not installed.
    """
    _require_salib()
    from SALib.sample import sobol as sobol_sample

    prob = problem if problem is not None else build_sa_problem()
    return np.asarray(
        sobol_sample.sample(
            prob,
            int(N),
            calc_second_order=calc_second_order,
            scramble=scramble,
            seed=seed,
        ),
        dtype=np.float64,
    )


def generate_morris_samples(
    r: int = 40,
    num_levels: int = 4,
    seed: int = 2026,
    problem: Dict[str, Any] | None = None,
) -> np.ndarray:
    """Generate Morris trajectories.

    Parameters
    ----------
    r
        Number of trajectories. Each has ``D + 1`` rows for ``D`` factors.
    num_levels
        Number of grid levels per factor.
    seed
        Random seed.
    problem
        SALib problem dictionary. Defaults to the nine-factor problem.

    Returns
    -------
    numpy.ndarray
        Samples of shape ``(r * (D + 1), D)``.

    Raises
    ------
    ImportError
        If SALib is not installed.
    """
    _require_salib()
    from SALib.sample import morris as morris_sample

    prob = problem if problem is not None else build_sa_problem()
    return np.asarray(
        morris_sample.sample(
            prob,
            N=int(r),
            num_levels=int(num_levels),
            seed=seed,
        ),
        dtype=np.float64,
    )


def saltelli_base_indices(n_total: int, D: int, calc_second_order: bool = True) -> Tuple[np.ndarray, np.ndarray]:
    """Locate the independent A and B rows in a Saltelli sample.

    Parameters
    ----------
    n_total
        Number of rows in the sample.
    D
        Number of factors.
    calc_second_order
        Whether the sample includes second-order rows.

    Returns
    -------
    idx_a : numpy.ndarray
        Row numbers of the A matrix.
    idx_b : numpy.ndarray
        Row numbers of the B matrix.
    """
    step = 2 * D + 2 if calc_second_order else D + 2
    idx_a = np.arange(0, n_total, step, dtype=np.int64)
    idx_b = np.arange(step - 1, n_total, step, dtype=np.int64)
    return idx_a, idx_b

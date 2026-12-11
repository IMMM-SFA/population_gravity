"""
Process population projection by step for the population_gravity model.

@author   Chris R. Vernon
@email:   chris.vernon@pnnl.gov

License:  BSD 2-Clause, see LICENSE and DISCLAIMER files
"""

from __future__ import annotations

import logging
import time
from typing import Any

from population_gravity.downscale_projection import pop_projection


class ProcessStep:
    """Process population downscaling for a single time step."""

    def __init__(self, cfg: Any) -> None:
        td = time.time()
        self.cfg = cfg
        log = getattr(cfg, "logger", logging.getLogger("population_gravity"))

        log.info("Downscaling year:  %s", self.cfg.projection_year)

        self.urban_output, self.rural_output = pop_projection(
            cfg=self.cfg,
            urban_raster=self.cfg.base_urban_pop_raster,
            rural_raster=self.cfg.base_rural_pop_raster,
            alpha_urban=self.cfg.alpha_urban,
            beta_urban=self.cfg.beta_urban,
            alpha_rural=self.cfg.alpha_rural,
            beta_rural=self.cfg.beta_rural,
            rural_pop_proj_n=self.cfg.rural_pop_proj_n,
            urban_pop_proj_n=self.cfg.urban_pop_proj_n,
            yr=self.cfg.projection_year,
            cut_off_meters=self.cfg.kernel_distance_meters,
            return_in_memory=False,
        )

        log.info(
            "Downscaling for year %s completed in %.4f minutes.",
            self.cfg.projection_year,
            (time.time() - td) / 60.0,
        )

"""
Logger for the population_gravity model.

@author   Chris R. Vernon
@email:   chris.vernon@pnnl.gov

License:  BSD 2-Clause, see LICENSE and DISCLAIMER files
"""

from __future__ import annotations

import logging
import sys
from typing import List

from population_gravity.read_config import ReadConfig


class Logger(ReadConfig):
    """Initialize a package-scoped logger outputting to stdout and optionally a log file.

    Uses a dedicated ``population_gravity`` logger (never mutating the global root
    logger or calling ``logging.shutdown()``) so callers, test runners, and
    notebooks retain full control over their own logging configuration.
    """

    LOGGER_NAME = "population_gravity"
    LOG_FORMAT_STRING = "%(asctime)s - %(name)s - %(levelname)s - %(message)s"

    def __init__(self, *args, **kwargs):
        self._log_handlers: List[logging.Handler] = []
        super().__init__(*args, **kwargs)

    @property
    def log_format(self) -> logging.Formatter:
        """Generate log formatter."""
        return logging.Formatter(self.LOG_FORMAT_STRING)

    @property
    def logger(self) -> logging.Logger:
        """Return the package-scoped logger at level INFO."""
        log = logging.getLogger(self.LOGGER_NAME)
        log.setLevel(logging.INFO)
        return log

    def initialize_logger(self) -> None:
        """Initialize logger handlers to stdout and optionally a log file."""
        if not hasattr(self, "_log_handlers"):
            self._log_handlers = []

        # Avoid duplicating messages onto the caller's root logger
        self.logger.propagate = False

        self.console_handler()
        if self.write_logfile:
            self.file_handler()

    def console_handler(self) -> None:
        """Construct and attach stdout console handler."""
        handler = logging.StreamHandler(sys.stdout)
        handler.setLevel(logging.INFO)
        handler.setFormatter(self.log_format)
        self.logger.addHandler(handler)
        self._log_handlers.append(handler)

    def file_handler(self) -> None:
        """Construct and attach file handler."""
        handler = logging.FileHandler(self.logfile)
        handler.setLevel(logging.INFO)
        handler.setFormatter(self.log_format)
        self.logger.addHandler(handler)
        self._log_handlers.append(handler)

    def close_logger(self) -> None:
        """Close and detach handlers owned by this logger instance (or package logger)."""
        log = logging.getLogger(self.LOGGER_NAME)
        owned = getattr(self, "_log_handlers", None)
        handlers_to_close = list(owned) if owned is not None else list(log.handlers)

        for handler in handlers_to_close:
            try:
                log.removeHandler(handler)
            finally:
                handler.close()

        if owned is not None:
            owned.clear()

"""Contextual console, global, target, stage, error, and recovery logging."""

from __future__ import annotations

import logging
from contextvars import ContextVar
from pathlib import Path

TARGET = ContextVar("target", default="-")
STAGE = ContextVar("stage", default="-")


class ContextFilter(logging.Filter):
    def filter(self, record: logging.LogRecord) -> bool:
        record.target = TARGET.get()
        record.stage = STAGE.get()
        return True


class LevelFilter(logging.Filter):
    def __init__(self, minimum: int):
        super().__init__()
        self.minimum = minimum

    def filter(self, record: logging.LogRecord) -> bool:
        return record.levelno >= self.minimum


class ScopeFilter(logging.Filter):
    def __init__(self, target: str | None = None, stage: str | None = None):
        super().__init__()
        self.target = target
        self.stage = stage

    def filter(self, record: logging.LogRecord) -> bool:
        return (self.target is None or TARGET.get() == self.target) and (
            self.stage is None or STAGE.get() == self.stage
        )


def _handler(path: Path, level: int = logging.DEBUG) -> logging.Handler:
    path.parent.mkdir(parents=True, exist_ok=True)
    handler = logging.FileHandler(path, encoding="utf-8")
    handler.setLevel(level)
    return handler


def configure_logging(
    log_dir: Path, level: str = "INFO", verbose: bool = True
) -> logging.Logger:
    logger = logging.getLogger("homology_modeller")
    logger.handlers.clear()
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    formatter = logging.Formatter(
        "%(asctime)s | %(levelname)s | TARGET=%(target)s | STAGE=%(stage)s | %(name)s | %(message)s"
    )
    context = ContextFilter()
    handlers: list[logging.Handler] = [_handler(log_dir / "pipeline.log")]
    error = _handler(log_dir / "errors.log", logging.ERROR)
    error.addFilter(LevelFilter(logging.ERROR))
    handlers.append(error)
    recovery = _handler(log_dir / "recovery.log")
    handlers.append(recovery)
    if verbose:
        console = logging.StreamHandler()
        console.setLevel(getattr(logging, level.upper(), logging.INFO))
        handlers.append(console)
    for handler in handlers:
        handler.setFormatter(formatter)
        handler.addFilter(context)
        logger.addHandler(handler)
    return logger


def attach_target_log(
    logger: logging.Logger,
    path: Path,
    *,
    target: str | None = None,
    stage: str | None = None,
) -> logging.Handler:
    handler = _handler(path)
    handler.setFormatter(
        logging.Formatter(
            "%(asctime)s | %(levelname)s | TARGET=%(target)s | STAGE=%(stage)s | %(name)s | %(message)s"
        )
    )
    handler.addFilter(ContextFilter())
    handler.addFilter(ScopeFilter(target, stage))
    logger.addHandler(handler)
    return handler

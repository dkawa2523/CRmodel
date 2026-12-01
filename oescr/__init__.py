"""OESCR package metadata. Public calculation interfaces live in ``oescr.api``."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("oescr")
except PackageNotFoundError:  # pragma: no cover - source tree without installation
    __version__ = "0+unknown"

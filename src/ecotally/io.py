"""Read ecological observations from simple, interoperable files."""

from __future__ import annotations

import csv
from collections import Counter, defaultdict
from math import isfinite
from pathlib import Path


def _detect_delimiter_from_sample(sample: str) -> str:
    if not sample:
        return ","
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;").delimiter
    except csv.Error:
        return ","


def _detect_delimiter(path: str | Path) -> str:
    """Detect comma, tab, or semicolon delimiters from a text sample."""

    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(8192)
    return _detect_delimiter_from_sample(sample)


def _validate_unique_headers(headers: list[str] | None) -> list[str]:
    names = list(headers or [])
    duplicates = sorted(name for name, count in Counter(names).items() if count > 1)
    if duplicates:
        raise ValueError(f"duplicate CSV column(s): {', '.join(duplicates)}")
    return names


def _is_blank_row(row: dict[str | None, str | list[str] | None]) -> bool:
    for value in row.values():
        if isinstance(value, list):
            if any((item or "").strip() for item in value):
                return False
        elif (value or "").strip():
            return False
    return True


def read_long_csv(
    path: str | Path,
    *,
    site_column: str = "site",
    species_column: str = "species",
    abundance_column: str = "abundance",
) -> dict[str, dict[str, float]]:
    """Read a long-form CSV and combine duplicate site/species rows."""

    communities: defaultdict[str, defaultdict[str, float]] = defaultdict(
        lambda: defaultdict(float)
    )
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        delimiter = _detect_delimiter_from_sample(handle.read(8192))
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        headers = _validate_unique_headers(reader.fieldnames)
        required = {site_column, species_column, abundance_column}
        missing = required.difference(headers)
        if missing:
            raise ValueError(f"missing CSV columns: {', '.join(sorted(missing))}")
        for line_number, row in enumerate(reader, start=2):
            if _is_blank_row(row):
                continue
            site = (row[site_column] or "").strip()
            species = (row[species_column] or "").strip()
            if not site or not species:
                raise ValueError(f"line {line_number}: site and species are required")
            try:
                abundance = float(row[abundance_column])
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"line {line_number}: abundance must be numeric"
                ) from exc
            if abundance < 0 or not isfinite(abundance):
                raise ValueError(
                    f"line {line_number}: abundance must be finite and non-negative"
                )
            communities[site][species] += abundance

    if not communities:
        raise ValueError("CSV contains no observations")
    return {site: dict(species) for site, species in communities.items()}


def read_wide_csv(
    path: str | Path, *, site_column: str = "site"
) -> dict[str, dict[str, float]]:
    """Read a matrix-style CSV with sites in rows and species in columns."""

    communities: dict[str, dict[str, float]] = {}
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        delimiter = _detect_delimiter_from_sample(handle.read(8192))
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        headers = _validate_unique_headers(reader.fieldnames)
        if site_column not in headers:
            raise ValueError(f"missing CSV column: {site_column}")
        species_columns = [column for column in headers if column != site_column]
        if not species_columns:
            raise ValueError("wide CSV requires at least one species column")
        for line_number, row in enumerate(reader, start=2):
            if _is_blank_row(row):
                continue
            site = (row[site_column] or "").strip()
            if not site:
                raise ValueError(f"line {line_number}: site is required")
            if site in communities:
                raise ValueError(f"line {line_number}: duplicate site '{site}'")
            abundances: dict[str, float] = {}
            for species in species_columns:
                try:
                    value = float(row[species])
                except (TypeError, ValueError) as exc:
                    raise ValueError(
                        f"line {line_number}: abundance for '{species}' must be numeric"
                    ) from exc
                if value < 0 or not isfinite(value):
                    raise ValueError(
                        f"line {line_number}: abundance for '{species}' "
                        "must be finite and non-negative"
                    )
                abundances[species] = value
            communities[site] = abundances
    if not communities:
        raise ValueError("CSV contains no observations")
    return communities


def read_communities_csv(
    path: str | Path, *, layout: str = "auto"
) -> dict[str, dict[str, float]]:
    """Read long or wide community data, optionally detecting the layout."""

    if layout not in {"auto", "long", "wide"}:
        raise ValueError("layout must be auto, long, or wide")
    if layout == "long":
        return read_long_csv(path)
    if layout == "wide":
        return read_wide_csv(path)
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        delimiter = _detect_delimiter_from_sample(handle.read(8192))
        handle.seek(0)
        headers = set(next(csv.reader(handle, delimiter=delimiter), []))
    return (
        read_long_csv(path)
        if {"site", "species", "abundance"}.issubset(headers)
        else read_wide_csv(path)
    )


def read_traits_csv(
    path: str | Path, *, species_column: str = "species"
) -> dict[str, dict[str, float]]:
    """Read a numeric species-trait table."""

    traits: dict[str, dict[str, float]] = {}
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        delimiter = _detect_delimiter_from_sample(handle.read(8192))
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        headers = _validate_unique_headers(reader.fieldnames)
        if species_column not in headers:
            raise ValueError(f"missing CSV column: {species_column}")
        trait_columns = [column for column in headers if column != species_column]
        if not trait_columns:
            raise ValueError("trait CSV requires at least one numeric trait")
        for line_number, row in enumerate(reader, start=2):
            if _is_blank_row(row):
                continue
            species = (row[species_column] or "").strip()
            if not species:
                raise ValueError(f"line {line_number}: species is required")
            if species in traits:
                raise ValueError(f"line {line_number}: duplicate species '{species}'")
            parsed: dict[str, float] = {}
            for trait in trait_columns:
                try:
                    value = float(row[trait])
                except (TypeError, ValueError) as exc:
                    raise ValueError(
                        f"line {line_number}: trait values must be numeric"
                    ) from exc
                if not isfinite(value):
                    raise ValueError(
                        f"line {line_number}: trait values must be finite"
                    )
                parsed[trait] = value
            traits[species] = parsed
    if not traits:
        raise ValueError("trait CSV contains no species")
    return traits


def read_site_metadata_csv(
    path: str | Path, *, site_column: str = "site"
) -> dict[str, dict[str, str]]:
    """Read site-level metadata while preserving values as text."""

    metadata: dict[str, dict[str, str]] = {}
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        delimiter = _detect_delimiter_from_sample(handle.read(8192))
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        headers = _validate_unique_headers(reader.fieldnames)
        if site_column not in headers:
            raise ValueError(f"missing CSV column: {site_column}")
        metadata_columns = [column for column in headers if column != site_column]
        if not metadata_columns:
            raise ValueError("site metadata CSV requires at least one data column")
        for line_number, row in enumerate(reader, start=2):
            if _is_blank_row(row):
                continue
            site = (row[site_column] or "").strip()
            if not site:
                raise ValueError(f"line {line_number}: site is required")
            if site in metadata:
                raise ValueError(f"line {line_number}: duplicate site '{site}'")
            metadata[site] = {
                column: (row[column] or "").strip() for column in metadata_columns
            }
    if not metadata:
        raise ValueError("site metadata CSV contains no sites")
    return metadata

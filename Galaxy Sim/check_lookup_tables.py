#!/usr/bin/env python3
"""Read and validate the galaxy lookup tables written by mod_galaxy_lookup.

Expected Fortran stream-unformatted layouts (native compiler representation):

thermo_table.bin
    char(8), int32 version, int32 NR, int32 NZ
    float64 R(NR), Z(NZ)
    float64 T(NR,NZ), cs2, dTinv_dR, dTinv_dz, dphi_dR, dphi_dz

J_table.bin
    char(8), int32 version, int32 NR, int32 NZ
    float64 R(NR), Z(NZ), J(NR,NZ)

hydro_table.bin
    char(8), int32 version, int32 NR, int32 NZ
    float64 R(NR), Z(NZ), rho(NR,NZ), vphi(NR,NZ), P(NR,NZ)

Fortran arrays are read with order='F'. The current writer uses native-endian
unformatted stream I/O, so files are not guaranteed portable across compilers
or CPU endianness. This parser automatically tries little and big endian.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Mapping
import argparse
import math
import os
import sys

import numpy as np


MAGIC_TO_KIND = {
    b"AMVTHT01": "thermo",
    b"AMVTHT02": "thermo",
    b"AMVTHT03": "thermo",
    b"AMVJTB01": "j",
    b"AMVJTB02": "j",
    b"AMVJTB03": "j",
    b"AMVHYD01": "hydro",
    b"AMVHYD02": "hydro",
    b"AMVHYD03": "hydro",
}

FIELDS = {
    "thermo": ("T", "cs2", "dTinv_dR", "dTinv_dz", "dphi_dR", "dphi_dz"),
    "j": ("J",),
    "hydro": ("rho", "vphi", "P"),
}


@dataclass
class LookupTable:
    path: Path
    kind: str
    magic: str
    version: int
    endian: str
    R: np.ndarray
    Z: np.ndarray
    fields: Dict[str, np.ndarray]

    @property
    def shape(self) -> tuple[int, int]:
        return self.R.size, self.Z.size


class LookupFormatError(RuntimeError):
    pass


def _read_exact(handle, dtype: np.dtype, count: int, label: str) -> np.ndarray:
    values = np.fromfile(handle, dtype=dtype, count=count)
    if values.size != count:
        raise LookupFormatError(
            f"Truncated while reading {label}: expected {count} values, "
            f"found {values.size}."
        )
    return values


def _detect_header(path: Path) -> tuple[bytes, str, int, int, int]:
    """Return magic, endian, version, NR and NZ."""
    with path.open("rb") as handle:
        raw = handle.read(20)

    if len(raw) < 20:
        raise LookupFormatError(f"{path}: file is only {len(raw)} bytes.")

    magic = raw[:8]
    if magic not in MAGIC_TO_KIND:
        readable = magic.decode("ascii", errors="replace")
        raise LookupFormatError(f"{path}: unknown magic {readable!r}.")

    candidates = []
    for endian in ("<", ">"):
        version, nr, nz = np.frombuffer(raw[8:20], dtype=endian + "i4")
        if 0 < version < 100 and 2 <= nr <= 10_000_000 and 2 <= nz <= 10_000_000:
            candidates.append((endian, int(version), int(nr), int(nz)))

    if len(candidates) != 1:
        raise LookupFormatError(
            f"{path}: cannot determine byte order from header; candidates={candidates}."
        )

    endian, version, nr, nz = candidates[0]
    return magic, endian, version, nr, nz


def read_lookup_table(path: str | os.PathLike[str]) -> LookupTable:
    """Read one thermo, J, or hydro lookup table into NumPy arrays."""
    path = Path(path)
    magic, endian, version, nr, nz = _detect_header(path)
    kind = MAGIC_TO_KIND[magic]
    field_names = FIELDS[kind]

    float_dtype = np.dtype(endian + "f8")
    expected_size = 20 + 8 * (nr + nz + len(field_names) * nr * nz)
    actual_size = path.stat().st_size
    if actual_size != expected_size:
        raise LookupFormatError(
            f"{path}: size mismatch. Expected {expected_size:,} bytes for "
            f"{nr} x {nz} {kind} table, found {actual_size:,} bytes."
        )

    with path.open("rb") as handle:
        handle.seek(20)
        R = _read_exact(handle, float_dtype, nr, "Rgrid").astype(np.float64)
        Z = _read_exact(handle, float_dtype, nz, "Zgrid").astype(np.float64)

        fields: Dict[str, np.ndarray] = {}
        for name in field_names:
            flat = _read_exact(handle, float_dtype, nr * nz, name)
            fields[name] = np.array(flat.reshape((nr, nz), order="F"), dtype=np.float64)

    return LookupTable(
        path=path,
        kind=kind,
        magic=magic.decode("ascii"),
        version=version,
        endian="little" if endian == "<" else "big",
        R=R,
        Z=Z,
        fields=fields,
    )


def _relative_error(a: np.ndarray, b: np.ndarray, floor: float = 1e-300) -> np.ndarray:
    scale = np.maximum(np.maximum(np.abs(a), np.abs(b)), floor)
    return np.abs(a - b) / scale


def _array_checks(name: str, values: np.ndarray) -> list[str]:
    issues: list[str] = []
    finite = np.isfinite(values)
    finite_count = int(np.count_nonzero(finite))

    if finite_count != values.size:
        issues.append(f"{name}: {values.size - finite_count:,} NaN/Inf values")
        return issues

    if name in {"T", "cs2", "rho", "P"} and np.any(values <= 0.0):
        issues.append(f"{name}: {np.count_nonzero(values <= 0.0):,} non-positive values")

    if name == "vphi" and np.any(values < 0.0):
        issues.append(f"vphi: {np.count_nonzero(values < 0.0):,} negative values")

    return issues


def summarize(table: LookupTable) -> list[str]:
    nr, nz = table.shape
    lines = [
        f"{table.path}: {table.kind}, magic={table.magic}, version={table.version}, "
        f"endian={table.endian}, shape=({nr}, {nz})",
        f"  R: min={table.R.min():.8e}, max={table.R.max():.8e}, "
        f"dR_min={np.diff(table.R).min():.8e}, dR_max={np.diff(table.R).max():.8e}",
        f"  Z: min={table.Z.min():.8e}, max={table.Z.max():.8e}, "
        f"dZ_min={np.diff(table.Z).min():.8e}, dZ_max={np.diff(table.Z).max():.8e}",
    ]

    mid = int(np.argmin(np.abs(table.Z)))
    lines.append(f"  closest z=0: j={mid + 1} (Fortran), Z={table.Z[mid]:.8e}")

    for name, values in table.fields.items():
        finite = values[np.isfinite(values)]
        if finite.size:
            q = np.percentile(finite, [0.0, 1.0, 50.0, 99.0, 100.0])
            lines.append(
                f"  {name:11s}: min={q[0]:.8e}, p01={q[1]:.8e}, "
                f"median={q[2]:.8e}, p99={q[3]:.8e}, max={q[4]:.8e}"
            )
        else:
            lines.append(f"  {name:11s}: no finite values")

    return lines


def validate_tables(
    thermo: LookupTable,
    j_table: LookupTable,
    hydro: LookupTable,
    *,
    equation_tolerance: float = 1e-8,
) -> list[str]:
    """Return human-readable plausibility problems. Empty means no problem found."""
    issues: list[str] = []

    if thermo.kind != "thermo" or j_table.kind != "j" or hydro.kind != "hydro":
        issues.append("Files were not supplied in thermo, J, hydro order")
        return issues

    for table in (thermo, j_table, hydro):
        if not np.all(np.isfinite(table.R)) or not np.all(np.isfinite(table.Z)):
            issues.append(f"{table.path}: coordinate axis contains NaN/Inf")
        if np.any(np.diff(table.R) <= 0.0):
            issues.append(f"{table.path}: Rgrid is not strictly increasing")
        if np.any(np.diff(table.Z) <= 0.0):
            issues.append(f"{table.path}: Zgrid is not strictly increasing")
        for name, values in table.fields.items():
            issues.extend(f"{table.path}: {issue}" for issue in _array_checks(name, values))

    for other in (j_table, hydro):
        if other.shape != thermo.shape:
            issues.append(f"{other.path}: shape {other.shape} differs from thermo {thermo.shape}")
            continue
        if not np.array_equal(other.R, thermo.R):
            max_error = np.max(np.abs(other.R - thermo.R))
            issues.append(f"{other.path}: Rgrid differs; max absolute difference={max_error:.8e}")
        if not np.array_equal(other.Z, thermo.Z):
            max_error = np.max(np.abs(other.Z - thermo.Z))
            issues.append(f"{other.path}: Zgrid differs; max absolute difference={max_error:.8e}")

    if hydro.shape == thermo.shape:
        rho = hydro.fields["rho"]
        pressure = hydro.fields["P"]
        cs2 = thermo.fields["cs2"]
        rel = _relative_error(pressure, rho * cs2)
        max_rel = float(np.nanmax(rel))
        p99_rel = float(np.nanpercentile(rel, 99.0))
        if max_rel > equation_tolerance:
            issues.append(
                "P != rho*cs2 beyond tolerance: "
                f"p99 relative error={p99_rel:.3e}, max={max_rel:.3e}, "
                f"tolerance={equation_tolerance:.3e}"
            )

    if hydro.shape == j_table.shape and np.array_equal(hydro.R, j_table.R):
        expected_vphi = np.sqrt(np.maximum(0.0, j_table.R[:, None] * j_table.fields["J"]))
        rel = _relative_error(hydro.fields["vphi"], expected_vphi)
        max_rel = float(np.nanmax(rel))
        p99_rel = float(np.nanpercentile(rel, 99.0))
        if max_rel > equation_tolerance:
            issues.append(
                "vphi != sqrt(max(0,R*J)) beyond tolerance: "
                f"p99 relative error={p99_rel:.3e}, max={max_rel:.3e}, "
                f"tolerance={equation_tolerance:.3e}"
            )

    return issues


def inspect_lookup_tables(
    thermo_path: str | os.PathLike[str] = "thermo_table.bin",
    j_path: str | os.PathLike[str] = "J_table.bin",
    hydro_path: str | os.PathLike[str] = "hydro_table.bin",
    *,
    equation_tolerance: float = 1e-8,
) -> Mapping[str, LookupTable]:
    """Parse all lookup files, print diagnostics, and return loaded tables.

    Raises LookupFormatError for a malformed binary layout. Plausibility failures
    are printed and do not prevent returning the arrays for further inspection.
    """
    tables = {
        "thermo": read_lookup_table(thermo_path),
        "j": read_lookup_table(j_path),
        "hydro": read_lookup_table(hydro_path),
    }

    for table in tables.values():
        print("\n".join(summarize(table)))

    issues = validate_tables(
        tables["thermo"], tables["j"], tables["hydro"],
        equation_tolerance=equation_tolerance,
    )

    print("\nPlausibility checks")
    if issues:
        for issue in issues:
            print(f"  FAIL: {issue}")
    else:
        print("  PASS: no structural or algebraic inconsistency detected")

    return tables


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--thermo", default="thermo_table.bin")
    parser.add_argument("--j-table", default="J_table.bin")
    parser.add_argument("--hydro", default="hydro_table.bin")
    parser.add_argument("--tolerance", type=float, default=1e-8)
    args = parser.parse_args(argv)

    try:
        tables = inspect_lookup_tables(
            args.thermo,
            args.j_table,
            args.hydro,
            equation_tolerance=args.tolerance,
        )
        issues = validate_tables(
            tables["thermo"], tables["j"], tables["hydro"],
            equation_tolerance=args.tolerance,
        )
        return 1 if issues else 0
    except (OSError, LookupFormatError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

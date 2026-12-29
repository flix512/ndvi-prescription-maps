# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Files from disk or from an upload: unpack ZIP files, detect Shapefile or ISOXML"""
import io
import zipfile
import zlib
from pathlib import Path

from . import isoxml, shapefile
from .geometry import UTM32
from .mapfile import MapFileError
from .messages import Message

ISOXML_SUFFIXES = (".xml", ".bin")
ACCEPTED = (*shapefile.SUFFIXES, *ISOXML_SUFFIXES)
MAX_BYTES = 100 * 1024 * 1024


def load_files(*paths):
    """[(name, bytes)] to pass on to ``read_maps``"""
    return [(Path(p).name, Path(p).read_bytes()) for p in paths]


def unpack(files):
    """[(name, bytes)] of all Shapefile and ISOXML files; ZIP files are opened"""
    parts = []
    for name, data in files:
        if name.lower().endswith(".zip"):
            try:
                with zipfile.ZipFile(io.BytesIO(data)) as z:
                    entries = [i for i in z.infolist() if Path(i.filename).suffix.lower() in ACCEPTED
                               and not i.is_dir() and not i.filename.startswith("__MACOSX")]
                    if sum(i.file_size for i in entries) > MAX_BYTES:
                        raise MapFileError("The ZIP file is too large when unpacked.", "zip_too_large")
                    parts += [(i.filename, z.read(i)) for i in entries]
            except (zipfile.BadZipFile, zlib.error, EOFError, RuntimeError, NotImplementedError) as e:
                raise MapFileError("The ZIP file cannot be opened.", "zip_unreadable") from e
        elif Path(name).suffix.lower() in ACCEPTED:
            parts.append((name, data))
    return parts


def read_maps(files, *, epsg=UTM32):
    """([MapFile], [Message]) from [(name, bytes)], ZIP files included. ISOXML takes precedence over a Shapefile next to it."""
    parts = unpack(files)
    if not isoxml.is_isoxml(parts):
        return [shapefile.read(parts, epsg=epsg)], []
    has_shapefile = any(n.lower().endswith(".shp") for n, _ in parts)
    try:
        maps, messages = isoxml.read(parts, epsg=epsg)
    except MapFileError:
        if not has_shapefile:
            raise
        return [shapefile.read(parts, epsg=epsg)], []
    if has_shapefile:
        messages.append(Message("ISOXML was read; please read the Shapefile in the selection separately.", "shapefile_ignored"))
    return maps, messages

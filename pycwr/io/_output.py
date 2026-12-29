"""Stage radar volumes in the destination directory until writing succeeds."""
from contextlib import contextmanager
import os
import stat
import tempfile


def _ensure_output_path(filename, overwrite=False):
    path = os.path.abspath(os.fsdecode(filename))
    if not overwrite and os.path.lexists(path):
        raise FileExistsError("Output file already exists: %s" % path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path


@contextmanager
def _volume_output(path, overwrite):
    # Later sweeps can still fail validation or compression. Never truncate
    # a previous file and never publish the incomplete output as a volume.
    with tempfile.TemporaryDirectory(dir=os.path.dirname(path)) as folder:
        temporary = os.path.join(folder, "volume")
        with open(temporary, "wb") as stream:
            yield stream
        if overwrite:
            try:
                target = os.lstat(path)
            except FileNotFoundError:
                pass
            else:
                if stat.S_ISREG(target.st_mode):
                    os.chmod(temporary, stat.S_IMODE(target.st_mode) & 0o777)
            os.replace(temporary, path)
        elif os.name == "nt":
            # Windows rename, unlike POSIX rename, refuses existing targets.
            os.rename(temporary, path)
        else:
            os.link(temporary, path)


def _write_records(path, records, overwrite, compressed, compresslevel):
    with _volume_output(path, overwrite) as stream:
        if compressed:
            from ._bzip2 import write_compressed
            write_compressed(stream, records, compresslevel)
        else:
            stream.writelines(records)
    return path

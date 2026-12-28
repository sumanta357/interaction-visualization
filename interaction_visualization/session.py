"""Per-session input lifecycle and per-run PLIP process."""
from contextlib import contextmanager
from hashlib import sha256
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

LIMIT = 190 * 1024**2


def fingerprint(file):
    if file is None:
        return None
    if not 0 < file.size <= LIMIT:
        raise ValueError("Choose a nonempty file up to 190 MiB.")
    return Path(file.name).suffix.lower(), sha256(file.getbuffer()).hexdigest()


@contextmanager
def inputs(files):
    with TemporaryDirectory(prefix="contact_") as directory:
        paths = []
        for i, file in enumerate(files):
            if file is None:
                paths.append(None)
                continue
            target = Path(directory) / (str(i) + Path(file.name).suffix.lower())
            target.write_bytes(file.getbuffer())
            paths.append(str(target))
        yield paths


def _worker(pipe, paths, params):
    try:
        from analysis import analyze
        result = analyze(*paths, **params, progress=pipe.send)
        pipe.send(result)
    except Exception as exc:
        pipe.send(str(exc))
    finally:
        pipe.close()


def run(paths, params, update):
    ctx = get_context("spawn")
    reader, writer = ctx.Pipe(duplex=False)
    process = ctx.Process(target=_worker, args=(writer, paths, params))
    started = monotonic()
    process.start()
    writer.close()
    done = 0
    try:
        while True:
            update(done, monotonic() - started)
            if reader.poll(0.5):
                try:
                    value = reader.recv()
                except EOFError:
                    raise RuntimeError("Analysis stopped. Try fewer frames or a smaller input.") from None
                if isinstance(value, str):
                    raise ValueError(value)
                if isinstance(value, int):
                    done = value
                else:
                    return value
    finally:
        reader.close()
        process.join(1)
        if process.is_alive():
            process.terminate()
            process.join()


def filter_contacts(df, frames, types=(), residues=(), distance=None, occupancies=()):
    if types:
        df = df[df.type.isin(types)]
    if residues:
        df = df[df.residue.isin(residues)]
    if distance is not None:
        df = df[df.distance_A <= distance]
    if occupancies and not df.empty:
        counts = df.groupby(["residue", "ligand_atom"]).frame.transform("nunique")
        bucket = ((counts * 100 / frames).round().div(10).round() * 10).clip(lower=10)
        df = df[bucket.isin(occupancies)]
    return df

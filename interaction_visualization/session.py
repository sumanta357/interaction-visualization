"""Per-session input lifecycle and per-run PLIP process."""
import os
from contextlib import contextmanager
from hashlib import sha256
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

LIMIT = 190 * 1024**2


def demo_trajectory(topology, target):
    """Write the 12-frame demo trajectory from the one-frame demo PDB and return its path."""
    target = Path(target)
    if not target.exists():
        atoms = [line for line in Path(topology).read_text().splitlines(keepends=True)
                 if line.startswith(("ATOM", "HETATM"))]
        models = []
        for model, shift in enumerate((0, 0, 0, 5, 5, 5, 0, 0, 0, 8, 8, 8), 1):
            models.append(f"MODEL     {model:4d}\n")
            for line in atoms:
                if line[17:20].strip() == "E20":
                    line = line[:30] + f"{float(line[30:38]) + shift:8.3f}" + line[38:]
                models.append(line)
            models.append("ENDMDL\n")
        temp = target.with_name(f"{target.name}.{os.getpid()}.tmp")
        temp.write_text("".join(models))
        temp.replace(target)
    return target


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


def filter_contacts(df, frames, types=(), residues=(), distance=None, minimum=None):
    if types:
        df = df[df.type.isin(types)]
    if residues:
        df = df[df.residue.isin(residues)]
    if distance is not None:
        df = df[df.distance_A <= distance]
    if minimum is not None and not df.empty:
        # Same 1-decimal percentage that the diagram, heatmap and tables show.
        counts = df.groupby(["residue", "ligand_atom"]).frame.transform("nunique")
        percent = (counts * 100 / frames).round(1)
        df = df[percent >= minimum]
    return df

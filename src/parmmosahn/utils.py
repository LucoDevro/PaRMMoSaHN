import contextlib
import logging
import os
import re
import platform
import shutil
import gzip
import subprocess
import tempfile
import threading
import click
import gb_io
from collections import deque
from pathlib import Path
from typing import Any
from importlib.resources import as_file, files


logger = logging.getLogger(__name__)


##########  Auxiliary classes  ##################


class ToolExecutionError(Exception):
    pass

class FolderExistsError(FileExistsError):
    pass

class SpecialHelpOrder(click.Group):

    def __init__(self, *args, **kwargs):
        self.help_priorities = {}
        super().__init__(*args, **kwargs)
        

    def list_commands(self, ctx):
        """reorder the list of commands when listing the help"""
        commands = super(SpecialHelpOrder, self).list_commands(ctx)
        return (c[1] for c in sorted(
            (self.help_priorities.get(command, 1), command)
            for command in commands))

    def command(self, *args, **kwargs):
        """Behaves the same as `click.Group.command()` except capture
        a priority for listing command names in help.
        """
        help_priority = kwargs.pop('help_priority', 1)
        help_priorities = self.help_priorities

        def decorator(f):
            cmd = super(SpecialHelpOrder, self).command(*args, **kwargs)(f)
            help_priorities[cmd.name] = help_priority
            return cmd

        return decorator
    
    
    def group(self, *args, **kwargs):
        """Like click.Group.group(), but also accepts help_priority."""
        help_priority = kwargs.pop('help_priority', 1)
        help_priorities = self.help_priorities

        def decorator(f):
            cmd = super(SpecialHelpOrder, self).group(*args, **kwargs)(f)
            help_priorities[cmd.name] = help_priority
            return cmd

        return decorator
    
    
#############  File utils  ################

GENBANK_EXTENSIONS = (".gbff", ".gbk", ".gb", ".gbff.gz", ".gbk.gz", ".gb.gz")
GENBANK_REGEX = re.compile('|'.join([f"{ext}$" for ext in GENBANK_EXTENSIONS]))
FASTA_EXTENSIONS = ('.faa', '.fasta', '.fa', ".faa.gz", ".fasta.gz", ".fa.gz")
FASTA_REGEX = re.compile('|'.join([f"{ext}$" for ext in FASTA_EXTENSIONS]))


def partial_stem(path: Path, disallowed_extensions: list[str]) -> str:
    """Removes any of the disallowed extensions from a filepath, leaving any other one intact."""
    pattern = re.compile('|'.join([f'{ext}$' for ext in disallowed_extensions]))
    return re.sub(pattern, '', path.name)


def atomic_write_text(path: Path, text: str | bytes) -> Path:
    """Write *text* to *path* atomically via a temp file.

    A crash or interrupt mid-write would otherwise leave a truncated file that
    a resumed run could mistake for complete output. Writing to a sibling temp
    file and copying it onto the target is atomic on POSIX, so the
    final path is either the old content or the new content, never a partial.
    """
    if isinstance(text, str):
        text = text.encode()
    
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    gzipped = '.gz' in path.suffixes
    
    fd, tmp = tempfile.mkstemp(dir = path.parent, prefix = f'.{path.name}.', suffix = ".tmp")
    try:
        with os.fdopen(fd, 'wb') as handle:
            if gzipped:
                with gzip.GzipFile(fileobj = handle, mode = 'wb') as gz_handle:
                    gz_handle.write(text)
            else:
                handle.write(text)
        os.replace(tmp, path)
    except Exception:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise
    
    return path
        
        
def safe_init_output_dir(output: Path | str, force: bool = False) -> None:
    output_path = Path(output)
    try:
        output_path.mkdir(parents=True, exist_ok=force)
    except FileExistsError:
        raise FolderExistsError(
            f'Output folder {output_path} already exists! Use --force to overwrite it.'
            )
        
    return None
        
        
def safe_init_output_file(output_file: Path | str, force: bool = False) -> None:
    output_file.parent.mkdir(parents=True, exist_ok=True)
    if output_file.is_file() and not force:
        raise FileExistsError(
            f'Output file {output_file} already exists! Use --force to overwrite it.'
            )
        
    return None


def open_file(file: str | Path, mode: str = 'rt'):
    """
    Open the appropriate file handle for a genome file.
    
    Automatically distinguishes between compressed and uncompressed files based on the file extension.
    
    Args:
        file (str | Path): genome file to open
        mode (str): file mode (text ('t'; default) or binary ('b'))
        
    Returns:
        handle: A file handle to open the genome file
    """
    handler = gzip.open if '.gz' in Path(file).suffixes else open
        
    return handler(file, mode)


###############  Resource management #####################
        
        
def get_default_threads() -> int:
    """Default to 75 % of available CPU cores (minimum 1)."""
    cpus = os.cpu_count()
    return max(1, int(cpus * 0.75)) if cpus else 1


def get_system_resources() -> dict[str, Any]:
    """Best-effort inventory of host CPU, RAM, and OS for run provenance.

    Returns a dict with ``cpu_count``, ``total_ram_gb``, ``available_ram_gb``,
    ``platform``, and ``python_version``. Any field that cannot be probed is
    omitted. Memory is read from ``/proc/meminfo`` on Linux; non-Linux hosts
    will return without memory fields rather than failing.
    """
    info: dict[str, Any] = {
        "platform": platform.platform(),
        "python_version": platform.python_version(),
    }
    cpus = os.cpu_count()
    if cpus is not None:
        info["cpu_count"] = cpus

    meminfo_path = Path("/proc/meminfo")
    if meminfo_path.exists():
        try:
            kv: dict[str, int] = {}
            for line in meminfo_path.read_text().splitlines():
                k, _, rest = line.partition(":")
                tok = rest.strip().split()
                if tok and tok[0].isdigit():
                    kv[k.strip()] = int(tok[0])  # kB
            if "MemTotal" in kv:
                info["total_ram_gb"] = round(kv["MemTotal"] / 1024 / 1024, 2)
            # MemAvailable is more useful than MemFree (accounts for reclaimable cache)
            if "MemAvailable" in kv:
                info["available_ram_gb"] = round(kv["MemAvailable"] / 1024 / 1024, 2)
        except Exception:
            pass

    return info


##############  Process delegation  ################


def run_command(
    cmd: list[str],
    stdout_file: Path | None = None,
    stderr_file: Path | None = None,
    timeout: float | None = None,
) -> str | None:
    """
    Runs an external command robustly with REAL-TIME logging.
    Separates stdout and stderr completely to avoid stream pollution.

    If *timeout* (seconds) is given and the process has not finished in time,
    it is killed and a ``ToolExecutionError`` is raised. ``None`` (the default)
    waits indefinitely. Pass a generous value for long external tools to guard
    against a wedged subprocess hanging the whole pipeline.
    """
    logger.debug(f"Running command: {' '.join(cmd)}")

    captured_stdout: list[str] = []
    # Bound stderr retention: it is only used to build an error message, so a
    # tail is enough. Without this a chatty tool (× parallel strains) could
    # accumulate unbounded output in RAM. stdout is left unbounded because
    # callers consume the return value (e.g. parsing `ppanggolin info`).
    captured_stderr: deque[str] = deque(maxlen=1000)

    def stream_reader(pipe, file_stream, log_func, capture_list):
        """Worker thread function to read streams without blocking."""
        for line in pipe:
            clean_line = line.strip()
            if clean_line:
                if file_stream is None:
                    log_func(f"[{cmd[0]}] {clean_line}")
                    capture_list.append(clean_line)
                else:
                    file_stream.write(line)
                    file_stream.flush()

    # 1. Start the ExitStack
    with contextlib.ExitStack() as stack:
        out_f = stack.enter_context(stdout_file.open("a")) if stdout_file else None
        err_f = stack.enter_context(stderr_file.open("a")) if stderr_file else None

        # 2. INDENT EVERYTHING INSIDE THE EXITSTACK
        try:
            with subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                bufsize=1,
                universal_newlines=True,
            ) as process:

                # Use threads to read both streams concurrently
                t_out = threading.Thread(
                    target=stream_reader,
                    args=(process.stdout, out_f, logger.info, captured_stdout),
                )
                t_err = threading.Thread(
                    target=stream_reader,
                    args=(process.stderr, err_f, logger.debug, captured_stderr),
                )

                t_out.start()
                t_err.start()

                # Wait for process first, THEN wait for threads to finish reading
                try:
                    process.wait(timeout=timeout)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
                    t_out.join()
                    t_err.join()
                    raise ToolExecutionError(
                        f"Tool timed out after {timeout}s and was killed: "
                        f"{' '.join(cmd)}"
                    )
                t_out.join()
                t_err.join()

                if process.returncode != 0:
                    # If it failed, bundle the stderr into the exception
                    err_msg = (
                        "\n".join(captured_stderr)
                        if not stderr_file
                        else f"Check {stderr_file}."
                    )
                    raise subprocess.CalledProcessError(
                        process.returncode, cmd, stderr=err_msg
                    )

            return "\n".join(captured_stdout)

        except subprocess.CalledProcessError as e:
            logger.error(f"Command failed: {' '.join(cmd)}")
            if e.stderr:
                logger.error(f"Standard Error output:\n{e.stderr}")

            error_details = [f"Tool failed with exit code {e.returncode}"]
            if e.stderr:
                error_details.append(f"stderr: {e.stderr.strip()}")
            elif stderr_file is not None:
                error_details.append(f"see stderr log at {stderr_file}")

            raise ToolExecutionError("; ".join(error_details)) from e

        except FileNotFoundError as e:
            # Executable not on PATH — surface as the contract error every
            # caller already expects, not a raw FileNotFoundError traceback.
            raise ToolExecutionError(
                f"Tool not found: {cmd[0]!r} — is it installed and on PATH?"
            ) from e

        except OSError as e:
            raise ToolExecutionError(f"Failed to launch {cmd[0]!r}: {e}") from e
            
            
############  File parsing  ##############


def extract_proteome_from_gbff(gbff_path: Path, output_faa_path: Path) -> Path:
    """
    Extracts translated CDS features from a GenBank flat file into a FASTA file.
    """
    if output_faa_path.exists():
        logger.warning(
            f"Proteome Fasta already exists at {output_faa_path}. Skipping extraction."
        )
        return output_faa_path

    try:
        lines = []
        with open_file(gbff_path, 'rb') as genbank_handle:
            for record in gb_io.iter(genbank_handle):
                for feature in record.features:
                    if feature.kind == 'CDS':
                        protein_id = None
                        sequence = None
                        for qualifier in feature.qualifiers:
                            match qualifier.key:
                                case 'protein_id':
                                    protein_id = qualifier.value
                                case 'translation':
                                    sequence = qualifier.value
                                case _:
                                    continue
                            if protein_id and sequence:
                                lines.append(f">{protein_id}")
                                lines.append(sequence)
                                break
        if not lines:
            logger.warning(f"No CDS translations found in {gbff_path}!")
        
        atomic_write_text(output_faa_path, '\n'.join(lines))
        
        logger.debug(f"Successfully extracted {len(lines)} proteins in {output_faa_path}")
    
    except Exception as e:
        logger.error(f"Failed to extract proteome Fasta from {gbff_path}: {e}")
        raise

    return output_faa_path


def extract_gene_id_mapping(gbff_path: Path, output_tsv: Path) -> Path:
    """Build a protein_id → NCBI RefSeq accession mapping from a GenBank file.

    Parses CDS features and extracts ``db_xref`` entries that start with
    ``RefSeq:``.  Writes a two-column TSV (protein_id \\t refseq_accession).
    """
    try:
        mapping: dict[str, str] = {}
        with open_file(gbff_path, "rb") as handle:
            for record in gb_io.iter(handle):
                for feature in record.features:
                    if feature.kind == 'CDS':
                        protein_id = None
                        refseq_id = None
                        for qualifier in feature.qualifiers:
                            match qualifier.key:
                                case 'protein_id':
                                    protein_id = qualifier.value
                                case 'db_xref':
                                    xref = qualifier.value
                                    if xref.startswith("RefSeq:"):
                                        refseq_id = xref.split(":", 1)[1]
                                    else:
                                        continue
                                case _:
                                    continue
                            if protein_id and refseq_id:
                                mapping[protein_id] = refseq_id
                                break
    
        lines = [f'{k}\t{v}' for k,v in mapping.items()]
        atomic_write_text(output_tsv, "\n".join(lines))
        
        logger.debug(f"Gene ID mapping: {len(mapping)} RefSeq accessions from {gbff_path.name}")
        
    except Exception as e:
        logger.error(f"Failed to extract gene ID mapping from {gbff_path}: {e}")
        raise

    return output_tsv


############  Environment interaction  #############


def check_bundled_data() -> dict[str, dict[str, Any]]:
    """Verify that runtime-required TSV lookup tables are reachable.

    Each entry of the form ``{found: bool, size_bytes: int | None,
    rows: int | None, path: str | None}``. Catches the failure mode where
    a wheel is installed but a ``package-data`` / ``MANIFEST.in`` entry
    is missing — the rest of the pipeline then runs until the first
    annotation step before crashing with ``FileNotFoundError``. Running
    ``parmmosahn doctor`` after install surfaces this before any
    pipeline work is done.
    """
    required = (
        "mnxr_to_rhea.tsv",
        "seed_to_rhea.tsv",
        "seed_to_bigg.tsv",
        "seed_rxn_to_bigg.tsv",
    )
    results: dict[str, dict[str, Any]] = {}
    for name in required:
        info: dict[str, Any] = {
            "found": False,
            "size_bytes": None,
            "rows": None,
            "path": None,
        }
        try:
            resource = files("parmmosahn.data").joinpath(name)
            with as_file(resource) as path:
                if path.is_file():
                    info["found"] = True
                    info["size_bytes"] = path.stat().st_size
                    info["path"] = str(path)
                    # Row count is a cheap sanity check against truncation.
                    with path.open("rb") as fh:
                        info["rows"] = sum(1 for _ in fh)
        except (FileNotFoundError, ModuleNotFoundError):
            pass
        results[name] = info
        
    return results


def check_environment() -> dict[str, dict[str, str | bool | None]]:
    """Check for required external tools.

    Probes each tool with its ``--version`` flag (30 s timeout to accommodate
    Python-based tools like PPanGGOLiN that have slow startup import times).

    Returns:
        Nested dict of ``{tool_name: {found: bool, version: str | None, path: str | None}}``.
    """
    tools: dict[str, list[str]] = {
        "ppanggolin": ["ppanggolin", "--version"],
        "gapseq": ["gapseq", "-v"],
        "diamond": ["diamond", "--version"],
    }
    
    def _extract_version(output: str) -> str:
        """Return the first line that looks like a version string, else the first non-empty line."""
        lines = [l.strip() for l in output.splitlines() if l.strip()]
        # Prefer a line that contains a semver-like pattern (e.g. '2.2.6', 'v1.4.2')
        version_pattern = re.compile(r"\bv?\d+\.\d+")
        for line in lines:
            if version_pattern.search(line):
                return line
        return lines[0] if lines else "unknown"

    results: dict[str, dict[str, str | bool | None]] = {}

    for name, version_cmd in tools.items():
        path = shutil.which(name)
        if path is None:
            results[name] = {"found": False, "version": None, "path": None}
            continue
        try:
            proc = subprocess.run(
                version_cmd,
                capture_output=True,
                text=True,
                timeout=30,
            )
            combined = proc.stdout + proc.stderr
            version: str | None = _extract_version(combined)
        except Exception:
            version = "unknown"
        results[name] = {"found": True, "version": version, "path": path}

    return results


import logging
import shutil
from pathlib import Path
from functools import partial
from tqdm.contrib.concurrent import thread_map

from parmmosahn.utils import (
    open_file,
    ToolExecutionError,
    atomic_write_text,
    run_command,
    GENBANK_EXTENSIONS
    )


logger = logging.getLogger(__name__)


def get_genbank_files(genomes_dir: Path) -> list[Path]:
    """Find supported GenBank files by file extension directly inside a directory.

    Args:
        genomes_dir (Path): Directory to search.

    Returns:
        list[Path]: Supported files
    """
    files: list[Path] = []
    for ext in GENBANK_EXTENSIONS:
        files.extend(genomes_dir.glob(f'*{ext}'))
        
    return files


def clean_genbank_files(genomes_dir: Path, cleaned_dir: Path, threads: int) -> list[Path]:
    """Prepare GenBank files for PPanGGOLiN without modifying source files.

    Files containing a right single quotation mark are copied to
    ``cleaned_dir`` with that character removed; unchanged files are referenced
    from their original locations.

    Args:
        genomes_dir (Path): Directory containing the source GenBank files.
        cleaned_dir (Path): Directory for copies of files that needed cleaning.
        threads (int): Number of threads to allocate.

    Returns:
        list[Path]: Input paths ready for PPanGGOLiN, or an empty list when no
            supported GenBank files are found.

    Raises:
        Exception: Propagates errors raised while reading a GenBank file.
    """
    def _clean_one_genbank_file(gb_path: Path, cleaned_dir: Path) -> tuple[Path, bool]:
        """Read one GenBank file and copy and clean it only if required.

        Args:
            gb_path (Path): Source GenBank file.
            cleaned_dir (Path): Directory for a potential cleaned copy.

        Returns:
            tuple[Path, bool]: Resulting file path and whether it is a cleaned copy.
        """
        try:
            with open_file(gb_path) as gb_handle:
                content = gb_handle.read()
        except Exception as e:
            logger.error(f"Error reading {gb_path}: {e}.")
            raise

        if "’" in content:
            cleaned_dir.mkdir(parents=True, exist_ok=True)
            cleaned_path = cleaned_dir / gb_path.name
            atomic_write_text(cleaned_path, content.replace("’", ""))
            result_path = cleaned_path
            cleaned = True
        else:
            result_path = gb_path
            cleaned = False
            
        return result_path, cleaned
    
    logger.debug(
        f"Checking for problematic characters in GenBank files in {genomes_dir}..."
    )
    gb_files = get_genbank_files(genomes_dir)

    if not gb_files:
        logger.error(f"No Genbank files found in {genomes_dir}.")
        return []
    
    results = thread_map(partial(_clean_one_genbank_file, 
                                 cleaned_dir = cleaned_dir
                                 ),
                         gb_files,
                         max_workers = threads,
                         leave = False)
    gb_paths, cleaned = map(list, zip(*results))
    
    n_cleaned = sum(cleaned)
    n_originals = len(gb_files) - n_cleaned
    if n_cleaned:
        logger.debug(
            f"Wrote {n_cleaned} cleaned GenBank file(s) in {cleaned_dir}. "
            f"{n_originals} originals were left untouched."
        )
        
    return gb_paths


def create_annotations_list(paths: list[Path], output_list: Path) -> int:
    """Generate the annotation batch file for PPanGGOLiN.

    Each line contains a file name followed by its resolved path, separated
    by a tab.

    Args:
        paths (list[Path]): GenBank files to include.
        output_list (Path): Destination batch text file.

    Returns:
        int: Size of the annotation batch.
    """
    logger.debug(f"Generating annotations list at {output_list}...")

    with output_list.open("w", encoding="utf-8") as f:
        lines = [f"{gb.name}\t{gb.resolve()}\n" for gb in paths]
        f.writelines(lines)
        
    return len(lines)


def build_pangenome(
    genomes_dir: str | Path,
    output_dir: str | Path,
    label: str,
    cluster_id: float = 0.80,
    cluster_cov: float = 0.60,
    threads: int = 1,
    add_all: bool = False,
    occurrence: float | None = None,
    force: bool = False,
) -> Path:
    """
    Run PPanGGOLiN to cluster genomes and export protein family representatives.

    Args:
        genomes_dir (str | Path): Directory containing input GenBank files.
        output_dir (str | Path): Directory for PPanGGOLiN output and logs.
        label (str): Label used for the exported FASTA.
        cluster_id (float): Minimum identity threshold for gene-family
            clustering.
        cluster_cov (float): Minimum coverage threshold for clustering.
        threads (int): Number of threads to be allocated by PPanGGOLiN.
        add_all (bool): Export all families instead of only soft-core families.
        occurrence (float | None): Optional strictly positive soft-core occurrence
            threshold ``(<= 1)``. Defaults to ``2 / number of genomes``.
        force (bool): Allow writing into an existing output directory.

    Returns:
        Path: Exported, compressed representative-protein FASTA file.

    Raises:
        ToolExecutionError: If no input genomes are staged, the expected FASTA
            is missing, or PPanGGOLiN exports no qualifying families.
        ValueError: If ``occurrence`` is not a valid number.
    """
    genomes_dir = Path(genomes_dir)
    output_dir = Path(output_dir)
    
    annotations_list = output_dir / "annotations.list"
    h5_db = output_dir / "pangenome.h5"
    ppanggolin_log = output_dir / "ppanggolin.log"

    # Step 1: Pre-process inputs (non-destructive: any file needing cleaning is
    # copied into cleaned_genomes/ and the user's originals are left untouched).
    logger.info('Preprocessing genome files')
    cleaned_dir = output_dir / "cleaned_genomes"
    gb_files = clean_genbank_files(genomes_dir, cleaned_dir, threads)
    nb_genomes = create_annotations_list(gb_files, annotations_list)
    
    # Stop if no genomes have been found ready
    if nb_genomes < 1:
        raise ToolExecutionError(
            "No valid genomes were staged for the pangenome construction."
        )

    # Step 2: Annotate (Build DB)
    logger.info('Setting up annotated genome database')
    annotate_cmd = [
        "ppanggolin", "annotate",
        "-f",
        "--anno", str(annotations_list),
        "-o", str(output_dir),
        "-c", str(threads),
    ]
    run_command(annotate_cmd, stdout_file=ppanggolin_log)

    # Step 3: Cluster
    logger.info("Clustering gene families")
    cluster_cmd = [
        "ppanggolin", "cluster",
        "-f",
        "-p", str(h5_db),
        "--identity", str(cluster_id),
        "--coverage", str(cluster_cov),
        "-c", str(threads),
    ]
    run_command(cluster_cmd, stdout_file=ppanggolin_log)

    # Step 4: Calculate occurrence threshold
    # Users can override this if they want a different fraction.
    if occurrence is not None:
        if not 0.0 < occurrence <= 1.0:
            raise ValueError(
                f"Occurrence must be a strictly positive number between 0 and 1. "
                f"I got {occurrence}."
            )
        occurrence_threshold = round(occurrence, 5)
        logger.info(
            f"Setting user-provided occurrence threshold: {occurrence_threshold}."
        )
    else:
        occurrence_threshold = round(2 / nb_genomes, 5)
        logger.info(
            f"Setting autodetermined occurrence threshold: {occurrence_threshold}."
        )

    partitions = "all" if add_all else "softcore"

    # Step 5: Export representatives FASTA
    logger.info("Extracting protein family representatives")
    fasta_cmd = [
        "ppanggolin", "fasta",
        "-f",
        "-p", str(h5_db),
        "-o", str(output_dir),
        "--prot_families", partitions,
        "--soft_core", str(occurrence_threshold),
        '--compress',
    ]
    run_command(fasta_cmd, stdout_file=ppanggolin_log)

    # Step 6: Validate, then rename the final output file
    logger.info("Checking results")
    extracted_fasta = output_dir / f"{partitions}_protein_families.faa.gz"
    final_fasta = output_dir / f"{label}.faa.gz"

    if not extracted_fasta.exists():
        raise ToolExecutionError(
            f"Expected output file {extracted_fasta} was not generated."
        )
        
    # Guard against a degenerate representatives set (e.g. a threshold that admits no
    # family): an empty FASTA would otherwise flow silently into build_pan_model
    # and fail much later with a confusing error. Counted by streaming so a large
    # "all" proteome is not read into memory.
    with open_file(extracted_fasta) as fh:
        n_families = len([line for line in fh if line.startswith(">")])
    if n_families == 0:
        raise ToolExecutionError(
            f"PPanGGOLiN produced an empty protein-family FASTA "
            f"({extracted_fasta.name}) at occurrence threshold {occurrence_threshold}: "
            f"no families met the threshold. Try a smaller --occurrence value."
        )

    shutil.move(extracted_fasta, final_fasta)
    
    # Step 7: Make a DIAMOND database for the representatives protein FASTA.
    logger.info("Building DIAMOND database from pangenome representatives")
    db_label = output_dir / final_fasta.name.replace('.faa.gz', '')
    run_command([
        "diamond", "makedb", 
        "--in", str(final_fasta), 
        "-d", str(db_label)
        ])
    
    logger.info(
        f"Pangenome construction complete ({n_families} families)! "
        f"Representatives saved to: {final_fasta}"
    )

    return final_fasta

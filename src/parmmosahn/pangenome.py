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
    """Helper to find all genbank extensions."""
    files: list[Path] = []
    for ext in GENBANK_EXTENSIONS:
        files.extend(genomes_dir.glob(f'*{ext}'))
        
    return files


def clean_genbank_files(genomes_dir: Path, cleaned_dir: Path, threads: int) -> list[Path]:
    """Return the GenBank files to feed PPanGGOLiN, cleaning curly apostrophes.

    Non-destructive: files that need cleaning are rewritten as copies in
    *work_dir* and the user's originals in *genomes_dir* are never modified.
    Clean files are returned by their original path (no copy is made). If
    *work_dir* is ``None`` no copies are written and the original paths are
    returned unchanged.
    """
    def _clean_one_genbank_file(gb_path: Path, cleaned_dir: Path) -> bool:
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
    
    logger.info(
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
        logger.info(
            f"Wrote {n_cleaned} cleaned GenBank file(s) in {cleaned_dir}. "
            f"{n_originals} originals were left untouched."
        )
        
    return gb_paths


def create_annotations_list(
    paths: list[Path], output_list: Path) -> int:
    """Generate the annotation batch file for PPanGGOLiN.

    Turns a list of paths into a text file with every path on a separate line.
    
    Returns the number of files included in the annotation batch file.
    """
    logger.info(f"Generating annotations list at {output_list}...")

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
    add_small: bool = False,
    occurrence: float | None = None,
    force: bool = False,
) -> Path:
    """
    Executes the PPanGGOLiN pipeline to build a pangenome and extract the included gene families.

    Args:
        genomes_dir: Directory containing input .gbff files.
        output_dir: Directory where PPanGGOLiN will write its output.
        label: Name label for the final fasta file (e.g., 'clostridiales').
        cluster_id: Identity threshold for clustering.
        cluster_cov: Coverage threshold for clustering.
        threads: Number of CPU threads to use.
        tmp_dir: Optional temporary directory for heavy clustering operations.
        add_small: If True, export *all* gene families
        occurrence: Value in (0, 1] to override the default 2/n_genomes
             gene family occurrence threshold.
        force: If True, force overwriting any existing output

    Returns:
        Path to the exported protein-family FASTA: only included families by
        default, or the full pangenome proteome when ``add_small`` is set.
    """
    genomes_dir = Path(genomes_dir)
    output_dir = Path(output_dir)
    
    annotations_list = output_dir / "annotations.list"
    h5_db = output_dir / "pangenome.h5"
    ppanggolin_log = output_dir / "ppanggolin.log"

    # Step 1: Pre-process inputs (non-destructive: any file needing cleaning is
    # copied into cleaned_genomes/ and the user's originals are left untouched).
    cleaned_dir = output_dir / "cleaned_genomes"
    gb_files = clean_genbank_files(genomes_dir, cleaned_dir, threads)
    no_genomes = create_annotations_list(gb_files, annotations_list)
    
    # Stop if no genomes have been found ready
    if no_genomes < 1:
        raise ToolExecutionError(
            "No valid genomes were staged for the pangenome construction."
        )

    # Step 2: Annotate (Build DB)
    logger.info("Running PPanGGOLiN annotate...")
    annotate_cmd = [
        "ppanggolin",
        "annotate",
        "-f",
        "--anno",
        str(annotations_list),
        "-o",
        str(output_dir),
        "-c",
        str(threads),
    ]
    run_command(annotate_cmd, stdout_file=ppanggolin_log)

    # Step 3: Cluster
    logger.info("Running PPanGGOLiN cluster...")
    cluster_cmd = [
        "ppanggolin",
        "cluster",
        "-f",
        "-p",
        str(h5_db),
        "--identity",
        str(cluster_id),
        "--coverage",
        str(cluster_cov),
        "-c",
        str(threads),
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
            f"Using user-provided occurrence threshold: {occurrence_threshold}."
        )
    else:
        occurrence_threshold = round(2 / no_genomes, 5)
        logger.info(
            f"Using autodetermined occurrence threshold: {occurrence_threshold}."
        )

    partitions = "all" if add_small else "softcore"

    # Step 5: Export representatives FASTA
    logger.info("Extracting representative protein families...")
    fasta_cmd = [
        "ppanggolin",
        "fasta",
        "-f",
        "-p",
        str(h5_db),
        "-o",
        str(output_dir),
        "--prot_families",
        partitions,
        "--soft_core",
        str(occurrence_threshold),
        '--compress',
    ]
    run_command(fasta_cmd, stdout_file=ppanggolin_log)

    # Step 6: Validate, then rename the final output file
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
        n_families = len((line for line in fh if line.startswith(">")))
    if n_families == 0:
        raise ToolExecutionError(
            f"PPanGGOLiN produced an empty protein-family FASTA "
            f"({extracted_fasta.name}) at occurrence threshold {occurrence_threshold}: "
            f"no families met the threshold. Try a smaller --occurrence value."
        )

    shutil.move(extracted_fasta, final_fasta)
    logger.info(
        f"Pangenome construction complete ({n_families} families)! "
        f"File saved to: {final_fasta}"
    )

    return final_fasta

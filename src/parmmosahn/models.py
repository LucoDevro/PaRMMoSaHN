import logging
import shutil
import re
from tqdm import tqdm
from tqdm.contrib.concurrent import thread_map
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import polars as pl

from parmmosahn.utils import (
    ToolExecutionError,
    atomic_write_text,
    open_file,
    extract_gene_id_mapping,
    extract_proteome_from_gbff,
    run_command,
    safe_init_output_dir,
    GENBANK_EXTENSIONS,
    GENBANK_REGEX,
    FASTA_EXTENSIONS,
    FASTA_REGEX,
    partial_stem,
)

logger = logging.getLogger(__name__)


def clean_fasta_file(fasta_path: Path, output_path: Path | None = None) -> Path:
    """
    Clean a FASTA file by:
    1. Truncating headers at the first space (descriptions break gapseq's regex).
    2. Stripping trailing ``*`` stop codons that PPanGGOLiN adds to representative
       sequences (these make R/Biostrings report thousands of "invalid one-letter
       sequence codes" during gapseq BLAST).
    3. Removing the U+2019 right single quote left by some upstream tools.

    If ``output_path`` is given, the cleaned FASTA is written there and
    ``fasta_path`` is left untouched. Otherwise, the file is cleaned in place.
    The write is atomic.

    Args:
        fasta_path (Path): Source FASTA file, optionally gzip-compressed.
        output_path (Path | None): Optional destination for the cleaned file.

    Returns:
        Path: Path to the cleaned FASTA.

    Raises:
        Exception: Propagates an error while reading or writing the FASTA file.
    """
    dest = Path(output_path) if output_path is not None else fasta_path
    logger.debug(f"Cleaning formatting for {fasta_path.name}...")
    try:
        with open_file(fasta_path) as handle:
            lines = handle.readlines()
    except Exception as e:
        logger.error(f"Error reading {fasta_path}: {e}")
        raise

    cleaned_lines = []
    for line in lines:
        line = line.rstrip()
        if line.startswith(">"):
            # Keep only the pure ID (e.g. >AEP89073.1)
            line = line.split()[0]
        else:
            line = line.rstrip("*") # Remove stop codon asterisks

        line = line.replace("’", "")

        cleaned_lines.append(line)

    atomic_write_text(dest, "\n".join(cleaned_lines))
    logger.debug(f"Cleaned {fasta_path.name}.")
    
    return dest


def build_pan_model(
    pangenome_fasta: str | Path,
    output_dir: str | Path,
    blast_sens: int = 150,
    threads: int = 14,
    gapseq_database: str | Path | None = None,
    force: bool = False,
) -> Path:
    """
    Run gapseq pathway and transporter searches on a pangenome representatives FASTA.

    Args:
        pangenome_fasta (str | Path): PPanGGOLiN representative proteins FASTA.
        output_dir (str | Path): Directory for gapseq output and logs.
        blast_sens (int): gapseq bitscore/sensitivity setting.
        threads (int): Number of threads to be allocated by gapseq.
        gapseq_database (str | Path | None): Optional custom gapseq database path.
        force (bool): Allow writing into an existing output directory.

    Returns:
        Path: Resolved output directory containing the newly constructed panmodel.

    Raises:
        FileNotFoundError: If the input FASTA does not exist.
    """
    fasta_path = Path(pangenome_fasta).resolve()
    out_dir = Path(output_dir).resolve()

    if not fasta_path.exists():
        raise FileNotFoundError(f"Pangenome FASTA not found at: {fasta_path}")
        
    # 1. Prepare input
    cleaned_fasta = clean_fasta_file(fasta_path)

    # 2a. Find homology-supported reactions
    find_cmd = [
        "gapseq", "find",
        "-p", "all",
        "-v", "1",
        "-j",
        "-O",
        '-M', 'prot',
        '-A', 'diamond',
        "-b", str(blast_sens),
        "-f", str(out_dir),  # Gapseq output directory
        "-K", str(threads),
    ]
    if gapseq_database:
        find_cmd.extend([
            '-D', str(gapseq_database),
            ])
    find_cmd.append(str(cleaned_fasta))

    logger.info(
        "Finding reactions. This may take a while..."
    )
    run_command(find_cmd,
                stdout_file=out_dir / "gapseq_find.log",
                stderr_file=out_dir / "gapseq_find.err")
    
    # 2b. Find homology-supported transporters
    transport_cmd = [
        "gapseq", "find-transport",
        '-v', '1',
        "-K", str(threads),
        "-b", str(blast_sens),
        "-M", "prot",
        "-f", str(out_dir),
        '-A', 'diamond',
        str(cleaned_fasta),
    ]
    logger.info(
        "Finding transporters. This may also take a while..."
    )
    run_command(
        transport_cmd,
        stdout_file=out_dir / "gapseq_trans.log",
        stderr_file=out_dir / "gapseq_trans.err",
    )
    
    logger.info(f"Panmodel generation complete! Results saved in {out_dir}")

    return out_dir


def filter_reaction_table(
    pan_reaction_table_file: Path, strain_blast_hits_file: Path, output_file: Path
) -> None:
    """
    Keep panmodel reactions whose representative proteins match a protein in 
    the new strain.

    For each query, the best-scoring match is retained per pathway and database
    hit, and the filtered table is written in gapseq-compatible TSV format.

    Args:
        pan_reaction_table_file (Path): Panmodel reaction table from gapseq.
        strain_blast_hits_file (Path): DIAMOND tabular homology results for the new strain.
        output_file (Path): Destination path for the filtered reaction table.
    """
    logger.debug(f"Filtering reactions based on {strain_blast_hits_file.name}")

    # 1. Setup LazyFrame for Blast Hits
    blast_cols = [
        "Query",
        "Target",
        "drop1",
        "drop2",
        "drop3",
        "drop4",
        "drop5",
        "drop6",
        "drop7",
        "drop8",
        "drop9",
        "Repr. bitscore",
    ]

    # FIX: Added quote_char=None to prevent stray quotes from breaking chunk parsing
    lf_blast = (
        pl.scan_csv(
            strain_blast_hits_file,
            separator="\t",
            has_header=False,
            new_columns=blast_cols,
            quote_char=None,
        )
        .select(["Query", "Target", "Repr. bitscore"])
        .unique(subset=["Query"], keep="first")
    )

    # 2. Setup LazyFrame for Pan-model Reactions
    df_pan = pl.read_csv(
        pan_reaction_table_file,
        separator="\t",
        comment_prefix="#",
        quote_char=None,
        truncate_ragged_lines=True,
        infer_schema_length=10000,
    )
    lf_pan = df_pan.lazy()

    # 3. Perform the joins and complex filtering lazily
    lf_filtered = (
        lf_blast.join(lf_pan, left_on="Target", right_on="stitle", how="inner") # Join with homology matches
        .unique(subset=["Query", "Target", "rxn", "pathway"], keep="first") # Ensure only one query-target pair per reaction set
        .sort("Repr. bitscore", descending=True) # Sort by descending bitscore
        .unique(subset=["Query", "pathway", "dbhit"], keep="first") # Pick the first and thus best-scoring match
        .sort("Query") # Sort nicely by query
        .with_columns(pl.col("Query").alias("stitle")) # Overwrite the stitle column with the matched proteins
        .drop(["Query", "Target", "Repr. bitscore"]) # Drop the remaining columns originally from the match table
    )

    # 4. Trigger execution graph and stream to disk
    # FIX: Added quote_style="never" to ensure safe output for gapseq
    lf_filtered.collect().write_csv(
        output_file, separator="\t", null_value="NA", quote_style="never"
    )
    
    return None


def filter_transporter_table(
    pan_transporter_table_file: Path, strain_blast_hits_file: Path, output_file: Path
) -> None:
    """
    Keep panmodel transporters whose representative proteins match a protein in
    the new strain.

    For each query, the best-scoring match per transporter is retained and the
    filtered table is written in gapseq-compatible TSV format.

    Args:
        pan_transporter_table_file (Path): Panmodel transporter table from gapseq.
        strain_blast_hits_file (Path): DIAMOND tabular homology results for the new strain.
        output_file (Path): Destination path for the filtered transporter table.
    """
    logger.debug(f"Filtering transporters based on {strain_blast_hits_file.name}")
    
    # 1. Setup LazyFrame for Blast Hits
    blast_cols = [
        "Query",
        "Target",
        "drop1",
        "drop2",
        "drop3",
        "drop4",
        "drop5",
        "drop6",
        "drop7",
        "drop8",
        "drop9",
        "Repr. bitscore",
    ]

    # FIX: Added quote_char=None to prevent stray quotes from breaking chunk parsing
    lf_blast = (
        pl.scan_csv(
            strain_blast_hits_file,
            separator="\t",
            has_header=False,
            new_columns=blast_cols,
            quote_char=None,
        )
        .select(["Query", "Target", "Repr. bitscore"])
        .unique(subset=["Query"], keep="first")
    )
    
    # 2. Setup LazyFrame for Pan-model Reactions
    df_pan_trans = pl.read_csv(
        pan_transporter_table_file,
        separator="\t",
        comment_prefix="#",
        quote_char=None,
        truncate_ragged_lines=True,
        infer_schema_length=10000,
    )
    lf_pan_trans = df_pan_trans.lazy()
    
    # 3. Perform the joins and complex filtering lazily
    lf_filtered = (
        lf_blast.join(lf_pan_trans, left_on="Target", right_on="stitle", how="inner") # Join with homology matches
        .unique(subset=["Query", "Target", "rea"], keep="first") # Ensure only one query-target pair per transporter set
        .sort("Repr. bitscore", descending=True) # Sort by descending bitscore
        .unique(subset=["Query", "rea"], keep="first") # Pick the first and thus best-scoring match
        .sort("Query") # Sort nicely by query
        .rename({"Query": "stitle"}) # Overwrite the stitle column with the matched proteins
        .drop(["Target", "Repr. bitscore"]) # Drop the remaining columns originally from the match table
    )

    # 4. Trigger execution graph and stream to disk
    # FIX: Added quote_style="never" to ensure safe output for gapseq
    lf_filtered.collect().write_csv(
        output_file, separator="\t", null_value="NA", quote_style="never"
    )
    
    return None


def _process_single_strain(
    genome: Path,
    models_workdir: Path,
    matches_dir: Path,
    db_file: Path,
    panmodel_rxn_table: Path,
    panmodel_transp_table: Path,
    medium_file: Path | None,
    strain_bits: int,
    pan_bits: int,
    biomass: str,
    threads_per_strain: int,
) -> str:
    """Project the panmodel onto one new strain and create a new SBML model.

    The workflow searches the strain proteome against the pangenome representatives,
    filters reaction and transporter tables from the panmodel, drafts a model, and
    optionally gapfills it with the supplied medium.

    Args:
        genome (Path): Prepared strain protein FASTA.
        models_workdir (Path): Working directory for this strain's files.
        matches_dir (Path): Directory for DIAMOND results.
        db_file (Path): DIAMOND database built from pangenome representative proteins.
        panmodel_rxn_table (Path): Panmodel reaction table.
        panmodel_transp_table (Path): Panmodel transporter table.
        medium_file (Path | None): Optional gap-filling medium CSV file.
        strain_bits (int): Minimum DIAMOND bitscore for strain matches.
        pan_bits (int): Minimum gapseq bitscore used for panmodel construction.
        biomass (str): gapseq biomass template.
        threads_per_strain (int): Threads allocated to process this one strain.

    Returns:
        str: Sanitized strain name used for the model filename.

    Raises:
        ToolExecutionError: If gapseq failed to produce the expected SBML model file.
    """
    strain_name0 = partial_stem(genome, FASTA_EXTENSIONS)
    strain_name = re.sub(r'[:.-]', '_', strain_name0)
    if strain_name != strain_name0:
        logger.warning(f"Strain {strain_name0} has invalid characters in its name (:.-)."
                       "These have been replaced by _, but verify whether your strain names are still unique.")
        
    logger.debug(f'Projecting model for {strain_name0}')
    
    strain_dir = models_workdir / strain_name
    strain_dir.mkdir(exist_ok=True)

    log_out = strain_dir / "log.log"
    log_err = strain_dir / "log.err"

    # 3a. Diamond Blastp
    match_file = matches_dir / f"{strain_name}.tsv"
    run_command(
        [
            "diamond", "blastp",
            "-d", str(db_file),
            "-q", str(genome),
            "-o", str(match_file),
            "--min-score", str(strain_bits),
            "-p", str(threads_per_strain),
        ]
    )

    # 3b. Filter Panmodel reaction table
    filtered_rxn_tbl = strain_dir / "filtered-Reactions.tbl"
    filter_reaction_table(panmodel_rxn_table, match_file, filtered_rxn_tbl)

    # 3c. Filter Panmodel transporter table
    filtered_transp_tbl = strain_dir / 'filtered-Transporters.tbl'
    filter_transporter_table(panmodel_transp_table, match_file, filtered_transp_tbl)

    # 3d. Draft Model
    run_command(
        [
            "gapseq", "draft",
            "-r", str(filtered_rxn_tbl),
            "-t", str(filtered_transp_tbl),
            "-n", strain_name,
            "-b", biomass,
            "-u", str(pan_bits),
            "-f", str(strain_dir),
        ],
        stdout_file=log_out,
        stderr_file=log_err,
    )

    # 3e. Gapfill Model (or pass through the draft model)
    draft_xml = strain_dir / f"{strain_name}-draft.xml"
    draft_rds = draft_xml.with_suffix('.RDS')
    xml_file = strain_dir / f"{strain_name}.xml"
    
    if medium_file:
        run_command(
            [
                "gapseq", "fill",
                "-q",
                "-m", str(draft_rds),
                "-n", str(medium_file),
                "-f", str(strain_dir),
            ],
            stdout_file=log_out,
            stderr_file=log_err,
        )
    
    else:
        shutil.copy(draft_xml, xml_file)
        
    # Remove intermediate model
    if draft_xml.exists():
        draft_xml.unlink()
        logger.debug(f"Removed intermediate draft model {draft_xml.name}")

    # Check whether the model is on disk. gapseq `fill` can exit cleanly
    # without producing an XML on degenerate input.
    if not xml_file.exists():
        raise ToolExecutionError(
            f"gapseq produced no model for {strain_name} "
            f"(expected {xml_file.name})."
        )

    return strain_name


def _prepare_fasta(faa: Path, proteomes_dir: Path) -> tuple[Path, bool]:
    """Copy and clean a protein FASTA for strain projection.

    Args:
        faa (Path): Source protein FASTA.
        proteomes_dir (Path): Staging directory for prepared proteomes.

    Returns:
        tuple[Path, bool]: Staged path and whether preparation succeeded.
    """
    try:
        out_faa = proteomes_dir / faa.name
        if not out_faa.exists():
            shutil.copy(faa, out_faa)
        clean_fasta_file(out_faa)
    except Exception:  # a single bad genome must not abort prep
        logger.error(f"Skipping {faa.name}: genome preparation failed")
        return (out_faa, False)
    
    return (out_faa, True)


def _prepare_genbank(gbff: Path, proteomes_dir: Path) -> tuple[Path, bool]:
    """Extract a protein FASTA from a Genbank file and clean it. Extract a
    gene ID mapping table linking protein IDs to any NCBI Protein crossreffed
    ID included in the Genbank metadata. This mapping table can be used for
    model polishing.

    Args:
        gbff (Path): Source GenBank file.
        proteomes_dir (Path): Staging directory for prepared proteomes and ID mappings.

    Returns:
        tuple[Path, bool]: Extracted FASTA path and whether preparation succeeded.
    """
    gbff_stem = partial_stem(gbff, GENBANK_EXTENSIONS)
    try:
        out_faa = proteomes_dir / f"{gbff_stem}.faa.gz"
        extract_proteome_from_gbff(gbff, out_faa)
        clean_fasta_file(out_faa)
        # Build Bakta protein_id → NCBI RefSeq mapping for annotation enrichment
        mapping_tsv = proteomes_dir / f"{gbff_stem}.gene_mapping.tsv"
        if not mapping_tsv.exists():
            extract_gene_id_mapping(gbff, mapping_tsv)
    except Exception:  # a single bad genome must not abort prep
        logger.error(f"Skipping {gbff.name}: genome preparation failed")
        return (out_faa, False)
    
    return (out_faa, True)


def derive_strain_models(
    genomes_dir: str | Path,
    pangenome_fasta: str | Path,
    panmodel_rxn_table: str | Path,
    panmodel_transp_table: str | Path,
    output_dir: str | Path,
    medium_file: str | Path | None,
    strain_bits: int = 150,
    pan_bits: int = 150,
    biomass: str = "pos",
    threads: int = 14,
    parallel_strains: int = 1,
    force: bool = False,
) -> Path:
    """
    Project a panmodel onto new strains supplied as GenBank or protein FASTAs.

    GenBank inputs are converted to protein FASTAs first, while protein FASTAs are
    staged directly. Each prepared proteome is searched against the panmodel using
    DIAMOND and then a model is drafted from panmodel reactions with a homolog in 
    the new strain, and optionally gapfilled with gapseq.

    Args:
        genomes_dir (str | Path): Directory containing the new strains' GenBank or FASTA
            files.
        pangenome_fasta (str | Path): Representative proteins used to build
            the DIAMOND database.
        panmodel_rxn_table (str | Path): gapseq panmodel reaction table.
        panmodel_transp_table (str | Path): gapseq panmodel transporter table.
        output_dir (str | Path): Destination folder for models and intermediate files.
        medium_file (str | Path | None): Optional medium CSV used for gap-filling.
        strain_bits (int): Minimum strain-match bitscore.
        pan_bits (int): Minimum bitscore used for panmodel construction.
        biomass (str): gapseq biomass template.
        threads (int): Threads to allocate for parallel processing.
        parallel_strains (int): Number of strains to process concurrently. Each strain
            receives the number of threads divided by this number, rounded down.
        force (bool): Allow writing into existing output directories.

    Returns:
        Path: Directory containing the successfully generated strain models.

    Raises:
        FileNotFoundError: If no supported genome or FASTA files are present.
        RuntimeError: If none of the input genomes can be prepared.
    """
    genomes_dir = Path(genomes_dir).resolve()
    pangenome_fasta = Path(pangenome_fasta).resolve()
    panmodel_rxn_table = Path(panmodel_rxn_table).resolve()
    panmodel_transp_table = Path(panmodel_transp_table).resolve()
    medium_file = Path(medium_file).resolve() if medium_file else None
    output_dir = Path(output_dir).resolve()

    # Create an isolated directory for processed proteomes
    matches_dir = output_dir / "matches"
    models_dir = output_dir / "models"
    models_workdir = output_dir / "models_workdir"
    proteomes_dir = output_dir / "proteomes"
    
    for d in [matches_dir, models_workdir, proteomes_dir, models_dir]:
        safe_init_output_dir(d, force=force)
        
    ## Step 1. Prepare Genomes (Extract GBFFs and isolate FAAs)
    logger.info("Preparing input genomes for homology search")

    # Collect both file types
    logger.debug('Checking for identical filelabels')
    faa_files = [f for f in genomes_dir.iterdir() if re.findall(FASTA_REGEX, f.name)]
    gbff_files = [f for f in genomes_dir.iterdir() if re.findall(GENBANK_REGEX, f.name)]
    
    if not faa_files and not gbff_files:
        raise FileNotFoundError(
            f"No Fasta or Genbank files found in {genomes_dir}. "
            f"Use these extensions: {', '.join(FASTA_EXTENSIONS)}, {', '.join(GENBANK_EXTENSIONS)}."
            )
        
    # Check for overlapping file stems, as these indicate a Genbank file that
    # has already been processed before.
    faa_stems = {partial_stem(f, FASTA_EXTENSIONS): f for f in faa_files}
    gbff_stems = {partial_stem(f, GENBANK_EXTENSIONS): f for f in gbff_files}
    overlaps = set(faa_stems.keys()).intersection(set(gbff_stems.keys()))
    
    if overlaps:
        logger.warning(
            f"Fasta and Genbank files with identical filelabels detected: {', '.join(overlaps)}. "
            f"I assume the Fasta file was the result of an earlier processing "
            f"of the Genbank file. I'll ignore the Genbank file."
        )
        gbff_stems = {k:v for k,v in gbff_stems if k not in overlaps}
    
    # Determine how each file should be processed
    faa_todos = {f: _prepare_fasta for f in faa_stems.values()}
    gbff_todos = {f: _prepare_genbank for f in gbff_stems.values()}
    genomes_todos = faa_todos | gbff_todos
    total_strains = len(genomes_todos)
    
    logger.debug('Staging input genomes')
    calls_status = thread_map(lambda call: call[1](call[0], 
                                                   proteomes_dir = proteomes_dir
                                                   ),
                              genomes_todos.items(),
                              max_workers = threads,
                              leave = False,
                              )
    successfully_prepared_genomes = [genome for (genome, prepped) in calls_status if prepped]
    preps_succeeded = len(successfully_prepared_genomes)
    
    if preps_succeeded != total_strains:
        logger.error(
            f"Genome preparation failed for {total_strains - preps_succeeded} input(s)!"
        )
    if not preps_succeeded:
        raise RuntimeError(
            "No genomes could be prepared for strain projection!"
        )

    ## Step 2: Build Diamond DB
    logger.info("Building DIAMOND database from pangenome representatives")
    db_label = output_dir / pangenome_fasta.name.replace('.faa.gz', '')
    run_command([
        "diamond", "makedb", 
        "--in", str(pangenome_fasta), 
        "-d", str(db_label)
        ])
    db_file = db_label.with_suffix(".dmnd")

    ## Step 3: Process strains (parallel or sequential)
    # Thread budget: `parallel_strains` workers each run gapseq/DIAMOND with
    # `threads // parallel_strains` threads, so total CPU use stays ~`threads`.
    # When unspecified, default to threads//4 workers (~4 threads each)
    threads_per_strain = max(1, threads // parallel_strains)
    
    logger.info('Projecting new models')
    logger.debug(
        f"Processing {preps_succeeded} strains with {parallel_strains} parallel worker(s) "
        f"managing {threads_per_strain} threads each."
        )

    failed = 0
    with ThreadPoolExecutor(max_workers=parallel_strains) as pool:
        futures = {
            pool.submit(
                _process_single_strain,
                genome,
                models_workdir,
                matches_dir,
                db_file,
                panmodel_rxn_table,
                panmodel_transp_table,
                medium_file,
                strain_bits,
                pan_bits,
                biomass,
                threads_per_strain,
            ): genome
            for genome in successfully_prepared_genomes
        }
        try:
            for future in tqdm(as_completed(futures.keys()), total = preps_succeeded, leave = False):
                try:
                    future.result()
                except Exception as exc:
                    genome = futures[future]
                    failed += 1
                    logger.error(f"Strain {partial_stem(genome.name, FASTA_EXTENSIONS)} failed: {exc}")
        except KeyboardInterrupt:
            # On Ctrl-C, cancel queued (not-yet-started) strain jobs. Strains
            # already running cannot be interrupted here — their gapseq/DIAMOND
            # subprocesses must finish before the ThreadPoolExecutor drains — so
            # the prompt returns once the in-flight workers complete.
            logger.warning("Interrupted — cancelling queued strain jobs.")
            for f in futures:
                f.cancel()
            raise
            
    ## Step 4: Gather all generated models into one output folder
    logger.info('Gathering the new models')
    for strain_dir in models_workdir.iterdir():
        strain = strain_dir.name
        shutil.copy(
            str(models_workdir / strain / strain) + '.xml',
            str(models_dir / strain) + '.xml'
            )

    generated = preps_succeeded - failed
    if failed:
        logger.warning(
            f"Strain projection finished with {failed}/{preps_succeeded} failure(s); "
            f"{generated} model(s) available in {models_dir}"
        )
    else:
        logger.info(
            f"All {generated} strain models successfully generated in {models_dir}"
        )
        
    return models_dir

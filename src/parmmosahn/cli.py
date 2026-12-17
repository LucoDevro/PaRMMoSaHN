import logging
import json
import shutil
from pathlib import Path
from importlib.metadata import version as pkg_version

import click

from parmmosahn.pangenome import build_pangenome
from parmmosahn.models import build_pan_model, derive_strain_models
from parmmosahn.curation import (
    evaluate_models, 
    extract_memote_problems, 
    apply_curations, 
    init_curation_table,
    )
from parmmosahn.polish import polish_models
from parmmosahn.convert import convert_models
from parmmosahn.analysis import (
    fba_summary, 
    auxotrophy_screen, 
    analyse_pa, 
    gene_essentiality, 
    analyse_panreactome, 
    jaccard_similarity,
    find_dead_ends,
    )
from parmmosahn.utils import (
    safe_init_output_dir, 
    get_default_threads, 
    SpecialHelpOrder,
    check_bundled_data,
    check_environment,
    get_system_resources,
    )

logger = logging.getLogger(__name__)


def _setup_logging(verbose: bool, quiet: bool) -> None:
    """Configure application logging from the global verbosity options.

    Args:
        verbose (bool): Enable debug-level logging.
        quiet (bool): Limit output to warnings and errors.
    """
    if verbose:
        level = logging.DEBUG
    elif quiet:
        level = logging.WARNING
    else:
        level = logging.INFO

    logging.basicConfig(
        level=level,
        format="[%(asctime)s] %(levelname)s [%(name)s] %(message)s",
        datefmt = "%H:%M:%S",
        force=True,
    )

    # Suppress noisy cobra solver warnings that clutter output
    logging.getLogger("cobra.core.model").setLevel(logging.WARNING)
    
    return None


@click.group(
    context_settings=dict(
        max_content_width = shutil.get_terminal_size().columns - 10,
        help_option_names=["-h", "--help"],
        auto_envvar_prefix="PARMMOSAHN",
    ),
    cls = SpecialHelpOrder,
)
@click.option(
    "-q",
    "--quiet",
    is_flag=True,
    help="Only show warnings and errors."
)
@click.option(
    "--verbose",
    is_flag=True,
    help="Show debug-level output."
)
@click.version_option(None, "-v", "--version")
@click.pass_context
def cli(ctx: click.Context, verbose: bool = False, quiet: bool = False):
    """Initialize the CLI context and configure logging.

    Args:
        ctx (click.Context): Click context shared by commands.
        verbose (bool): Enable debug-level logging.
        quiet (bool): Limit output to warnings and errors.
    """
    ctx.ensure_object(dict)
    ctx.obj["verbose"] = verbose
    ctx.obj["quiet"] = quiet
    _setup_logging(verbose, quiet)
    

@cli.command(help_priority = 1)
@click.option(
    "-i",
    "--input",
    'genomes',
    required=True,
    type=click.Path(exists=True),
    help="Directory with input genome files (Genbank format).",
)
@click.option(
    "-o",
    "--output",
    required = True,
    type=click.Path(),
    help="Output directory.",
)
@click.option(
    '-id',
    '--identity',
    'cluster_id',
    default = 0.8,
    help = "Minimum identity threshold for the gene family clustering by PPanGGOLiN",
    show_default = True,
)
@click.option(
    '-cov',
    '--coverage',
    'cluster_cov',
    default = 0.6,
    help = "Minimum coverage threshold for the gene family clustering by PPanGGOLiN",
    show_default = True,
)
@click.option(
    "-l",
    "--label",
    default='reference',
    show_default=True,
    help="A descriptive label for the pangenome.",
)
@click.option(
    '-occ',
    "--occurrence",
    default=None,
    type=float,
    help=(
        "Minimum occurrence for a gene family to be passed on to panmodel construction. "
        "[default: 2/n_genomes]"
    ),
)
@click.option(
    "--all",
    'add_all',
    is_flag=True,
    help=(
        "Pass on all gene families to panmodel construction, ignoring the occurrence threshold. "
        "This can increase reaction coverage but may add noise."
    ),
)
@click.option(
    '-b',
    '--pan-bits',
    default = 150,
    show_default=True,
    help = "Minimum bitscore threshold for reaction identification during panmodel construction."
)
@click.option(
    '-db',
    "--gapseq-db",
    'gapseq_database',
    default = None,
    type = click.Path(exists = True),
    help = "Custom path to gapseq database. [default: gapseq's default]"
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def pan(genomes: Path,
        output: Path,
        label: str,
        pan_bits: int = 150,
        cluster_id: float = 0.80,
        cluster_cov: float = 0.60,
        threads: int = 1,
        gapseq_database: str | Path | None = None,
        add_all: bool = False,
        occurrence: float | None = None,
        force: bool = False,
        ):
    """Build a pangenome and use its representative proteins to build a panmodel.
    \f
    Args:
        genomes (Path): Directory containing input genomes.
        output (Path): Destination directory for pipeline outputs.
        label (str): Label used for the exported pangenome FASTA.
        pan_bits (int): gapseq bitscore threshold for panmodel construction.
        cluster_id (float): PPanGGOLiN gene-family identity threshold.
        cluster_cov (float): PPanGGOLiN gene-family coverage threshold.
        threads (int): Number of threads to allocate.
        gapseq_database (str | Path | None): Optional custom gapseq database path.
        add_all (bool): Include all gene families in the pangenome FASTA.
        occurrence (float | None): Optional custom gene-family occurrence threshold.
        force (bool): Allow writing into an existing output directory.
    """
    output_path = Path(output)
    
    safe_init_output_dir(output_path, force = force)
    
    # --- STEP 1: Pangenome ---
    logger.info('Going to construct the pangenome')
    included_fasta = build_pangenome(
        genomes,
        output_path,
        label,
        cluster_id = cluster_id,
        cluster_cov = cluster_cov,
        threads=threads,
        add_all=add_all,
        occurrence=occurrence,
        force = force,
    )
    
    # --- STEP 2: Panmodel ---
    logger.info('Going to build the panmodel')
    build_pan_model(
        included_fasta,
        output_path,
        blast_sens = pan_bits,
        threads=threads,
        gapseq_database = gapseq_database,
        force = force,
    )
    
    logger.info("Pan tasks complete!")
    
    return None


@cli.command(help_priority = 2)
@click.option(
    "-sg",
    "--strains",
    type=click.Path(exists=True),
    required = True,
    help="Directory of to be projected strain genomes (Genbank or protein Fasta format).",
)
@click.option(
    "-rd",
    "--reference-db",
    type=click.Path(exists=True),
    required = True,
    help="Path to the pangenomic representatives protein DIAMOND database.",
)
@click.option(
    "-pr",
    "--panmodel-rxns",
    'panmodel_rxns',
    type=click.Path(exists=True),
    required = True,
    help="Path to the panmodel reaction table.",
)
@click.option(
    "-pt",
    "--panmodel-transport",
    'panmodel_transp',
    type=click.Path(exists=True),
    required = True,
    help="Path to the panmodel transporter table.",
)
@click.option(
    "-o",
    "--output",
    required = True,
    type=click.Path(),
    help="Output directory.",
)
@click.option(
    "-m",
    "--medium",
    default = None,
    help="Optional medium CSV file for gapfilling the projected models.",
)
@click.option(
    '-sb',
    "--strain-bits",
    default=150,
    show_default=True,
    help="Minimum bitscore threshold for homolog detection in the projected strains.",
)
@click.option(
    '-pb',
    "--pan-bits",
    default=150,
    show_default=True,
    help="Minimum bitscore threshold used for gapseq panmodel pathway/transport identification.",
)
@click.option(
    '-bio',
    "--biomass",
    default="pos",
    type = click.Choice(['pos', 'neg']),
    show_default=True,
    show_choices=True,
    help="Biomass type for gapseq draft model generation ('pos' or 'neg').",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-w',
    "--workers",
    default=max(1, get_default_threads()//4),
    show_default=True,
    type=int,
    help="Number of concurrent projection workers. Account for ~1 GB RAM per worker.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def project(
    strains: str | Path,
    reference_db: str | Path,
    panmodel_rxns: str | Path,
    panmodel_transp: str | Path,
    output: str | Path,
    medium: str | Path | None = None,
    threads: int = 1,
    strain_bits: int = 150,
    pan_bits: int = 150,
    biomass: str = 'pos',
    workers: int = 1,
    force: bool = False,
):
    """Project strain-specific metabolic models from a panmodel.
    \f
    Args:
        strains (str | Path): Directory of GenBank or protein-FASTA genomes.
        reference_db (str | Path): DIAMOND database of the pangenome representative proteins.
        panmodel_rxns (str | Path): Panmodel reaction table.
        panmodel_transp (str | Path): Panmodel transporter table.
        output (str | Path): Destination directory.
        medium (str | Path | None): Optional medium CSV for gap-filling.
        threads (int): Number of threads to allocate.
        strain_bits (int): Minimum DIAMOND bitscore for strain matches.
        pan_bits (int): Minimum gapseq bitscore used to build panmodel.
        biomass (str): gapseq biomass template.
        workers (int): Number of strains to process concurrently.
        force (bool): Allow writing into an existing output directory.
    """
    logger.info("Going to project strain models")

    derive_strain_models(
        genomes_dir=Path(strains),
        pangenome_dmnd=Path(reference_db),
        panmodel_rxn_table=Path(panmodel_rxns),
        panmodel_transp_table = Path(panmodel_transp),
        output_dir=Path(output),
        medium_file=Path(medium) if medium else None,
        threads=threads,
        strain_bits=strain_bits,
        pan_bits=pan_bits,
        biomass=biomass,
        parallel_strains=workers,
        force = force,
    )
    
    logger.info('Projecting complete!')
    
    return None
    
    
@cli.command(help_priority = 3)
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory containing SBML models (.xml) to evaluate.",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output directory for memote reports (HTML + JSON).",
)
@click.option(
    '-e',
    "--excel",
    default = None,
    help="Path to optional curation Excel workbook populated with memote results.",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate. One MEMOTE worker requires 6 threads to work at full speed.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def evaluate(models: str | Path, 
             output: str | Path, 
             excel: str | Path | None = None, 
             threads: int = 1, 
             force: bool = False,
            ):
    """Evaluate models with MEMOTE and optionally create a prefilled curation workbook.
    \f
    Args:
        models (str | Path): Directory containing SBML model files.
        output (str | Path): Destination directory for MEMOTE reports.
        excel (str | Path | None): Optional destination workbook to populate with findings.
        threads (int): Threads available for allocation.
        force (bool): Allow writing into an existing output directory.
    """
    models_path = Path(models)
    output_path = Path(output)
    if excel:
        excel_path = Path(excel)
    
    logger.info(f'Going to evaluate {len(list(models_path.glob("*.xml")))} models')
    
    workers = max(1, threads//6)
    failed = evaluate_models(models_path, output_path, workers, force)
    logger.info(
        f"Memote reports saved to {output_path}"
    )
    
    if failed:
        logger.warning(f"{failed} model(s) failed memote evaluation.")

    if excel:
        logger.info('Going to fill Excel curation spreadsheet')
        extract_memote_problems(output_path, models_path, excel_path)
        logger.info(f"Curation template saved to {excel}")
        
    logger.info('Evaluation complete!')
        
    return None
    

@cli.command(help_priority = 4)
@click.option(
    "-o",
    "--output",
    required = True,
    type = click.Path(),
    help = "Output path for the empty curation DB."
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def init_curation(output: str | Path, force: bool = False) -> None:
    """Create an empty curation workbook.
    \f
    Args:
        output (str | Path): Destination workbook path.
        force (bool): Allow overwriting an existing workbook.
    """
    output_excel = Path(output)
    logger.info(f"Writing curation template to {output_excel.name}...")
    
    init_curation_table(output_excel, force = force)
    
    return None


@cli.command(help_priority = 5)
@click.option(
    "-i",
    "--input",
    'source_models',
    required=True,
    type=click.Path(exists=True),
    help="Directory with input draft SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    "curated_models",
    required=True,
    type=click.Path(),
    help="Output directory for the curated models.",
)
@click.option(
    "-e",
    "--excel",
    'db',
    required=True,
    type=click.Path(exists=True),
    help="Excel curation database with manual curations.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def curate(source_models: str | Path, 
           curated_models: str | Path, 
           db: str | Path, 
           force: bool = False,
          ):
    """Apply decisions from a curation workbook to a directory of models.
    \f
    Args:
        source_models (str | Path): Directory containing source SBML models.
        curated_models (str | Path): Destination directory for curated models.
        db (str | Path): Excel workbook containing curation decisions.
        force (bool): Allow writing into an existing output directory.
    """
    logger.info('Starting model curation')
    out = Path(curated_models)
    apply_curations(Path(source_models), Path(db), out, force = force)
    logger.info(f'Curation completed! Results saved at {out}')
    
    return None


@cli.command(help_priority = 6)
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml) to polish.",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output directory for the polished models.",
)
@click.option(
    "-m",
    "--gene-mappings",
    "gene_mappings",
    default = None,
    help="Optional folder holding *.gene_mapping.tsv files for matching Bakta annotations.",
)
@click.option(
    "--bigg",
    'rename_to_bigg',
    is_flag=True,
    show_default=False,
    help=(
        "After polishing, translate SEED IDs to "
        "BiGG IDs where possible. Unmapped IDs keep their SEED form."
    ),
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def polish(models: str | Path,
           output: str | Path,
           gene_mappings: str | Path | None = None,
           rename_to_bigg: bool = False,
           threads: int = 1,
           force: bool = False,
          ):
    """Enrich model annotations and optionally rename SEED IDs to BiGG IDs.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Destination directory for enriched models.
        gene_mappings (str | Path | None): Optional directory holding gene mapping
            TSV files.
        rename_to_bigg (bool): Rename primary SEED IDs when a BiGG ID exists.
        threads (int): Number of threads to allocate.
        force (bool): Allow writing into an existing output directory.
    """
    models_path = Path(models)
    output_path = Path(output)
    gene_mappings = Path(gene_mappings) if gene_mappings else None
        
    xml_count = len(list(models_path.glob("*.xml")))

    logger.info(f'Going to polish {xml_count} model(s)')
    polish_models(
        models_path, 
        output_path, 
        proteomes_dir = gene_mappings, 
        rename=rename_to_bigg, 
        threads = threads,
        force = force
    )
    logger.info(
        f"Polishing completed! Polished models saved at {output_path}"
    )
    
    return None


@cli.command(help_priority = 7)
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input folder of SBML models (*.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output folder for the new model file formats (JSON & MATLAB).",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def convert(models: str | Path,
            output: str | Path,
            threads: int = 1,
            force: bool = False,
           ):
    """Copy SBML models and conver to JSON and MATLAB format.
    \f
    Args:
        models (str | Path): Directory containing SBML model files.
        output (str | Path): Destination directory.
        threads (int): Number of threads to allocate.
        force (bool): Allow writing into an existing output directory.
    """
    models_path = Path(models)
    xml_count = len(list(models_path.glob("*.xml")))
    
    logger.info(f'Going to convert {xml_count} models')
    convert_models(models, output, threads, force)
    logger.info(f'Conversion completed! Results saved at {output}')
    
    return None


@cli.group(help_priority = 8)
def analyze():
    """Group comparative model analysis commands."""
    pass


@analyze.command()
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output TSV file path.",
)
@click.option(
    "-m",
    "--medium",
    type=click.Path(exists=True),
    default=None,
    help="Optional medium CSV to override in-model media.",
)
@click.option(
    '--min-flux',
    default = 1e-8,
    show_default=True,
    help = "Fluxes below this threshold will not be reported."
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def fba(models: str | Path,
        output: str | Path,
        medium: str | Path | None = None,
        min_flux: float = 1e-8,
        threads: int = 1,
        force: bool = False,
       ):
    """Run FBA and report growth and active exchange fluxes for each model.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Base output path for summary and flux files.
        medium (str | Path | None): Optional medium CSV used to override model media.
        min_flux (float): Minimum absolute flux to report.
        threads (int): Number of threads to allocate
        force (bool): Allow overwriting existing output files.
    """

    logger.info(f"Running FBA summary on models in {models}...")
    fba_summary(
        models_dir=Path(models),
        output_path=Path(output),
        medium_path=Path(medium) if medium else None,
        min_flux = min_flux,
        threads = threads,
        force = force,
    )
    logger.info(f"FBA summary saved to {output}")
    
    return None


@analyze.command()
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output TSV file path.",
)
@click.option(
    "-m",
    "--medium",
    type=click.Path(exists=True),
    default=None,
    help="Optional medium CSV to override in-model media.",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def auxotrophy(models: str | Path,
               output: str | Path,
               medium: str | Path | None = None,
               threads: int = 1,
               force: bool = False,
              ):
    """Measure growth after knocking out each medium component.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Destination TSV file.
        medium (str | Path | None): Optional medium CSV used to override model media.
        threads (int): Number of threads to allocate.
        force (bool): Allow overwriting an existing output file.
    """
    logger.info(f"Running auxotrophy screen on models in {models}...")
    auxotrophy_screen(
        models_dir=Path(models),
        output_path=Path(output),
        medium_path=Path(medium) if medium else None,
        threads = threads,
        force = force,
    )
    logger.info(f"Auxotrophy screen saved to {output}")
    
    return None


@analyze.command()
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output TSV file path.",
)
@click.option(
    '-p',
    "--plot",
    "plot_path",
    default = None,
    help="Optional clustered heatmap output path (image format deduced from extension).",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def pa(models: str | Path,
       output: str | Path,
       plot_path: str | Path | None = None,
       threads: int = 1,
       force: bool = False,
      ):
    """Build a reaction presence/absence matrix and optionally generate a heatmap.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Destination TSV file.
        plot_path (str | Path | None): Optional clustered heatmap destination.
        threads (int): Accepted for interface consistency. Matrix construction
            is not parallelised.
        force (bool): Allow overwriting existing output files.
    """
    logger.info(f"Building presence/absence matrix for models in {models}...")
    if plot_path:
        plot_path = Path(plot_path)
        
    analyse_pa(
        models_dir=Path(models),
        output_path=Path(output),
        plot=plot_path,
        force = force,
    )
    
    return None


@analyze.command()
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output TSV file path",
)
@click.option(
    "--core",
    'core_threshold',
    type=float,
    default=0.99,
    show_default=True,
    help="Occurrence threshold above which a reaction is considered part of the core.",
)
@click.option(
    "--cloud",
    'cloud_threshold',
    type=float,
    default=0.05,
    show_default=True,
    help="Occurrence threshold below which a reaction is considered part of the cloud.",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def panreactome(models: str | Path,
                output: str | Path,
                core_threshold: float = 0.99,
                cloud_threshold: float = 0.05,
                threads: int = 1,
                force: bool = False,
               ):
    """Classify panreactome reactions as core, accessory, or unique.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Destination TSV file.
        core_threshold (float): Minimum occurrence fraction for core reactions.
        cloud_threshold (float): Maximum occurrence fraction for unique
            reactions.
        threads (int): Number of threads to allocate.
        force (bool): Allow overwriting existing output files.
    """
    logger.info(f"Analyzing panreactome from models in {models}...")
    analyse_panreactome(
        models_dir=Path(models),
        output_path=Path(output),
        core_threshold=core_threshold,
        cloud_threshold=cloud_threshold,
        threads = threads,
        force = force,
    )
    logger.info(f"Panreactome analysis saved to {output}")
    
    return None


@analyze.command()
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output TSV file path.",
)
@click.option(
    '-p',
    "--plot",
    "plot_path",
    default = None,
    help="Optional dendrogram image output path (image format deduced from extension).",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def jaccard(models: str | Path,
            output: str | Path,
            plot_path: str | Path | None = None,
            threads: int = 1,
            force: bool = False,
           ):
    """Calculate pairwise Jaccard similarity between model reaction sets.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Destination TSV file.
        plot_path (str | Path | None): Optional dendrogram image destination.
        threads (int): Number of threads to allocate.
        force (bool): Allow overwriting existing output files.
    """
    logger.info(f"Executing a Jaccard similarity analysis for the models in {models}...")
    if plot_path:
        plot_path = Path(plot_path)
        
    jaccard_similarity(
        models_dir = Path(models),
        output_path = Path(output),
        plot_path = plot_path,
        threads = threads,
        force = force,
    )
    logger.info(f'Jaccard similarity analysis saved to {output}.')
    
    return None


@analyze.command(name="dead-ends")
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output TSV file path.",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def dead_ends(models: str | Path,
              output: str | Path,
              threads: int = 1,
              force: bool = False,
             ):
    """Report dead-end metabolite counts for each model.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Destination TSV file.
        threads (int): Number of threads to allocate.
        force (bool): Allow overwriting an existing output file.
    """
    logger.info(f"Building dead-ends report from models in {models}...")
    find_dead_ends(
        models_dir=Path(models), 
        output_path=Path(output), 
        threads = threads,
        force = force)
    logger.info(f"Dead-ends report saved to {output}")
    
    return None


@analyze.command()
@click.option(
    "-i",
    "--input",
    'models',
    required=True,
    type=click.Path(exists=True),
    help="Input directory of SBML models (.xml).",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(),
    help="Output TSV file path.",
)
@click.option(
    "-m",
    "--medium",
    type=click.Path(exists=True),
    default=None,
    help="Optional medium CSV to override in-model media.",
)
@click.option(
    '-mf',
    "--min-frac",
    'essential_fraction',
    default=1e-2,
    show_default=True,
    help="Minimum fraction of wildtype growth rate for a knockout to be considered non-essential.",
)
@click.option(
    '-mwr',
    "--min-wt-rate",
    'min_wt_growth',
    default=1e-3,
    show_default=True,
    help="Minimum wildtype growth rate for a strain to be included in the essentiality analysis.",
)
@click.option(
    "-t",
    "--threads",
    default=get_default_threads(),
    show_default=True,
    help="Number of CPU threads to allocate.",
)
@click.option(
    '-f',
    '--force',
    is_flag=True,
    help = "Overwrite existing output"
)
def essentiality(models: str | Path,
                 output: str | Path,
                 medium: str | Path | None = None,
                 essential_fraction: float = 1e-2,
                 min_wt_growth: float = 1e-3,
                 threads: int = 1,
                 force: bool = False,
                ):
    """Predict essential genes using single-gene deletion FBA.
    \f
    Args:
        models (str | Path): Directory containing SBML models.
        output (str | Path): Destination TSV file.
        medium (str | Path | None): Optional medium CSV to override model media.
        essential_fraction (float): Maximum knockout-to-wild-type growth rate ratio
            for classifying a gene as essential.
        min_wt_growth (float): Minimum wild-type growth rate required for analysis.
        threads (int): Number of threads to allocate.
        force (bool): Allow overwriting an existing output file.
    """
    logger.info(f"Running gene essentiality analysis on models in {models}...")
    gene_essentiality(
        models_dir=Path(models),
        output_path=Path(output),
        medium_path=Path(medium) if medium else None,
        essential_fraction=essential_fraction,
        min_wt_growth=min_wt_growth,
        threads = threads,
        force = force,
    )
    logger.info(f"Gene essentiality predictions saved to {output}")
    
    return None


_DOCTOR_REQUIRED_TOOLS = ("ppanggolin", "gapseq", "diamond")


def _collect_doctor_report() -> dict:
    """Collect environment, bundled-data, and host-resource diagnostics.

    The returned data is shared by a human-readable or a JSON renderer.

    Returns:
        dict[str:str|dict]: Version, required tool status, bundled-data status, host
        resources, worker recommendation, and warnings.
    """
    env = check_environment()
    bundled = check_bundled_data()
    resources = get_system_resources()

    required = {name: env[name] for name in _DOCTOR_REQUIRED_TOOLS}

    avail_gb = resources.get("available_ram_gb")
    memote_workers_recommended = (
        max(1, int(avail_gb // 4)) if avail_gb is not None else None
    )

    all_required_ok = all(info["found"] for info in required.values())
    all_data_ok = all(info["found"] for info in bundled.values())

    warnings: list[str] = []
    if not all_required_ok:
        warnings.append(
            "Some required external tools are missing."
        )
    if avail_gb is not None and avail_gb < 8:
        warnings.append(
            f"Only {avail_gb:.1f} GB RAM available — memote evaluation may "
            f"OOM. Run with `--workers 1`."
        )
    if not all_data_ok:
        warnings.append(
            "One or more bundled TSV lookup tables are missing from the "
            "installed package. Model polishing will fail. "
            "Re-install with `pip install --force-reinstall -e .` "
            "or rebuild the wheel."
        )

    return {
        "parmmosahn_version": pkg_version("parmmosahn"),
        "required_tools": required,
        "bundled_data": bundled,
        "host_resources": resources,
        "memote_workers_recommended": memote_workers_recommended,
        "checks": {
            "all_required_tools_ok": all_required_ok,
            "all_bundled_data_ok": all_data_ok,
        },
        "warnings": warnings,
    }


def _render_doctor_text(report: dict) -> None:
    """Print the environment report in a human-readable format.

    Args:
        report (dict): Report produced by :func:`_collect_doctor_report`.
    """
    click.echo("PaRMMoSaHN Environment Check")
    click.echo("=" * 40)

    click.echo("\nRequired tools:")
    for name in sorted(report["required_tools"]):
        info = report["required_tools"][name]
        if info["found"]:
            click.echo(f"  [OK]      {name}: {info['version']}  ({info['path']})")
        else:
            click.echo(f"  [MISSING] {name}: not found in PATH")

    click.echo("\nBundled data files (annotation enrichment):")
    for name in sorted(report["bundled_data"]):
        info = report["bundled_data"][name]
        if info["found"]:
            kb = info["size_bytes"] / 1024 if info["size_bytes"] else 0
            click.echo(f"  [OK]      {name}: {info['rows']} rows, {kb:.1f} KB")
        else:
            click.echo(f"  [MISSING] {name}: not in the installed package")

    resources = report["host_resources"]
    click.echo("\nHost resources:")
    if "cpu_count" in resources:
        click.echo(f"  CPUs:           {resources['cpu_count']}")
    if "total_ram_gb" in resources:
        click.echo(f"  Total RAM:      {resources['total_ram_gb']:.1f} GB")
    if "available_ram_gb" in resources:
        click.echo(f"  Available RAM:  {resources['available_ram_gb']:.1f} GB")
    if "platform" in resources:
        click.echo(f"  Platform:       {resources['platform']}")
    safe_workers = report["memote_workers_recommended"]
    if safe_workers is not None:
        click.echo(
            f"  Memote workers: recommended max {safe_workers} "
            f"(~4 GB per worker; lower on systems where other jobs share RAM)"
        )

    click.echo()
    if report["checks"]["all_required_tools_ok"]:
        click.echo("All required tools are available.")
    for w in report["warnings"]:
        click.echo(f"WARNING: {w}")
        
    return None


@cli.command(help_priority = 9)
@click.option(
    "--json",
    "json_out",
    is_flag=True,
    default=False,
    help=(
        "Emit the environment report as a single JSON object on stdout "
        "instead of the human-readable text."
    ),
)
def doctor(json_out: bool = False):
    """Check required tools, packaged lookup tables, and host resources.
    \f
    Args:
        json_out (bool): Write the report as JSON instead of formatted text.
    """
    report = _collect_doctor_report()
    if json_out:
        click.echo(json.dumps(report, indent=2, sort_keys=True, default=str))
    else:
        _render_doctor_text(report)
        
    return None


def main():
    """Run the PaRMMoSaHN command-line interface."""
    cli()


if __name__ == "__main__":
    main()

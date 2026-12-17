import logging
import shutil
from pathlib import Path
from tqdm.contrib.concurrent import thread_map
from functools import partial

import cobra as cb

from parmmosahn.utils import safe_init_output_dir


logger = logging.getLogger(__name__)


def _convert_one_model(
        xml: Path,
        output_dir: Path,
        ) -> bool:
    """
    Convert one SBML model to SBML, JSON, and MATLAB output files.
    
    Args:
        xml (Path): Source SBML model.
        output_dir (Path): Directory for the converted files.

    Returns:
        bool: ``True`` if all output files were written, otherwise ``False``.
    """
    strain_name = xml.stem
    logger.debug(f"Processing final model: {strain_name}")

    dest_xml = output_dir / xml.name
    dest_json = output_dir / f"{strain_name}.json"
    dest_mat = output_dir / f"{strain_name}.mat"

    try:
        # Convert from the validated SOURCE (not a freshly-made copy) so a
        # copy fault is never misattributed to conversion.
        model = cb.io.read_sbml_model(str(xml))
        shutil.copy2(xml, dest_xml)
        cb.io.save_json_model(model, str(dest_json))
        cb.io.save_matlab_model(model, str(dest_mat))

    except Exception as e:
        logger.error(f"Failed to convert model {strain_name}: {e}")
        # Don't leave a partial JSON/MAT pair for downstream consumers.
        for faulty in (dest_json, dest_mat):
            faulty.unlink(missing_ok=True)
            
        return False
    
    return True


def convert_models(model_dir: str | Path, output_dir: str | Path, threads: int = 1,
                   force: bool = False) -> Path:
    """
    Copy each source SBML model into a central directory and export JSON and
    MATLAB representations alongside it.

    Args:
        model_dir (str | Path): Directory containing source ``.xml`` models.
        output_dir (str | Path): Destination directory for all output formats.
        threads (int): Maximum number of models to convert concurrently.
        force (bool): Allow writing into an existing output directory.

    Returns:
        Path: Resolved destination directory.

    Raises:
        FileNotFoundError: If ``model_dir`` does not exist.
    """
    model_dir = Path(model_dir).resolve()
    output_dir = Path(output_dir).resolve()

    if not model_dir.exists():
        raise FileNotFoundError(f"Source model directory not found: {model_dir}")
    
    safe_init_output_dir(output_dir, force = force)

    # Find all XML models
    all_xml = sorted(model_dir.glob("*.xml"))
    if not all_xml:
        logger.warning(f"No .xml models found in {model_dir} to gather.")
        return output_dir

    logger.info(f"Gathering and converting {len(all_xml)} models...")
    
    succeeded = thread_map(partial(_convert_one_model, output_dir = output_dir),
                           all_xml,
                           leave = False,
                           max_workers = threads,
                           )
    succeeded = sum(succeeded)
    
    if succeeded != len(all_xml):
        logger.warning(
            "Some models were not converted!"
        )
        if not succeeded:
            logger.critical(
                "All models failed to convert!"
                )
    else:
        logger.info(f"All models successfully converted in {output_dir}")
        
        
    return output_dir

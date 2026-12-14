"""
Optional analysis extensions for PaRMMoSaHN models.

Provides comparative FBA summaries, auxotrophy screening, and reaction
presence/absence heatmaps.  All functions work on directories of SBML models
produced by the main pipeline and write plain TSV files.
"""

import logging
import polars as pl
from pathlib import Path
from typing import Iterator, Optional
from tqdm import tqdm
from tqdm.contrib.concurrent import thread_map
from functools import partial

import itertools as it
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

import cobra as cb
from cobra.core import Model, Solution, Metabolite, Reaction
from cobra.flux_analysis import single_gene_deletion

from memote.support.consistency import find_deadends, find_orphans

from parmmosahn.utils import safe_init_output_file, ToolExecutionError

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _load_models(models_dir: Path) -> Iterator[tuple[str, Model]]:
    """Yield ``(name, model)`` for each SBML model in *models_dir*, one at a time.

    Streaming (rather than returning a list) keeps memory flat: a 1000-model
    cohort is never held in RAM all at once. Subdirectories are searched, and
    models that fail to parse are logged and skipped. Raises ``FileNotFoundError``
    if the directory contains no ``.xml`` files.

    Because this is a generator, callers must iterate exactly once and keep only
    the cheap per-model summary they need (reaction-ID sets, growth rates, ...)
    rather than retaining the ``Model`` objects.
    """
    xml_files = sorted(models_dir.glob("*.xml"))
    if not xml_files:
        raise FileNotFoundError(f"No .xml models found in {models_dir}")

    for xml in xml_files:
        try:
            model = cb.io.read_sbml_model(str(xml))
        except Exception as e:
            logger.warning(f"Skipping {xml.name}: {e}")
            continue
        yield xml.stem, model


def _safe_optimize(model: Model, slim: bool = False) -> Optional[Solution | float]:
    """Optimise *model*, returning the solution or ``None`` on failure.

    A solver error on a single pathological model must not abort a whole-cohort
    sweep, so the exception is caught, logged, and reported as ``None`` for the
    caller to record as an error row.
    """
    try:
        model.solver.configuration.verbosity = 0 # suppress solver logs
        if not slim:
            return model.optimize()
        return model.slim_optimize()
    except Exception:
        return None
    
    
def _find_exchange_rxn(model: Model, compound: str | Metabolite) -> Reaction:
    if isinstance(compound, str):
        exchange_reaction_metabolites = {rxn: (m.id for m in rxn.metabolites)
                                         for rxn in model.exchanges}
        exchange_rxns_this_compound = (
            rxn for rxn,ids in exchange_reaction_metabolites.items()
            if any([compound in metab_id for metab_id in ids])
            )
        label = compound
    elif isinstance(compound, Metabolite):
        exchange_rxns_this_compound = (
            rxn for rxn in model.exchanges
            if compound in rxn.metabolites
            )
        label = compound.id
    else:
        raise ValueError(f"Unrecognised compound object type: {type(compound)}")
            
    try:
        return next(exchange_rxns_this_compound)
    except StopIteration:
        raise ToolExecutionError(f'No exchange reaction found for this compound: {label}')


def _apply_medium_csv(model: Model, medium_path: Path) -> None:
    """Override a model's medium from a two-column CSV (exchange_id, flux)."""
    df = pl.read_csv(medium_path, has_header = True)
    medium: dict[str, float] = {}
    missing = []
    for row in df.iter_rows(named=True):
        try:
            rxn = _find_exchange_rxn(model, row['compounds'])
            flux = row['maxFlux']
        except ToolExecutionError:
            missing.append(row['compounds'])
            continue
        # Ensure the exchange reaction exists in this model
        medium[rxn.id] = flux

    model.medium = medium
    
    if missing:
        logger.warning(
            f"Medium CSV: {len(missing)} component(s) missing in model "
            f"{getattr(model, 'id', '?')}: {', '.join(missing)} — constraint(s) not applied"
        )
        
    return None


# ---------------------------------------------------------------------------
# 1. FBA Summary
# ---------------------------------------------------------------------------


def fba_summary(
    models_dir: Path,
    output_path: Path,
    medium_path: Path | None = None,
    min_flux: float = 1e-8,
    threads: int = 1,
    force: bool = False,
) -> Path:
    """Run FBA on every model and write a comparative TSV.

    Columns: strain, status, growth_rate, num_active_exchanges, active_exchanges.

    Parameters
    ----------
    models_dir:
        Directory containing SBML ``.xml`` files (may include subdirs).
    output_path:
        Path for the output TSV file.
    medium_path:
        Optional medium CSV to override each model's medium.
    minimum_flux:
        Fluxes with a flux value below this threshold will not be reported.
    force:
        Boolean flag to overwrite any existing output.

    Returns
    -------
    Path to the written TSV.
    """
    safe_init_output_file(output_path, force = force)
    summary_path = output_path.with_suffix('.summary')

    header = "strain\tstatus\tobjective_value\tnum_active_exchanges"
    rows = [header]
    
    def _do_one_fba(model: Model,
                    name: str,
                    output_path: Path,
                    medium_path: Path | None = None,
                    min_flux: float = 1e-8,
                    ) -> list[str]:
        rows = []
        flux_header = 'exchange\tflux'
        
        if medium_path:
            _apply_medium_csv(model, medium_path)

        sol = _safe_optimize(model)
        if sol is None:
            rows.append(f"{name}\terror\tNA\t0\t")

        status = sol.status
        growth = (
            f"{sol.objective_value:.6f}" if sol.objective_value is not None else "NA"
        )

        # Collect exchange reactions with non-zero flux
        active: list[str] = []
        if status == "optimal":
            for rxn in model.exchanges:
                flux = sol.fluxes.get(rxn.id, 0.0)
                if abs(flux) > min_flux:
                    active.append(f"{rxn.id}\t{flux:.4f}")
        active.sort()
        
        rows.append(f"{name}\t{status}\t{growth}\t{len(active)}")
        
        flux_path = output_path.with_suffix(f'.{name}.flux')
        flux_rows = [flux_header]
        flux_rows.extend(active)
        flux_path.write_text("\n".join(flux_rows) + "\n", encoding="utf-8")
        
        return rows
    
    named_models = _load_models(models_dir)
    names, models = map(list, zip(*named_models))
    rows_by_model = thread_map(partial(_do_one_fba,
                                       output_path = output_path,
                                       medium_path = medium_path,
                                       min_flux = min_flux,
                                       ),
                               models,
                               names,
                               leave = False,
                               max_workers = threads,
                               )
    rows += it.chain(*rows_by_model)

    summary_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    logger.info(f"FBA summary written to {summary_path}")
    logger.info('Separate files with flux distributions can be found alongside it.')
    
    return output_path


# ---------------------------------------------------------------------------
# 2. Auxotrophy Screening
# ---------------------------------------------------------------------------


def auxotrophy_screen(
    models_dir: Path,
    output_path: Path,
    medium_path: Path | None = None,
    threshold: float = 1e-3,
    threads: int = 1,
    force: bool = False,
) -> Path:
    """Systematically knock out each medium component and check growth.

    Produces a TSV matrix: rows = medium components, columns = strains,
    values = growth rate with that component removed.  A value near zero
    indicates a predicted auxotrophy.

    Parameters
    ----------
    models_dir:
        Directory containing SBML ``.xml`` files.
    output_path:
        Path for the output TSV file.
    medium_path:
        Optional medium CSV to override each model's medium.
    threshold:
        Growth rate below this is reported as auxotrophic (for the summary
        column only; the raw rates are always written).
    force:
        Boolean flag to overwrite any existing output.

    Returns
    -------
    Path to the written TSV.
    """
    safe_init_output_file(output_path, force = force)
    
    def _do_one_auxotrophy_test(model: Model,
                                name: str,
                                medium_path: Path | None = None,
                                ) -> dict:
        if medium_path:
            _apply_medium_csv(model, medium_path)
        med = dict(model.medium)

        wt_growth_rate = _safe_optimize(model, slim = True)
        if wt_growth_rate is None:
            logger.warning(f'Solver error for WT {name}.')
        
        ko: dict[str, float] = {}
        for comp in sorted(med):
            # Build a fresh medium each iteration (never mutate `med` in place):
            # a failed optimisation then cannot leak a knocked-out component into
            # the next test, and no explicit restore is needed.
            with model:
                knocked = dict(med)
                knocked[comp] = 0.0
                model.medium = knocked
                ko_growth_rate = _safe_optimize(model, slim = True)
                if ko_growth_rate is None:
                    logger.warning(f'Solver error for {comp}-KO of {name}.')
                    continue
                ko[comp] = ko_growth_rate
                
        return {'WT': wt_growth_rate, 'KO': ko}
    
    named_models = _load_models(models_dir)
    strain_names, models = map(list, zip(*named_models))
    growth_rates_by_model = thread_map(partial(_do_one_auxotrophy_test,
                                               medium_path = medium_path,
                                               ),
                                       models,
                                       strain_names,
                                       leave = False,
                                       max_workers = threads,
                                       )
    
    all_components = set(it.chain(*[test['KO'] for test in growth_rates_by_model]))
    baselines = [test['WT'] for test in growth_rates_by_model]
    knockout_growth = [test['KO'] for test in growth_rates_by_model]
    
    # Write TSV. A component absent from a strain's medium reports that strain's
    # baseline growth (knocking out something it never consumed changes nothing).
    rows: list[str] = []
    rows.append("component\t" + "\t".join(strain_names))
    
    # Wildtype baseline
    rows.append("wildtype\t" + "\t".join(f"{baselines[s]:.6f}" for s in range(len(strain_names))))
    
    # Knockout analysis results
    for comp in sorted(all_components):
        vals = [
            f"{knockout_growth[s].get(comp, baselines[s]):.6f}" for s in range(len(strain_names))
        ]
        rows.append(f"{comp}\t" + "\t".join(vals))
        
    output_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    logger.info(f"Auxotrophy screen written to {output_path}")

    return output_path


# ---------------------------------------------------------------------------
# 3. Reaction Presence/Absence Heatmap
# ---------------------------------------------------------------------------

# TODO: rework efficiency (I see two matrix builds)
def reaction_heatmap(
    models_dir: Path,
    output_path: Path,
    plot: Path | None = None,
    force: bool = False,
) -> Path:
    """Build a reaction presence/absence matrix across strains.

    Parameters
    ----------
    models_dir:
        Directory containing SBML ``.xml`` files.
    output_path:
        Path for the output TSV file (the matrix).
    plot:
        Optional clustered heatmap output path.
    force:
        Boolean flag to overwrite any existing output.

    Returns
    -------
    Path to the written TSV.
    """
    safe_init_output_file(output_path, force = force)

    # Stream models once, keeping only each strain's reaction-ID set (cheap)
    # instead of holding the whole cohort in memory.
    rxn_sets: dict[str, set[str]] = {}
    all_rxns: set[str] = set()
    for name, model in _load_models(models_dir):
        rxns = {r.id for r in model.reactions}
        rxn_sets[name] = rxns
        all_rxns.update(rxns)

    strain_names = list(rxn_sets.keys())
    rxn_list = sorted(all_rxns)

    # Build matrix
    rows: list[str] = []
    rows.append("reaction\t" + "\t".join(strain_names))
    for rxn in rxn_list:
        vals = ["1" if rxn in rxn_sets[s] else "0" for s in strain_names]
        rows.append(f"{rxn}\t" + "\t".join(vals))

    output_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    logger.info(
        f"Presence/absence matrix ({len(rxn_list)} reactions x {len(strain_names)} strains) written to {output_path}"
    )

    if plot:
        _plot_heatmap(Path(plot), strain_names, rxn_list, rxn_sets, force = force)

    return output_path


def _plot_heatmap(
    plot_path: Path,
    strain_names: list[str],
    rxn_list: list[str],
    rxn_sets: dict[str, set[str]],
    force: bool = False,
) -> Path:
    """Render a clustered heatmap from the reaction matrix."""
    safe_init_output_file(plot_path, force = force)

    # Build numpy array
    data = np.array(
        [[1 if rxn in rxn_sets[s] else 0 for s in strain_names] for rxn in rxn_list],
        dtype=np.int8,
    )

    # For large matrices, use a clustermap with no individual row labels
    fig_height = max(6, min(len(rxn_list) * 0.01, 40))
    fig_width = max(4, len(strain_names) * 1.2)

    g = sns.clustermap(
        data,
        xticklabels=strain_names,
        yticklabels=False,
        cmap="YlOrRd",
        figsize=(fig_width, fig_height),
        dendrogram_ratio=(0.1, 0.05),
        cbar_kws={"label": "Present"},
        method="ward",
        metric="euclidean",
    )
    g.ax_heatmap.set_xlabel("Strain")
    g.ax_heatmap.set_ylabel(f"Reactions (n={len(rxn_list)})")
    g.figure.suptitle("Reaction Presence/Absence", y=1.02)
    g.savefig(plot_path, bbox_inches="tight")
    plt.close(g.figure)

    logger.info(f"Heatmap saved to {plot_path}")
    
    return plot_path


# ---------------------------------------------------------------------------
# 4. Pan-reactome Characterization
# ---------------------------------------------------------------------------

def analyse_panreactome(
    models_dir: Path,
    output_path: Path,
    core_threshold: float = 0.99,
    cloud_threshold: float = 0.05,
    threads: int = 1,
    force: bool = False,
) -> Path:
    """Characterize the pan-reactome across all strain models.

    Parameters
    ----------
    models_dir:
        Directory containing SBML ``.xml`` files.
    output_path:
        Path for the main output TSV file.
    core_threshold:
        A reaction is *core* if it occurs in strictly more than this fraction
        of strains. Default ``0.99`` (present in >99% of strains),
    cloud_threshold:
        A reaction is *unique* (cloud) if it occurs in strictly fewer than this
        fraction of strains. Default ``0.05`` (<5%). An occurrence between the two
        thresholds is *accessory* (5-99%).
    force:
        Overwrite any existing output.

    Returns
    -------
    Path to the main reaction classification TSV.
    """
    summary_path = output_path.with_name(f"{output_path.stem}_summary.tsv")

    for file in (output_path, summary_path):
        safe_init_output_file(file, force = force)

    # Stream models once, keeping only each strain's reaction-ID set so the
    # whole cohort is never resident in memory at 1000-model scale.
    rxn_sets: dict[str, set[str]] = {}
    all_rxns: set[str] = set()
    for name, model in _load_models(models_dir):
        rxns = {r.id for r in model.reactions}
        rxn_sets[name] = rxns
        all_rxns.update(rxns)

    strain_names = list(rxn_sets.keys())
    n_strains = len(strain_names)
    if n_strains == 0:
        raise FileNotFoundError(f"No usable models found in {models_dir}")

    rxn_list = sorted(all_rxns)

    # --- Classify reactions ---
    core_cut = core_threshold * n_strains
    cloud_cut = cloud_threshold * n_strains
    
    def _assign_partition(rxn: str, core_cut: float, cloud_cut: float) -> dict:
        present_in = [s for s in strain_names if rxn in rxn_sets[s]]
        count = len(present_in)
        if count > core_cut:
            category = "core"
        elif count < cloud_cut:
            category = "unique"
        else:
            category = "accessory"
        return {
            "count": count,
            "fraction": count / n_strains,
            "category": category,
        }
    
    classifications = thread_map(partial(_assign_partition,
                                         core_cut = core_cut,
                                         cloud_cut = cloud_cut,
                                         ),
                                 rxn_list,
                                 leave = False,
                                 max_workers = threads,
                                 )
    rxn_class = dict(zip(rxn_list, classifications))
    
    # Write main classification TSV
    rows: list[str] = ["reaction\tcount\tfraction\tcategory"]
    for rxn in rxn_list:
        r = rxn_class[rxn]
        rows.append(
            f"{rxn}\t{r['count']}\t{r['fraction']:.4f}\t{r['category']}"
        )
    output_path.write_text("\n".join(rows) + "\n", encoding="utf-8")

    # --- Summary statistics ---
    core_count = sum(1 for r in rxn_class.values() if r["category"] == "core")
    accessory_count = sum(1 for r in rxn_class.values() if r["category"] == "accessory")
    unique_count = sum(1 for r in rxn_class.values() if r["category"] == "unique")

    model_sizes = [len(rxn_sets[s]) for s in strain_names]
    mean_size = sum(model_sizes) / len(model_sizes)
    std_size = (
        sum((x - mean_size) ** 2 for x in model_sizes) / len(model_sizes)
    ) ** 0.5

    summary_rows = [
        "metric\tvalue",
        f"n_strains\t{n_strains}",
        f"pan_reactome_size\t{len(rxn_list)}",
        f"core_reactions\t{core_count}",
        f"accessory_reactions\t{accessory_count}",
        f"unique_reactions\t{unique_count}",
        f"core_fraction\t{core_count / len(rxn_list):.4f}",
        f"core_threshold\t{core_threshold}",
        f"cloud_threshold\t{cloud_threshold}",
        f"mean_model_size\t{mean_size:.1f}",
        f"std_model_size\t{std_size:.1f}",
        f"min_model_size\t{min(model_sizes)}",
        f"max_model_size\t{max(model_sizes)}",
    ]
    summary_path.write_text("\n".join(summary_rows) + "\n", encoding="utf-8")

    logger.info(
        f"Pan-reactome: {len(rxn_list)} total reactions "
        f"({core_count} core, {accessory_count} accessory, {unique_count} unique) "
        f"across {n_strains} strains"
    )

    return output_path


# ---------------------------------------------------------------------------
# 5. Jaccard similarity analysis
# ---------------------------------------------------------------------------


def jaccard_similarity(
    models_dir: Path,
    output_path: Path,
    plot_path: Path | None = None,
    threads: int = 1,
    force: bool = False,
    ) -> Path:
    """
    Make a pairwise Jaccard similarity analysis of all reactomes.
        
    Parameters
    ----------
    models_dir:
        Directory containing SBML ``.xml`` files.
    output_path:
        Path for the main pariwise Jaccard matrix as a TSV file.
    plot_path:
        If provided, save a dendrogram showing strain clustering by
        metabolic similarity at that path.
    force:
        Overwrite any existing output.

    Returns
    -------
    Path to the Jaccard similarity matrix TSV.
    """
    safe_init_output_file(output_path, force = force)

    # Stream models once, keeping only each strain's reaction-ID set so the
    # whole cohort is never resident in memory at 1000-model scale.
    rxn_sets: dict[str, set[str]] = {}
    all_rxns: set[str] = set()
    for name, model in _load_models(models_dir):
        rxns = {r.id for r in model.reactions}
        rxn_sets[name] = rxns
        all_rxns.update(rxns)

    strain_names = list(rxn_sets.keys())
    n_strains = len(strain_names)
    if n_strains == 0:
        raise FileNotFoundError(f"No usable models found in {models_dir}")

    # --- Jaccard similarity matrix ---
    def _jaccard_from_pair(pair: tuple[set, set]) -> int:
        s1, s2 = pair
        intersection = len(rxn_sets[s1] & rxn_sets[s2])
        union = len(rxn_sets[s1] | rxn_sets[s2])
        jac = intersection / union if union > 0 else 0.0
        return jac
        
    jac_rows: list[str] = ["strain\t" + "\t".join(strain_names)]
    jacs_list = thread_map(_jaccard_from_pair,
                           it.product(rxn_sets, rxn_sets),
                           total = len(rxn_sets)**2,
                           leave = False,
                           max_workers = threads,
                           )
    jacs_list = list(map(str, jacs_list))
    jac_rows = [f'{s}\t' + 
                '\t'.join(jacs_list[i*n_strains:(i+1)*n_strains])
                for i,s in enumerate(strain_names)
                ]
    output_path.write_text("\n".join(jac_rows) + "\n", encoding="utf-8")

    logger.info(
        f"Jaccard similarity analysis written to {output_path.parent}"
    )

    if plot_path:
        _plot_dendrogram(plot_path, output_path, strain_names, force = force)

    return output_path


def _plot_dendrogram(
    plot_path: Path,
    jaccard_tsv: Path,
    strain_names: list[str],
    force: bool = False,
) -> Path:
    """Render a dendrogram from Jaccard distances between strain metabolic models.

    Reads the pairwise Jaccard matrix already written to *jaccard_tsv* rather
    than recomputing all O(N^2) set intersections a second time.
    """
    safe_init_output_file(plot_path, force = force)
    
    n = len(strain_names)
    # Reuse the similarities on disk: row order matches strain_names (panreactome
    # writes the matrix in the same order). distance = 1 - jaccard similarity.
    dist_matrix = np.zeros((n, n))
    data_lines = jaccard_tsv.read_text(encoding="utf-8").strip().splitlines()[1:]
    for i, line in enumerate(data_lines):
        sims = line.split("\t")[1:]  # column 0 is the strain name
        for j, sim in enumerate(sims):
            dist_matrix[i, j] = 1.0 - float(sim)

    condensed = squareform(dist_matrix)
    Z = linkage(condensed, method="ward")

    fig, ax = plt.subplots(figsize=(max(6, n * 0.8), 5))
    dendrogram(Z, labels=strain_names, ax=ax, leaf_rotation=90)
    ax.set_ylabel("Jaccard distance (1 - similarity)")
    ax.set_title("Strain clustering by metabolic reaction content")
    fig.tight_layout()
    fig.savefig(plot_path)
    plt.close(fig)

    logger.info(f"Dendrogram saved to {plot_path}")
    
    return plot_path


# ---------------------------------------------------------------------------
# 6. Gene Essentiality Prediction
# ---------------------------------------------------------------------------


def gene_essentiality(
    models_dir: Path,
    output_path: Path,
    medium_path: Path | None = None,
    essential_fraction: float = 1e-2,
    min_wt_growth: float = 1e-3,
    force: bool = False,
) -> Path:
    """Predict essential genes via single-gene deletion FBA.

    Parameters
    ----------
    models_dir:
        Directory containing SBML ``.xml`` files.
    output_path:
        Path for the output TSV file.
    medium_path:
        Optional CSV to override each model's medium.
    essential_fraction:
        Relative cutoff: a knockout whose growth falls below this fraction of
        the wild-type optimum is called essential. Defaults to ``1e-2`` (1 %).
    min_wt_growth:
        Absolute viability threshold: strains whose wild-type optimum is below this
        flux are skipped (the model cannot grow, so essentiality is undefined).
    force:
        Boolean flag to overwrite any existing output.

    Returns
    -------
    Path to the written TSV.
    """
    safe_init_output_file(output_path, force = force)

    rows: list[str] = ["strain\tgene\twt_growth\tko_growth\tessential"]

    for name, model in tqdm(_load_models(models_dir), 
                            total = len(list(models_dir.glob("*.xml"))), 
                            leave = False):
        if medium_path:
            _apply_medium_csv(model, medium_path)

        wt_growth = _safe_optimize(model, slim = True)
        if wt_growth < min_wt_growth:
            logger.warning(
                f"{name}: wild-type growth is {wt_growth:.6f} (below the "
                f"{min_wt_growth:g} viability threshold), skipping essentiality analysis"
            )
            continue

        logger.debug(
            f"  {name}: testing {len(model.genes)} genes (WT growth={wt_growth:.4f})..."
        )

        try:
            result = single_gene_deletion(model)
        except Exception as exc:
            logger.warning(
                f"  {name}: single-gene deletion failed ({exc}); skipping strain"
            )
            continue

        for _, row in result.iterrows():
            gene_ids = row["ids"]
            ko_growth = row["growth"] if row["growth"] is not None else 0.0
            gene_id = next(iter(gene_ids)) if gene_ids else "unknown"
            essential = ko_growth < essential_fraction * wt_growth
            rows.append(
                f"{name}\t{gene_id}\t{wt_growth:.6f}\t{ko_growth:.6f}\t"
                f"{'1' if essential else '0'}"
            )

    output_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    logger.info(f"Gene essentiality predictions written to {output_path}")
    
    return output_path


def _plot_heatmap(
    plot_path: Path,
    strain_names: list[str],
    rxn_list: list[str],
    rxn_sets: dict[str, set[str]],
    force: bool = False,
) -> Path:
    """Render a clustered heatmap from the reaction matrix."""
    safe_init_output_file(plot_path, force = force)

    # Build numpy array
    data = np.array(
        [[1 if rxn in rxn_sets[s] else 0 for s in strain_names] for rxn in rxn_list],
        dtype=np.int8,
    )

    # For large matrices, use a clustermap with no individual row labels
    fig_height = max(6, min(len(rxn_list) * 0.01, 40))
    fig_width = max(4, len(strain_names) * 1.2)

    g = sns.clustermap(
        data,
        xticklabels=strain_names,
        yticklabels=False,
        cmap="YlOrRd",
        figsize=(fig_width, fig_height),
        dendrogram_ratio=(0.1, 0.05),
        cbar_kws={"label": "Present"},
        method="ward",
        metric="euclidean",
    )
    g.ax_heatmap.set_xlabel("Strain")
    g.ax_heatmap.set_ylabel(f"Reactions (n={len(rxn_list)})")
    g.figure.suptitle("Reaction Presence/Absence", y=1.02)
    g.savefig(plot_path, bbox_inches="tight")
    plt.close(g.figure)

    logger.info(f"Heatmap saved to {plot_path}")
    
    return plot_path


# ---------------------------------------------------------------------------
# 7. Dead-ends identification
# ---------------------------------------------------------------------------


def _classify_dead_end(model) -> set:
    """Classify metabolites by their dead-end status.
    
    A metabolite is a dead-end if it can only be produced or consumed.
    This is determined using helper functions from the MEMOTE suite.
    """
    dead_ends = find_deadends(model)
    orphans = find_orphans(model)
    
    return dead_ends + orphans
                

def find_dead_ends(
    models_dir: Path,
    output_path: Path,
    force: bool = False
) -> Path:
    """Report dead-end metabolites + unambiguously-blocked reactions per model.

    Output columns:

    ``strain, total_metabolites, dead_end_metabolites, dead_end_fraction,
    total_reactions, reactions_all_dead_end, prunable_fraction,
    growth_rate_baseline, fba_status``

    Returns the path to the written TSV.
    """
    safe_init_output_file(output_path, force = force)
    
    rows: list[str] = [
        "\t".join(
            [
                "strain",
                "total_metabolites",
                "dead_end_metabolites",
                "dead_end_fraction",
            ]
        )
    ]

    # Suppress cobra's per-load INFO chatter while streaming models one at a time.
    cobra_logger = logging.getLogger("cobra")
    prev_level = cobra_logger.level
    cobra_logger.setLevel(logging.WARNING)

    try:
        for name, model in tqdm(_load_models(models_dir), 
                                total = len(list(models_dir.glob("*.xml"))), 
                                leave = False):
            dead_ends = _classify_dead_end(model)

            n_total = len(model.metabolites)
            n_dead = len(dead_ends)
            dead_frac = (n_dead / n_total) if n_total else 0.0

            rows.append(
                "\t".join(
                    [
                        name,
                        str(n_total),
                        str(n_dead),
                        f"{dead_frac:.4f}",
                    ]
                )
            )
            
            logger.debug(
                f"  {name}: {n_dead}/{n_total} dead-end mets "
            )
            
    finally:
        cobra_logger.setLevel(prev_level)

    output_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    logger.info(f"Dead-ends report written to {output_path}")
    
    return output_path

"""Parameter schemas for ecModel adapters.

``KeggParams``, ``UniprotParams``, ``ComplexParams``, and the core fields
of ``ModelParameters`` mirror the ``obj.params.*`` fields set in GECKO
MATLAB's adapter template. ``EvotuneParams`` holds the evotune settings and
``OkpParams`` the OpenKineticsPredictor request settings.

Ported from GECKO MATLAB: src/deprecated/adapterTemplate.m.
"""
import math
from pathlib import Path
from typing import Any, Literal, Optional, get_args, get_origin

from pydantic import BaseModel, ConfigDict, Field, ValidationInfo, field_validator, model_validator


def _whole_number_to_text(value: Any) -> Any:
    """A TOML integer given for an identifier (``id = 559292``) is kept as its text."""
    if isinstance(value, int) and not isinstance(value, bool):
        return str(value)
    return value


class _Params(BaseModel):
    """A table of ``model_adapter.toml``: a key that is not known is refused, and so is text
    for a number or for true/false (``reviewed = "false"``), a number for true/false, and
    true/false for a number."""

    model_config = ConfigDict(extra="forbid")

    @field_validator("*", mode="before")
    @classmethod
    def _type_of_the_file(cls, value: Any, info: ValidationInfo) -> Any:
        annotation = cls.model_fields[info.field_name].annotation
        types = set(get_args(annotation)) or {annotation}
        if types & {str, Path}:
            return value
        is_bool = isinstance(value, bool)
        if bool in types and not is_bool and isinstance(value, (str, int, float)):
            raise ValueError(f"must be true or false, found {value!r}")
        if types & {int, float} and (is_bool or isinstance(value, str)):
            raise ValueError(f"must be a number, found {value!r}")
        return value


class KeggParams(_Params):
    id: str = Field(
        default="",
        description='KEGG organism code (e.g. "sce"); empty: KEGG is not used',
    )
    gene_id: str = Field(
        default="kegg",
        description=(
            "Field in the KEGG entry matching model gene IDs. "
            "'kegg' uses the default KEGG entry identifier; other options "
            "include 'NCBI-GeneID', 'UniProt', 'Ensembl'."
        ),
    )

    @field_validator("id", mode="before")
    @classmethod
    def id_as_text(cls, value: Any) -> Any:
        return _whole_number_to_text(value)


class UniprotParams(_Params):
    type: Literal["taxonomy", "proteome"] = Field(
        default="taxonomy",
        description="Whether 'id' is a taxonomy ID or a proteome ID",
    )
    id: str = Field(
        default="",
        description=(
            "Taxonomy ID (e.g. '559292') or proteome ID (e.g. 'UP000002311'), "
            "matching 'type'; required unless data/uniprot.tsv is provided"
        ),
    )
    gene_id_field: str = Field(
        default="gene_oln",
        description="UniProt return field matching model gene IDs",
    )
    reviewed: bool = Field(
        default=False,
        description="Restrict queries to reviewed (Swiss-Prot) entries",
    )

    @field_validator("id", mode="before")
    @classmethod
    def id_as_text(cls, value: Any) -> Any:
        return _whole_number_to_text(value)


class ComplexParams(_Params):
    taxonomic_id: Optional[int] = Field(
        default=None, description="Taxonomy ID for Complex Portal query"
    )


class SpontaneousParams(_Params):
    """Which reactions proceed without an enzyme.

    Both rules may be given; a reaction is spontaneous if either matches.
    GECKO (MATLAB) reads the same keys, so a project needs no code for this.
    """
    name_contains: Optional[str] = Field(
        default=None,
        description="Reactions whose name contains this text are spontaneous.",
    )
    file: Optional[Path] = Field(
        default=None,
        description=(
            "TSV of spontaneous reactions, relative to the project folder: "
            "a header row, reaction identifiers in the first column and, "
            "optionally, a second column where 1 or true marks the "
            "spontaneous ones."
        ),
    )


class MatlabParams(_Params):
    """Settings that only GECKO (MATLAB) reads; geckopy ignores them.

    They let one model_adapter.toml configure both tools.
    """
    make_model_anaerobic: Optional[str] = Field(
        default=None,
        description="MATLAB function that constrains the ecModel to anaerobic growth.",
    )
    change_protein_biomass: Optional[str] = Field(
        default=None,
        description="MATLAB function that changes the protein content of the biomass.",
    )
    params: dict[str, Any] = Field(
        default_factory=dict,
        description="Further GECKO parameters, kept under their MATLAB names.",
    )


class KcatStageParams(_Params):
    """One ``[[kcat_assignment.stage]]``: assigns a kcat to each reaction that is still
    open, from the first listed source with a value (``select``) or from all
    listed sources with a value, weighted by their reliability
    (``combine``)."""
    action: Literal["select", "combine"] = Field(default="select", description="What the stage does.")
    sources: list[str] = Field(
        min_length=1,
        description=(
            "Source file names (custom, ec_tree, dlkcat, okp_unikp, ...), the OKP "
            "method of [kcat_sources.okp] as okp, and for select the BRENDA tiers "
            "database_exact, database_top and database_bottom, which read brenda.tsv; "
            "for select the first listed wins."
        ),
    )
    criteria: Literal["max", "min", "median", "mean"] = Field(
        default="max", description="Among several values of one source for a reaction."
    )
    top_origin_limit: int = Field(default=4, description="Origin limit of database_top.")
    bottom_origin_limit: int = Field(default=6, description="Origin limit of database_bottom.")
    wildcard_limit: int = Field(default=3, description="Wildcard limit of database_bottom.")


class KcatAssignmentParams(_Params):
    """How kcats are assigned from the kcat source files (``collect_kcats``)."""
    preset: Optional[Literal["brenda_ec_tree", "ec_tree_homologs", "ec_tree_okp", "okp", "gecko_median", "gecko_classic"]] = Field(
        default=None,
        description=(
            "Kcat assignment preset; brenda_ec_tree is used when neither a preset nor "
            "stages are given."
        ),
    )
    isozymes: bool = Field(
        default=True, description="Fill reactions without a kcat from their isozymes after the stages."
    )
    standard: bool = Field(default=True, description="Give the remaining reactions the standard kcat.")
    stage: list[KcatStageParams] = Field(
        default_factory=list, description="Stages instead of a preset."
    )

    @model_validator(mode="after")
    def _preset_or_stages(self) -> "KcatAssignmentParams":
        if self.preset is not None and self.stage:
            raise ValueError("[kcat_assignment] gives both a preset and stages; give one of the two.")
        return self


class SourceGroupRule(_Params):
    """One trust-tier entry in ``EvotuneParams.source_groups``.

    ``ec.source`` holds the label of the source of a kcat, such as
    ``"custom"``, ``"brenda"``, ``"ec_tree"``, ``"dlkcat"``, ``"combined"`` or
    ``"okp_kinform_h"``. An entry of ``sources`` matches the origin of the
    label or the whole label, in either case without regard to case. An entry
    ending in ``*`` is a prefix pattern on the origin: ``"okp_*"`` covers
    ``okp_eitlem_kinetics`` and ``okp_kinform_h``.
    """
    sources: list[str] = Field(
        description=(
            "ec.source labels belonging to this group; an entry ending in * "
            "is a prefix pattern."
        ),
    )
    sigma0_log: float = Field(
        description=(
            "Prior standard deviation of the natural log of the kcat for this "
            "group. Lower is more trusted, and narrows that group's proposal width."
        ),
    )


class EvotuneParams(_Params):
    """Hyperparameters for kcat tuning against experimental data.

    A kcat whose source is in no ``source_groups`` entry takes
    ``sigma0_log_default``.
    """
    sigma0_log_default: float = Field(
        default=0.5,
        description=(
            "Prior standard deviation of the natural log of the kcat for kcats "
            "whose source matches no source_groups entry."
        ),
    )
    source_groups: dict[str, SourceGroupRule] = Field(
        default_factory=lambda: {
            "custom": SourceGroupRule(sources=["custom"], sigma0_log=0.1),
            "brenda": SourceGroupRule(sources=["brenda"], sigma0_log=0.2),
            "ec_tree": SourceGroupRule(sources=["ec_tree"], sigma0_log=0.3),
            "combined": SourceGroupRule(sources=["combined"], sigma0_log=0.4),
        },
        description=(
            "Trust tiers: group name -> the ec.source labels it covers (an entry "
            "ending in * is a prefix pattern, e.g. okp_*) and its sigma0_log, the "
            "standard deviation of the natural log of the kcat. Groups given in "
            "the TOML replace the defaults."
        ),
    )

    rmse_threshold: float = Field(
        default=0.2,
        description=(
            "Stop once the best distance to the measurements (the RMSE of "
            "raven_toolbox.experiments) reaches this; negative never stops early."
        ),
    )
    max_generations: int = Field(
        default=150, description="Hard cap on CMA-ES generations.",
    )

    max_growth_weight: float = Field(
        default=1.0,
        description=(
            "Weight of the distance of the maximum-growth conditions against "
            "that of the flux conditions: (d_flux + w * d_max_growth) / (w + 1). "
            "At 2 the maximum-growth conditions count twice as much. Same "
            "weighting as MATLAB's maxGrowthWeight."
        ),
    )

    # Weight on a Gaussian prior term in the selection objective:
    # rmse + w * mean((log(k/k0) / sigma0_log)**2). Because sigma0_log
    # already encodes per-source confidence, this charges more for
    # moving a trusted kcat than an unlabelled one, making parsimony
    # part of what the search optimises rather than something applied
    # afterwards.
    #
    # The default is what makes a tuned kcat reproducible. The fit is
    # flat along many directions, so an unpenalised search returns an
    # arbitrary point along each: on ecYeastGEM two seeds of the same
    # unpenalised run disagree by up to 27 773-fold on individual
    # kcats, and only 69% of their large corrections even agree on the
    # direction of the change. At 0.03 the worst disagreement is 5.7x,
    # every correction beyond two-fold agrees in direction, and the fit
    # gives up 4.6%. Set 0 to score on RMSE alone.
    prior_penalty_weight: float = Field(
        default=0.03,
        description=(
            "Weight on a prior term in the selection objective, "
            "rmse + w * mean((log(k/k0) / sigma0_log)**2). Keeps large "
            "corrections reproducible across seeds. 0 scores on RMSE alone."
        ),
    )

    tie_isozymes: bool = Field(
        default=True,
        description=(
            "Give isozyme copies of one reaction a single kcat when they "
            "share a prior value and a source, so the search cannot invent "
            "a distinction the kcat assignment never made. Tying must "
            "happen before the first generation is sampled, not applied "
            "to an already-tuned result."
        ),
    )


class OkpParams(_Params):
    """OpenKineticsPredictor settings (used by kcats_from_okp).

    The OKP method is set in ``[kcat_sources.okp] method``.

    The API key is intentionally NOT here (it is a secret): provide it as a
    function argument, the OKP_API_KEY environment variable, or the file
    ``<path>/data/okpApiKey.txt``.
    """
    handle_long_sequences: str = Field(
        default="truncate",
        description="How OKP handles sequences exceeding a method's max length.",
    )
    include_similarity_columns: bool = Field(
        default=True,
        description="Append per-row similarity-to-training-data columns.",
    )
    canonicalize_substrates: bool = Field(
        default=True,
        description="Canonicalize substrate SMILES server-side before prediction.",
    )


class ModelParameters(_Params):
    """Top-level parameters for an ecModel adapter."""
    path: Path = Field(description="Root folder of this ecModel project")
    project_format: Optional[int] = Field(
        default=None,
        description="Layout version of the project folder; geckopy upgrade and upgradeGECKOproject write 4.",
    )
    conv_gem: Path = Field(description="Path to the conventional GEM SBML file")

    org_name: str = Field(description="Scientific name of the organism")

    # No range constraints: callers intentionally pass out-of-range values
    # (e.g. an inflated f) for sensitivity experiments and test fixtures.
    sigma: float = Field(default=0.5, description="Average enzyme saturation factor")
    p_tot: float = Field(default=0.5, description="Total protein content [g/gDw]")
    f: float = Field(default=0.5, description="Fraction of enzymes in model [g/g]")
    gr_exp: Optional[float] = Field(
        default=None,
        description=(
            "Growth rate the model should reach when not limited by nutrient "
            "uptake [1/h]. Required by the functions that tune kcats or fit "
            "sigma; there is no default."
        ),
    )

    c_source: str = Field(
        default="", description="Reaction ID for preferred carbon source exchange"
    )
    bio_rxn: str = Field(
        default="", description="Reaction ID for the biomass pseudoreaction"
    )
    enzyme_comp: str = Field(
        default="cytoplasm",
        description="Compartment where protein pseudometabolites are placed",
    )

    kegg: KeggParams = Field(default_factory=KeggParams)
    uniprot: UniprotParams = Field(default_factory=UniprotParams)
    complex: ComplexParams = Field(default_factory=ComplexParams)
    evotune: EvotuneParams = Field(default_factory=EvotuneParams)
    okp: OkpParams = Field(default_factory=OkpParams)
    spontaneous: SpontaneousParams = Field(default_factory=SpontaneousParams)
    kcat_assignment: KcatAssignmentParams = Field(default_factory=KcatAssignmentParams)
    kcat_sources: dict[str, dict[str, Any]] = Field(
        default_factory=dict,
        description="Settings per kcat source file, e.g. kcat_sources.brenda.aggregation.",
    )
    matlab: MatlabParams = Field(default_factory=MatlabParams)


#: The keys of ``[kcat_sources.<name>]`` that the kcat source gathering reads
#: (``update_kcat_sources``): the source name and its keys. A source file
#: ``okp_<method>`` has no keys.
KCAT_SOURCE_KEYS: dict[str, tuple[str, ...]] = {
    "brenda": ("aggregation", "force_wildcard_level"),
    "ec_tree": ("k",),
    "homologs": ("k", "min_identity", "coverage"),
    "okp": ("method",),
    "dlkcat": (),
    "custom": (),
}


def _kcat_source_keys(name: str) -> Optional[tuple[str, ...]]:
    """The allowed keys of ``[kcat_sources.<name>]``, or None for an unknown source."""
    from ..gather_kcats.kcat_sources import OKP_METHODS, okp_file

    if name in {okp_file(m) for m in OKP_METHODS}:
        return ()
    return KCAT_SOURCE_KEYS.get(name)


def _check_table(cls: type[BaseModel], data: dict, prefix: str, file: Path | str) -> None:
    for key, value in data.items():
        dotted = f"{prefix}{key}"
        field = cls.model_fields.get(key)
        if field is None or (cls is ModelParameters and key == "path"):
            raise ValueError(f"{file}: unknown key {dotted} in model_adapter.toml")
        annotation = field.annotation
        args = [a for a in get_args(annotation) if a is not type(None)]
        if get_origin(annotation) is None and isinstance(annotation, type) and issubclass(annotation, BaseModel):
            if isinstance(value, dict):
                _check_table(annotation, value, dotted + ".", file)
        elif get_origin(annotation) is list and args and issubclass(args[0], BaseModel):
            for item in value if isinstance(value, list) else []:
                if isinstance(item, dict):
                    _check_table(args[0], item, dotted + ".", file)
        elif get_origin(annotation) is dict and len(args) == 2 and isinstance(args[1], type) and issubclass(args[1], BaseModel):
            for name, item in value.items() if isinstance(value, dict) else []:
                if cls is EvotuneParams:
                    _check_group(item, f"{dotted}.{name}", file)
                if isinstance(item, dict):
                    _check_table(args[1], item, f"{dotted}.{name}.", file)
        elif cls is ModelParameters and key == "kcat_sources" and isinstance(value, dict):
            for name, table in value.items():
                allowed = _kcat_source_keys(name)
                if allowed is None:
                    raise ValueError(f"{file}: unknown key {dotted}.{name} in model_adapter.toml")
                if not isinstance(table, dict):
                    raise ValueError(f"{file}: {dotted}.{name} must be a table")
                for k in table:
                    if k not in allowed:
                        raise ValueError(f"{file}: unknown key {dotted}.{name}.{k} in model_adapter.toml")
                _check_source_values(name, table, file)


def _check_source_values(name: str, table: dict, file: Path | str) -> None:
    """The values of ``[kcat_sources.okp] method`` and ``[kcat_sources.brenda] aggregation``."""
    if name == "okp" and "method" in table:
        method = table["method"]
        if not isinstance(method, str) and not (
            isinstance(method, list) and method and all(isinstance(m, str) for m in method)
        ):
            raise ValueError(f"{file}: kcat_sources.okp.method must be a string or a non-empty list of strings")
        from ..gather_kcats.kcat_sources import _okp_method_names

        _okp_method_names(method)
    if name == "brenda" and "aggregation" in table and table["aggregation"] not in ("max", "median"):
        raise ValueError(f"{file}: kcat_sources.brenda.aggregation must be max or median")


def _check_group(item: Any, dotted: str, file: Path | str) -> None:
    """The shape of one ``[evotune.source_groups.<group>]`` table."""
    if not isinstance(item, dict):
        raise ValueError(f"{file}: {dotted} must be a table with sources and sigma0_log")
    unknown = [k for k in item if k not in ("sources", "sigma0_log")]
    if unknown:
        raise ValueError(f"{file}: unknown key {dotted}.{unknown[0]} in model_adapter.toml")
    if "sources" not in item or "sigma0_log" not in item:
        raise ValueError(f"{file}: {dotted} needs both sources and sigma0_log")
    sources, width = item["sources"], item["sigma0_log"]
    if not isinstance(sources, list) or not sources or not all(isinstance(s, str) for s in sources):
        raise ValueError(f"{file}: {dotted}.sources must be a non-empty list of strings")
    if isinstance(width, bool) or not isinstance(width, (int, float)) or not math.isfinite(width) or not width > 0:
        raise ValueError(f"{file}: {dotted}.sigma0_log must be a positive number")


def check_adapter_keys(data: dict, file: Path | str) -> None:
    """Raise ``ValueError`` for a key of model_adapter.toml that no parameter uses.

    The message is ``<file>: unknown key <dotted.key> in model_adapter.toml``.
    Every table is checked: the sections, ``evotune.source_groups.<group>``, the
    ``kcat_assignment.stage`` entries and ``kcat_sources.<name>`` (see
    :data:`KCAT_SOURCE_KEYS`). ``matlab.params`` is free-form.
    """
    _check_table(ModelParameters, data, "", file)
